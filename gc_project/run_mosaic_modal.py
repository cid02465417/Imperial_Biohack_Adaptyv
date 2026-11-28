"""Mosaic (github.com/escalante-bio/mosaic, commit 6349d9e) on Modal for the hantavirus Gc target.

    modal run gc_project/run_mosaic_modal.py --sanity                     # 1 GPU, 1 design, epitope 1
    modal run --detach gc_project/run_mosaic_modal.py --full --confirm    # fan-out (spawn); workers keep running without this process
    modal run gc_project/run_mosaic_modal.py --download --run-id <id>     # merged CSV -> gc_project/mosaic_modal_raw.csv

Loss (Escalante weights): BinderTargetContact 1.0 (epitope_idx = tight hotspots), WithinBinderContact 1.0, WithinBinderPAE 0.4,
PLDDTLoss 0.1, TargetBinderPAE 0.05, BinderTargetPAE 0.05, IPTMLoss 0.025, pTMEnergy 0.025, ProteinMPNN sequence recovery 0.5.
No coldspot repulsion, no SolubleMPNN, cysteine not excluded (filtered downstream; n_cys is reported).
Target = construct residues 15..311 (297 aa); hotspot index (0-based) = PDB number - 15, letters verified against target_457.fasta.
Env: MS_GPU (default "H100,A100-80GB"), MS_APP, TIMEOUT_MIN (default 90).
"""
import csv
import io
import json
import os
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
MOSAIC_SHA = "6349d9ecddf4597751d851e2df524d5ec68c9b2c"        # escalante-bio/mosaic main, 2026-11-26
GPUS = os.environ.get("MS_GPU", "H100,A100-80GB").split(",")
TIMEOUT_MIN = int(os.environ.get("TIMEOUT_MIN", 90))
VOLUME = "gc-mosaic-out"
LO, HI = 15, 311
WEIGHTS = {"BinderTargetContact": 1.0, "WithinBinderContact": 1.0, "WithinBinderPAE": 0.4, "PLDDTLoss": 0.1, "TargetBinderPAE": 0.05,
           "BinderTargetPAE": 0.05, "IPTMLoss": 0.025, "pTMEnergy": 0.025, "SequenceRecovery": 0.5}

image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "build-essential", "curl")
    .pip_install("uv")
    .env({"MOSAIC_CACHE_DIR": "/opt/cache/mosaic", "JFOLD_CACHE_DIR": "/opt/cache/jfold", "HF_HOME": "/opt/cache/hf"})
    .run_commands(
        "git clone https://github.com/escalante-bio/mosaic /opt/mosaic",
        f"cd /opt/mosaic && git checkout {MOSAIC_SHA}",
        "cd /opt/mosaic && uv sync --group jax-cuda",
    )
    # bake the converted Boltz-2 and ProteinMPNN weights into the image (downloaded from the Hugging Face hub)
    .run_commands("cd /opt/mosaic && .venv/bin/python -c \"from mosaic.models.boltz2 import Boltz2; from mosaic.proteinmpnn.mpnn import ProteinMPNN; Boltz2(); ProteinMPNN.from_pretrained(); print('weights ok')\"")
    .add_local_file(str(HERE / "mosaic_worker.py"), "/root/mosaic_worker.py")
)
app = modal.App(os.environ.get("MS_APP", "gc-mosaic"), image=image)
vol = modal.Volume.from_name(VOLUME, create_if_missing=True)


@app.function(gpu=GPUS, timeout=TIMEOUT_MIN * 60, volumes={"/out": vol})
def mosaic_worker(cfg: dict) -> dict:
    import subprocess
    import threading

    t0 = time.time()
    cfg = dict(cfg, outdir=f"/out/{cfg['run_id']}/{cfg['name']}")
    Path(cfg["outdir"]).mkdir(parents=True, exist_ok=True)
    Path("/tmp/cfg.json").write_text(json.dumps(cfg))
    gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"], capture_output=True, text=True).stdout.strip()
    print("GPU:", gpu, flush=True)
    stop = threading.Event()

    def commit():
        while not stop.wait(90):
            try:
                vol.commit()
            except Exception as e:
                print("commit failed", e, flush=True)

    threading.Thread(target=commit, daemon=True).start()
    try:
        proc = subprocess.Popen(["/opt/mosaic/.venv/bin/python", "/root/mosaic_worker.py", "/tmp/cfg.json"], stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        tail = []
        for line in proc.stdout:
            print(f"[{time.time() - t0:6.0f}s] {line}", end="", flush=True)
            tail.append(line)
            tail = tail[-60:]
        rc = proc.wait()
    finally:
        stop.set()
        vol.commit()
    rows = []
    rp = Path(cfg["outdir"], "results.jsonl")
    if rp.exists():
        rows = [json.loads(x) for x in rp.read_text().splitlines() if x.strip()]
    Path(cfg["outdir"], "worker_summary.json").write_text(json.dumps({"name": cfg["name"], "returncode": rc, "gpu": gpu, "seconds": round(time.time() - t0, 1), "n_designs": len(rows)}))
    vol.commit()
    return {"name": cfg["name"], "returncode": rc, "gpu": gpu, "seconds": round(time.time() - t0, 1), "rows": rows, "tail": "".join(tail[-25:]) if rc else ""}


@app.function(timeout=900, volumes={"/out": vol})
def merge_run(run_id: str) -> str:
    vol.reload()
    rows = []
    for p in sorted(Path("/out", run_id).glob("*/results.jsonl")):
        for line in p.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                rows.append({"name": r["name"], "sequence": r["sequence"], "epitope": r["epitope"], "length": r["length"], "n_cys": r["n_cys"],
                             "metrics": json.dumps({k: v for k, v in r.items() if k not in ("name", "sequence", "epitope", "length", "n_cys")})})
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=["name", "sequence", "epitope", "length", "n_cys", "metrics"])
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def make_cfg(rid, name, epi, hs_pdb, seed, n, length, ref):
    target = ref[LO - 1:HI]
    nums = [int(x) for x in hs_pdb.split(",")]
    idx = [p - LO for p in nums]                                    # 0-based index on the 297 aa target
    letters = [ref[p - 1] for p in nums]                            # construct number == PDB number
    assert len(target) == 297 and all(target[i] == c for i, c in zip(idx, letters))
    return {"run_id": rid, "name": name, "epitope": epi, "target": target, "binder_length": length, "epitope_idx": idx,
            "expected_letters": letters, "seed": seed, "n_designs": n, "n_steps": 75, "n_sharpen": 50, "weights": WEIGHTS}


@app.local_entrypoint()
def main(sanity: bool = False, full: bool = False, confirm: bool = False, download: bool = False, run_id: str = "",
         workers_per_epitope: int = 3, designs_per_worker: int = 8, binder_length: int = 100):
    if sum([sanity, full, download]) != 1:
        raise SystemExit("choose one of --sanity, --full (with --confirm), --download")
    if download:
        out = HERE / "mosaic_modal_raw.csv"
        out.write_text(merge_run.remote(run_id), encoding="utf-8", newline="")
        print(f"wrote {out}")
        return
    ref = "".join((HERE / "target_457.fasta").read_text().splitlines()[1:])
    hs = {k: v["hotspots"] for k, v in json.loads((HERE / "hotspots_tight.json").read_text()).items()}
    print("hotspots (PDB numbering):", hs)
    stamp = time.strftime("%y%m%d%H%M")
    if sanity:
        rid = run_id or f"msanity_{stamp}"
        cfg = make_cfg(rid, "epitope1_w1", "epitope1", hs["epitope1"], 1, 1, binder_length, ref)
        print("hotspot indices (0-based):", cfg["epitope_idx"], "letters:", "".join(cfg["expected_letters"]))
        res = mosaic_worker.remote(cfg)
        print(json.dumps({k: v for k, v in res.items() if k not in ("rows", "tail")}))
        print(res["tail"])
        for r in res["rows"]:
            print(json.dumps(r))
        return
    if not confirm:
        raise SystemExit("--full launches many GPUs; add --confirm")
    rid = run_id or f"mfull_{stamp}"
    jobs = [make_cfg(rid, f"epitope1_w{i}", "epitope1", hs["epitope1"], 100 + i, designs_per_worker, binder_length, ref) for i in range(1, workers_per_epitope + 1)] + \
           [make_cfg(rid, f"epitope2_w{i}", "epitope2", hs["epitope2"], 200 + i, designs_per_worker, binder_length, ref) for i in range(1, workers_per_epitope + 1)]
    calls = {j["name"]: mosaic_worker.spawn(j).object_id for j in jobs}
    (HERE / f"mosaic_{rid}_calls.json").write_text(json.dumps({"run_id": rid, "calls": calls}, indent=1))
    print(f"spawned {len(calls)} workers x {designs_per_worker} designs; volume {VOLUME}/{rid}")
