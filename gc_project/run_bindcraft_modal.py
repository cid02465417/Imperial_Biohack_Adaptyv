"""Parallel BindCraft2 (PacesaLab/BindCraft2) campaigns on Modal for the hantavirus Gc target.

    modal run gc_project/run_bindcraft_modal.py --smoke-test      # 1 worker, 2 designs, epitope 1
    modal run gc_project/run_bindcraft_modal.py --full            # 10 workers (5 + 5), NOT run without confirmation
    modal run gc_project/run_bindcraft_modal.py --download --run-id <id>   # merged CSV -> gc_project/bindcraft_raw.csv

Environment overrides: GPU (default A100-80GB), BC2_ACCEL (cuda12 | cuda13, default cuda12), TIMEOUT_H.
Run from C:\\Hackathon Adaptyv with PYTHONUTF8=1 and the project .venv.

Deviations from the requested settings (BindCraft2 has no such options, see report):
  * there is no `omit_AAs` key; cysteine is excluded with aa_bias {"C": 0} (also the default of the 'binder' modality);
  * there is no SolubleMPNN; the ProteinMPNN weights are selected with mpnn_variant (neutral | negative | positive).
"""
import csv
import io
import json
import os
import subprocess
import threading
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
BC2_COMMIT = "b972681f4910fd4e343f06b70d6b86cde0b22896"   # PacesaLab/BindCraft2 main, 2026-11-22
GPU = os.environ.get("GPU", "A100-80GB")
ACCEL = os.environ.get("BC2_ACCEL", "cuda12")
TIMEOUT_H = int(os.environ.get("TIMEOUT_H", 20))
VOLUME_NAME = "gc-bindcraft-out"
TARGET_PDB = HERE / "target_crop_15_311.pdb"

# Glycan coldspots only. A86/A90/A107/A129 were removed: they sit 1.3-3.3 A from hotspots A85/A94 (epitope 1) and repel the binder
# from the middle of the site. Coldspots closer than 8 A to a hotspot of the SAME epitope are dropped per epitope
# (epitope 2: A191 4.2 A from A193, A292 4.0 A from A65, A294 7.4 A from hotspots), so the lists differ per epitope.
COLDSPOTS = {
    "epitope1": "A34,A191,A203,A204,A207,A273,A274,A277,A278,A280,A282,A283,A284,A292,A294,A296,A297,A298,A299",
    "epitope2": "A34,A203,A204,A207,A273,A274,A277,A278,A280,A282,A283,A284,A296,A297,A298,A299",
}
EPITOPES = {
    "epitope1": "A85,A94,A95,A97,A100,A102,A137,A139",
    "epitope2": "A65,A67,A68,A69,A147,A148,A150,A152,A193,A194,A195",
}
WORKERS_PER_GPU = int(os.environ.get("WORKERS_PER_GPU", 1))   # BC2 default is 'auto' (3 packed on one A100-80GB)
BINDER_LENGTHS = [80, 120]
OMIT = {"C": 0}                       # aa_bias: 0 = excluded
MPNN_VARIANT = os.environ.get("MPNN_VARIANT", "negative")   # BC2 default; neutral | negative | positive

image = (
    modal.Image.debian_slim(python_version="3.12")
    .apt_install("git", "build-essential")
    .env({"BINDCRAFT_WEIGHTS": "/opt/bc_weights", "PYTHONUNBUFFERED": "1"})
    .run_commands(
        "git clone https://github.com/PacesaLab/BindCraft2.git /opt/bindcraft",
        f"cd /opt/bindcraft && git checkout {BC2_COMMIT}",
        f"pip install -e '/opt/bindcraft[{ACCEL}]'",
        "bindcraft fetch-weights",          # AlphaFold 2 parameters (5.3 GB) baked into the image layer
    )
)
app = modal.App("gc-bindcraft2", image=image)
vol = modal.Volume.from_name(VOLUME_NAME, create_if_missing=True)


def _committer(stop):
    while not stop.wait(120):
        try:
            vol.commit()
        except Exception as e:  # keep designing; the final commit is done in `finally`
            print("volume commit failed:", e, flush=True)


def _read_csv(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


@app.function(gpu=GPU, timeout=TIMEOUT_H * 3600, volumes={"/out": vol})
def run_worker(job: dict) -> dict:
    """One BindCraft2 campaign on one GPU container, written straight to the Volume."""
    t0 = time.time()
    name = f"{job['epitope']}_seed{job['seed']}"
    folder = f"/out/{job['run_id']}/{name}"
    target = "/tmp/target_crop_15_311.pdb"
    Path(target).write_text(job["pdb_text"])
    settings = {
        "modality": "binder",
        "campaign_name": f"{job['run_id']}_{name}",
        "project_folder": folder,
        "targets": [{"name": "Gc", "target_path": target, "chains": "A",
                     "hotspots": job["hotspots"], "coldspots": job["coldspots"]}],
        "binder_lengths": job["lengths"],
        "aa_bias": job["aa_bias"],
        "mpnn_variant": job["mpnn_variant"],
        "number_of_final_designs": job["n_designs"],
        "max_trajectories": job["max_trajectories"],
        "campaign_seed": job["seed"],
        "workers_per_gpu": job["workers_per_gpu"],
    }
    Path("/tmp/settings.json").write_text(json.dumps(settings, indent=2))
    gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
                         capture_output=True, text=True).stdout.strip()
    jax_info = subprocess.run(["python", "-c", "import jax; print(jax.default_backend(), jax.devices())"],
                              capture_output=True, text=True)
    print("GPU:", gpu, "| jax:", jax_info.stdout.strip(), jax_info.stderr.strip()[-300:], flush=True)
    print(json.dumps(settings, indent=2), flush=True)

    traj_log = []
    stop = threading.Event()
    th = threading.Thread(target=_committer, args=(stop,), daemon=True)
    th.start()
    rc = None
    try:
        proc = subprocess.Popen(["bindcraft", "design", "/tmp/settings.json"], stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        for line in proc.stdout:
            el = time.time() - t0
            print(f"[{el:7.0f}s] {line}", end="", flush=True)
            if line.startswith("=== trajectory") or " design stage " in line or "passed all" in line or "accepted" in line.lower():
                traj_log.append(f"[{el:6.0f}s] {line.strip()[:170]}")
        rc = proc.wait()
    finally:
        stop.set()
        vol.commit()
    ranked = _read_csv(f"{folder}/3_Ranked/!_Ranked.csv")
    refolded = _read_csv(f"{folder}/2_Refolded/!_Refolded.csv")
    trajs = _read_csv(f"{folder}/1_Trajectories/!_Trajectories.csv")
    return {"name": name, "epitope": job["epitope"], "seed": job["seed"], "returncode": rc, "gpu": gpu,
            "jax": jax_info.stdout.strip(), "seconds": round(time.time() - t0, 1), "folder": folder,
            "n_trajectories": len(trajs), "n_refolded": len(refolded), "n_ranked": len(ranked), "traj_log": traj_log,
            "workers_per_gpu": job["workers_per_gpu"], "coldspots": job["coldspots"],
            "ranked_sequences": [r.get("Binder_Sequence", "") for r in ranked],
            "refolded_columns": list(refolded[0].keys()) if refolded else [],
            "ranked_columns": list(ranked[0].keys()) if ranked else []}


@app.function(timeout=900, volumes={"/out": vol})
def merge_run(run_id: str) -> str:
    """Merged CSV (name, sequence, epitope, metrics) of the accepted designs of one run."""
    vol.reload()
    root = Path("/out") / run_id
    rows = []
    for worker in sorted(p for p in root.iterdir() if p.is_dir()):
        epitope = worker.name.split("_seed")[0]
        for r in _read_csv(f"{worker}/3_Ranked/!_Ranked.csv"):
            seq = r.get("Binder_Sequence", "")
            rows.append({"name": f"{worker.name}_{r.get('design', r.get('hash', ''))}", "sequence": seq,
                         "epitope": epitope, "metrics": json.dumps({k: v for k, v in r.items() if k != "Binder_Sequence"})})
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=["name", "sequence", "epitope", "metrics"])
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def _job(run_id, epitope, seed, n_designs, max_traj, pdb_text):
    return {"run_id": run_id, "epitope": epitope, "seed": seed, "n_designs": n_designs, "max_trajectories": max_traj,
            "hotspots": EPITOPES[epitope], "coldspots": COLDSPOTS[epitope], "lengths": BINDER_LENGTHS, "aa_bias": OMIT,
            "mpnn_variant": MPNN_VARIANT, "workers_per_gpu": WORKERS_PER_GPU, "pdb_text": pdb_text}


@app.local_entrypoint()
def main(smoke_test: bool = False, full: bool = False, download: bool = False, run_id: str = "",
         designs_per_worker: int = 28, max_trajectories: int = 0):
    if sum([smoke_test, full, download]) != 1:
        raise SystemExit("choose exactly one of --smoke-test, --full, --download")
    if download:
        if not run_id:
            raise SystemExit("--download needs --run-id")
        out = HERE / "bindcraft_raw.csv"
        out.write_text(merge_run.remote(run_id), encoding="utf-8", newline="")
        print(f"wrote {out}")
        print(f"structures: modal volume get {VOLUME_NAME} {run_id} gc_project/bindcraft_out")
        return
    pdb_text = TARGET_PDB.read_text()
    stamp = time.strftime("%y%m%d%H%M")
    if smoke_test:
        run_id = run_id or f"smoke_{stamp}"
        # 2 GPUs, one per epitope; 2 accepted designs wanted but acceptance (i_pTM >= 0.7) is unlikely, so the run is capped
        cap = max_trajectories or 12
        jobs = [_job(run_id, "epitope1", 1001, 2, cap, pdb_text), _job(run_id, "epitope2", 2001, 2, cap, pdb_text)]
    else:
        run_id = run_id or f"full_{stamp}"
        cap = max_trajectories or 1500
        jobs = [_job(run_id, "epitope1", 1000 + i, designs_per_worker, cap, pdb_text) for i in range(1, 6)] + \
               [_job(run_id, "epitope2", 2000 + i, designs_per_worker, cap, pdb_text) for i in range(1, 6)]
    print(f"run_id={run_id} gpu={GPU} workers={len(jobs)} accel={ACCEL}")
    results = list(run_worker.map(jobs, return_exceptions=True))
    for r in results:
        if isinstance(r, Exception):
            print("WORKER FAILED:", repr(r))
            continue
        seqs = r["ranked_sequences"]
        print(json.dumps({k: v for k, v in r.items() if k not in ("ranked_sequences", "traj_log")}, indent=1))
        print("  trajectory log (elapsed since worker start):")
        for ln in r["traj_log"][:40]:
            print("   ", ln)
        for s in seqs:
            print(f"  accepted seq len={len(s)} cys={s.count('C')} {s}")
    print(f"volume: {VOLUME_NAME}/{run_id}   merge: modal run gc_project/run_bindcraft_modal.py --download --run-id {run_id}")
