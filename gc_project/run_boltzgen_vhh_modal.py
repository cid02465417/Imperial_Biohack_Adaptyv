"""BoltzGen NANOBODY (VHH) design on Modal for the hantavirus Gc target (workspace cid02465417, profile credits230).

    modal run gc_project/run_boltzgen_vhh_modal.py --sanity                        # 1 GPU, 2 designs, epitope 1
    modal run --detach gc_project/run_boltzgen_vhh_modal.py --full --confirm        # 4 GPUs: 2 per epitope, 25 designs each = 100 VHH
    modal run gc_project/run_boltzgen_vhh_modal.py --download --run-id <id>         # merged CSV -> gc_project/boltzgen_vhh_raw.csv
    modal volume get gc-boltzgen-vhh-out <run-id> <local dir>                       # raw CIF (keep them out of git)

Design choices:
  * target = 5LJY.cif chain A, include res_index 15..311 (PDB numbering == construct numbering);
  * VHH = BoltzGen native protocol `nanobody-anything`: fixed framework from example/nanobody_scaffolds (7eow, 7xl0, 8coh, 8z8v at
    commit 247b9bb), only CDR1/CDR2/CDR3 designed (design_insertions give variable loop lengths); Cys avoided in inverse folding;
  * binding = tight hotspots_tight.json sub-patches (<= 16 A), not_binding = the 19 glycan coldspots ONLY;
  * GPU H100 (A100-80GB fallback); one worker per GPU; outputs on the Volume gc-boltzgen-vhh-out.
"""
import csv
import io
import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "biomodals"))
from modal_boltzgen import image as _bg_image  # noqa: E402  same build steps => Modal reuses the cached layers

image = _bg_image.add_local_python_source("modal_boltzgen")
GPUS = os.environ.get("BG_GPU", "H100,A100-80GB").split(",")          # first choice, then fallback
TIMEOUT_MIN = int(os.environ.get("TIMEOUT_MIN", 180))
VOLUME_NAME = "gc-boltzgen-vhh-out"

HOTSPOTS = {
    "epitope1": "85,94,95,97,100,102,137,139",
    "epitope2": "65,67,68,69,147,148,150,152,193,194,195",
}
COLDSPOTS_19 = "34,191,203,204,207,273,274,277,278,280,282,283,284,292,294,296,297,298,299"
# optional: coldspots closer than 8 A to an epitope-2 hotspot (A191 4.2 A, A292 4.0 A, A294 7.4 A) removed
COLDSPOTS_EPI2_PRUNED = "34,203,204,207,273,274,277,278,280,282,283,284,296,297,298,299"
CIF_NAME = "5LJY.cif"

app = modal.App(os.environ.get("BG_APP", "gc-boltzgen-vhh"), image=image)
vol = modal.Volume.from_name(VOLUME_NAME, create_if_missing=True)


def tight_hotspots() -> dict:
    """Tight sub-patches written by select_hotspots.py (max CA span <= 16 A); falls back to the full lists."""
    p = HERE / "hotspots_tight.json"
    if p.exists():
        d = json.loads(p.read_text())
        return {k: v["hotspots"] for k, v in d.items()}
    return dict(HOTSPOTS)


SCAFFOLDS = ["7eow", "7xl0", "8coh", "8z8v"]


def spec_yaml(epitope: str, coldspots: str, hotspots: str) -> str:
    scaf = chr(10).join(f"        - nanobody_scaffolds/{n}.yaml" for n in SCAFFOLDS)
    return f"""entities:
  - file:
      path: {CIF_NAME}
      include:
        - chain:
            id: A
            res_index: 15..311
      binding_types:
        - chain:
            id: A
            binding: {hotspots}
            not_binding: {coldspots}
  - file:
      path:
{scaf}
"""


def scaffold_files() -> dict:
    d = HERE / "data" / "nanobody_scaffolds"
    return {f"nanobody_scaffolds/{p.name}": p.read_bytes() for p in sorted(d.iterdir()) if p.suffix in (".yaml", ".cif")}


def find_cif() -> bytes:
    for p in (HERE / "data" / CIF_NAME, HERE.parent / "data" / "target" / CIF_NAME):
        if p.exists():
            return p.read_bytes()
    import urllib.request
    print("downloading 5LJY.cif from RCSB")
    with urllib.request.urlopen("https://files.rcsb.org/download/5LJY.cif", timeout=60) as r:
        data = r.read()
    (HERE / "data").mkdir(exist_ok=True)
    (HERE / "data" / CIF_NAME).write_bytes(data)
    return data


def _committer(stop):
    while not stop.wait(120):
        try:
            vol.commit()
        except Exception as e:
            print("volume commit failed:", e, flush=True)


@app.function(gpu=GPUS, timeout=TIMEOUT_MIN * 60, volumes={"/out": vol})
def boltzgen_worker(job: dict) -> dict:
    t0 = time.time()
    outdir = f"/out/{job['run_id']}/{job['name']}"
    indir = Path(f"/tmp/in_{job['name']}")
    indir.mkdir(parents=True, exist_ok=True)
    (indir / "spec.yaml").write_text(job["yaml"])
    (indir / CIF_NAME).write_bytes(job["cif"])
    for rel, content in job["scaffolds"].items():
        (indir / rel).parent.mkdir(parents=True, exist_ok=True)
        (indir / rel).write_bytes(content)
    Path(outdir).mkdir(parents=True, exist_ok=True)
    Path(outdir, "spec.yaml").write_text(job["yaml"])
    gpu = subprocess.run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"],
                         capture_output=True, text=True).stdout.strip()
    print("GPU:", gpu, flush=True)
    print(job["yaml"], flush=True)
    stop = threading.Event()
    threading.Thread(target=_committer, args=(stop,), daemon=True).start()
    rc = None
    check_tail = ""
    try:
        chk = subprocess.run(["boltzgen", "check", str(indir / "spec.yaml")], capture_output=True, text=True, cwd=str(indir))
        check_tail = (chk.stdout + chk.stderr)[-1500:]
        print("boltzgen check rc", chk.returncode, "\n", check_tail, flush=True)
        for f in indir.rglob("*"):  # keep whatever `check` wrote (annotated mmcif) next to the results
            if f.is_file() and f.name not in ("spec.yaml", CIF_NAME) and "nanobody_scaffolds" not in f.parts and f.stat().st_size < 20_000_000:
                dst = Path(outdir, "check", f.relative_to(indir))
                dst.parent.mkdir(parents=True, exist_ok=True)
                dst.write_bytes(f.read_bytes())
        cmd = ["boltzgen", "run", str(indir / "spec.yaml"), "--output", outdir, "--protocol", "nanobody-anything",
               "--num_designs", str(job["num_designs"]), "--budget", str(job["num_designs"]),
               "--reuse"]
        print("RUN:", " ".join(cmd), flush=True)
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, cwd=str(indir))
        for line in proc.stdout:
            print(f"[{time.time() - t0:7.0f}s] {line}", end="", flush=True)
        rc = proc.wait()
    finally:
        stop.set()
        vol.commit()
    files = sorted(str(p.relative_to(outdir)) for p in Path(outdir).rglob("*") if p.is_file())
    metrics = Path(outdir, "final_ranked_designs", "all_designs_metrics.csv")
    Path(outdir, "worker_summary.json").write_text(json.dumps({"name": job["name"], "epitope": job["epitope"], "returncode": rc, "gpu": gpu,
                                                               "seconds": round(time.time() - t0, 1), "hotspots": job["hotspots"],
                                                               "num_designs": job["num_designs"], "metrics_present": metrics.exists()}))
    vol.commit()
    return {"name": job["name"], "epitope": job["epitope"], "returncode": rc, "gpu": gpu, "seconds": round(time.time() - t0, 1),
            "outdir": outdir, "n_files": len(files), "check_tail": check_tail,
            "metrics_head": metrics.read_text()[:1800] if metrics.exists() else None,
            "tree_sample": [f for f in files if f.endswith((".csv", ".pdf"))][:20]}


@app.function(timeout=900, volumes={"/out": vol})
def merge_run(run_id: str) -> str:
    """name, sequence, epitope, length, n_cys, metrics (JSON) for every design of one run (all designs, not only the budget set)."""
    vol.reload()
    rows = []
    for worker in sorted(p for p in Path("/out", run_id).iterdir() if p.is_dir()):
        m = worker / "final_ranked_designs" / "all_designs_metrics.csv"
        if not m.exists():
            continue
        data = list(csv.DictReader(open(m, newline="")))
        if not data:
            continue
        seqcol = "designed_chain_sequence" if "designed_chain_sequence" in data[0] else next((c for c in data[0] if "sequence" in c.lower() and set((data[0][c] or "x").upper()) <= set("ACDEFGHIKLMNPQRSTVWY")), None)
        namecol = next((c for c in data[0] if c.lower() in ("id", "design", "design_id", "name", "file_name")), list(data[0])[0])
        for r in data:
            s = (r.get(seqcol) or "").strip().upper() if seqcol else ""
            rows.append({"name": f"{worker.name}_{r.get(namecol)}", "sequence": s, "epitope": worker.name.split("_")[0],
                         "length": len(s), "n_cys": s.count("C"), "metrics": json.dumps({k: v for k, v in r.items() if k != seqcol})})
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=["name", "sequence", "epitope", "length", "n_cys", "metrics"])
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


@app.local_entrypoint()
def main(sanity: bool = False, full: bool = False, confirm: bool = False, download: bool = False, run_id: str = "",
         designs_per_worker: int = 25, prune_epitope2_coldspots: bool = False, tight: bool = True, workers_per_epitope: int = 2,
         sanity_designs: int = 2):
    if sum([sanity, full, download]) != 1:
        raise SystemExit("choose exactly one of --sanity, --full (with --confirm), --download")
    if download:
        out = HERE / "boltzgen_vhh_raw.csv"
        out.write_text(merge_run.remote(run_id), encoding="utf-8", newline="")
        print(f"wrote {out}\nraw structures: modal volume get {VOLUME_NAME} {run_id} <dir>   (do NOT commit CIF/PDB)")
        return
    cif = find_cif()
    stamp = time.strftime("%y%m%d%H%M")

    hs = dict(HOTSPOTS) if not tight else tight_hotspots()
    print("hotspots used:", hs)

    def job(rid, name, epi, n):
        cold = COLDSPOTS_EPI2_PRUNED if (epi == "epitope2" and prune_epitope2_coldspots) else COLDSPOTS_19
        return {"run_id": rid, "name": name, "epitope": epi, "num_designs": n, "hotspots": hs[epi],
                "yaml": spec_yaml(epi, cold, hs[epi]), "cif": cif, "scaffolds": scaffold_files()}

    if sanity:
        rid = run_id or f"sanity_{stamp}"
        jobs = [job(rid, "epitope1_w1", "epitope1", sanity_designs)]
    else:
        if not confirm:
            raise SystemExit("--full launches 4 GPUs; add --confirm")
        rid = run_id or f"full_{stamp}"
        jobs = [job(rid, f"epitope1_w{i}", "epitope1", designs_per_worker) for i in range(1, workers_per_epitope + 1)] + \
               [job(rid, f"epitope2_w{i}", "epitope2", designs_per_worker) for i in range(1, workers_per_epitope + 1)]
    print(f"run_id={rid} app={app.name} gpus={GPUS} workers={len(jobs)} designs/worker={[j['num_designs'] for j in jobs]}")
    if full:
        # .spawn() submits every worker at once; with `modal run --detach` they keep running after this process ends.
        calls = [(j["name"], boltzgen_worker.spawn(j)) for j in jobs]
        manifest = {"run_id": rid, "gpus": GPUS, "hotspots": hs, "calls": {n: c.object_id for n, c in calls}}
        (HERE / f"boltzgen_vhh_{rid}_calls.json").write_text(json.dumps(manifest, indent=1))
        print(json.dumps(manifest, indent=1))
        print(f"spawned {len(calls)} workers; results on volume {VOLUME_NAME}/{rid} (worker_summary.json per worker when done)")
        return
    for r in boltzgen_worker.map(jobs, return_exceptions=True):
        if isinstance(r, Exception):
            print("WORKER FAILED:", repr(r))
            continue
        print(json.dumps({k: v for k, v in r.items() if k not in ("metrics_head", "check_tail")}, indent=1))
        print("metrics head:\n", r["metrics_head"])
    print(f"volume {VOLUME_NAME}/{rid}")
