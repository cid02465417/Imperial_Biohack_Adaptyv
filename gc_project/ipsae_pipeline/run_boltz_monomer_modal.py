"""Boltz-2 monomer-only run on Modal: the binder chain alone, `msa: empty`, 3 diffusion samples, seed 42.

    modal run gc_project/ipsae_pipeline/run_boltz_monomer_modal.py --designs a.csv,b.csv --run-id mono79
    modal volume get --force gc-boltz-ipsae-mono mono79 <local dir>
    python -I gc_project/ipsae_pipeline/analyze_monomer.py ...        # mean pLDDT + free-vs-bound backbone RMSD

--designs: one or more CSV/FASTA files (name,sequence), comma separated. Choose the workspace with MODAL_PROFILE or --profile.
"""
import csv
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from boltz_simple import image as _bz_image, weights, CACHE  # noqa: E402

image = _bz_image.add_local_python_source("boltz_simple")
out_vol = modal.Volume.from_name("gc-boltz-ipsae-mono", create_if_missing=True)
app = modal.App(os.environ.get("MONO_APP", "gc-boltz-mono"), image=image)
GPU = os.environ.get("BOLTZ_GPU", "L40S,A100-40GB,L4").split(",")


@app.function(gpu=GPU, timeout=30 * 60, volumes={CACHE: weights, "/out": out_vol})
def monomer(job: dict) -> dict:
    t0 = time.time()
    d = Path("/out", job["run_id"], job["name"])
    d.mkdir(parents=True, exist_ok=True)
    yml = Path("/tmp") / f"{job['name']}.yaml"
    yml.write_text(f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {job['sequence']}\n      msa: empty\n")
    outdir = Path("/tmp") / f"o_{job['name']}"
    cmd = ["boltz", "predict", str(yml), "--out_dir", str(outdir), "--cache", CACHE, "--seed", "42", "--diffusion_samples", "3"]
    print("RUN:", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    tail = []
    for line in proc.stdout:
        tail = (tail + [line])[-30:]
    rc = proc.wait()
    pred = next(iter(outdir.glob("boltz_results_*/predictions/*")), None)
    res = {"name": job["name"], "rc": rc, "models": {}}
    if pred is None:
        res["error"] = "".join(tail)[-1200:]
        return res
    for i in range(3):
        cif = pred / f"{pred.name}_model_{i}.cif"
        conf = pred / f"confidence_{pred.name}_model_{i}.json"
        if cif.exists():
            (d / f"model_{i}.cif").write_bytes(cif.read_bytes())
            c = json.loads(conf.read_text()) if conf.exists() else {}
            res["models"][i] = {"complex_plddt": c.get("complex_plddt"), "ptm": c.get("ptm")}
    res["seconds"] = round(time.time() - t0, 1)
    (d / "result.json").write_text(json.dumps(res))
    out_vol.commit()
    return res


def read_list(path: Path) -> list:
    if path.suffix.lower() in (".fa", ".fasta", ".faa"):
        recs = path.read_text().split(">")[1:]
        return [(r.split("\n")[0].split()[0], "".join(r.split("\n")[1:]).strip()) for r in recs]
    return [(r["name"], r["sequence"].strip()) for r in csv.DictReader(open(path, newline="", encoding="utf-8"))]


@app.local_entrypoint()
def main(designs: str, run_id: str = "", limit: int = 0):
    items = []
    for p in designs.split(","):
        items += read_list(Path(p))
    items = list(dict(items).items())            # unique names
    if limit:
        items = items[:limit]
    rid = run_id or f"mono_{time.strftime('%y%m%d%H%M')}"
    print(f"run_id={rid} designs={len(items)} gpu={GPU}", flush=True)
    jobs = [{"run_id": rid, "name": n, "sequence": s} for n, s in items]
    ok = 0
    for r in monomer.map(jobs, return_exceptions=True):
        if isinstance(r, Exception):
            print("JOB FAILED:", repr(r), flush=True)
            continue
        ok += bool(r["models"])
        pl = [m["complex_plddt"] for m in r["models"].values() if m["complex_plddt"] is not None]
        print(f"mono  {r['name']:34} rc={r['rc']} models={len(r['models'])} plddt={sum(pl) / len(pl) if pl else float('nan'):.3f} {r.get('seconds')}s", flush=True)
    print(f"volume gc-boltz-ipsae-mono/{rid}; {ok}/{len(items)} designs with models")
