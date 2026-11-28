"""Positive-control calibration with Boltz-2 on Modal (reuses the image/weights volume of ../boltz_simple.py).

    modal run --detach gc_project/run_boltz_control_modal.py            # 4 runs in parallel
    modal volume get gc-boltz-control <run-id> <dir>                    # then: python -I gc_project/analyze_boltz_control.py <dir>

Runs (target = Gc residues 15-311, 297 aa, chain A; binder = chain B):
  A  scFv A5 core (236 aa), no MSA            B  scFv A5 core, MSA server for both chains
  C  BoltzGen spec_3 (111 aa), no MSA         D  spec_3, MSA for the TARGET only (binder single-sequence, 'msa: empty')
Only public sequences (Gc target, scFv A5 from PDB 5LJY) are ever sent to the public MSA server; the de novo design spec_3 is NOT.
5 diffusion samples per run (BoltzGen's refolding also uses 5), seed 42.
"""
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from boltz_simple import image as _bz_image, weights, CACHE  # noqa: E402

image = _bz_image.add_local_python_source("boltz_simple")
out_vol = modal.Volume.from_name("gc-boltz-control", create_if_missing=True)
app = modal.App("gc-boltz-control", image=image)
GPU = os.environ.get("BOLTZ_GPU", "L40S")

SPEC3 = "QTVLTQPPSVSASAGGTATISGSGSSSGVGGGGAAWLQQAPGKERRGVGEGGAGAGSGVGDRFSGSGSGTTATLTISGLQPEDEATYYWAAGDTASGKLVFGGGTKLTVLS"


def yaml_for(target: str, binder: str, msa_target: bool, msa_binder: bool) -> str:
    y = "sequences:\n"
    for cid, seq, use in (("A", target, msa_target), ("B", binder, msa_binder)):
        y += f"  - protein:\n      id: {cid}\n      sequence: {seq}\n"
        if not use:
            y += "      msa: empty\n"
    return y


@app.function(gpu=GPU, timeout=60 * 60, volumes={CACHE: weights, "/out": out_vol})
def predict(job: dict) -> dict:
    t0 = time.time()
    d = Path("/out", job["run_id"], job["name"])
    d.mkdir(parents=True, exist_ok=True)
    (d / "input.yaml").write_text(job["yaml"])
    cmd = ["boltz", "predict", str(d / "input.yaml"), "--out_dir", str(d / "boltz"), "--cache", CACHE, "--seed", "42",
           "--write_full_pae", "--diffusion_samples", "5"]
    if job["use_msa_server"]:
        cmd.append("--use_msa_server")
    print("RUN:", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, capture_output=True, text=True)
    print((r.stdout + r.stderr)[-3000:], flush=True)
    out_vol.commit()
    conf = {}
    for f in (d / "boltz").rglob("confidence_*.json"):
        conf[f.name] = json.loads(f.read_text())
    gpu = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"], capture_output=True, text=True).stdout.strip()
    return {"name": job["name"], "returncode": r.returncode, "seconds": round(time.time() - t0, 1), "gpu": gpu,
            "msa_server": job["use_msa_server"], "n_confidence_files": len(conf), "confidence": conf}


@app.local_entrypoint()
def main(run_id: str = ""):
    ref = Path(HERE / "ref_scfv.fasta").read_text().splitlines()
    scfv = ref[1].strip()
    target = json.loads(Path(HERE / "mosaic_inputs.json").read_text())["targetSequence"]
    assert len(target) == 297 and len(scfv) == 236, (len(target), len(scfv))
    rid = run_id or f"control_{time.strftime('%y%m%d%H%M')}"
    jobs = [
        {"run_id": rid, "name": "A_scfv_noMSA", "yaml": yaml_for(target, scfv, False, False), "use_msa_server": False},
        {"run_id": rid, "name": "B_scfv_MSA", "yaml": yaml_for(target, scfv, True, True), "use_msa_server": True},
        {"run_id": rid, "name": "C_spec3_noMSA", "yaml": yaml_for(target, SPEC3, False, False), "use_msa_server": False},
        {"run_id": rid, "name": "D_spec3_targetMSA", "yaml": yaml_for(target, SPEC3, True, False), "use_msa_server": True},
    ]
    print(f"run_id={rid} gpu={GPU}")
    for res in predict.map(jobs, return_exceptions=True):
        if isinstance(res, Exception):
            print("JOB FAILED:", repr(res))
            continue
        print(json.dumps({k: v for k, v in res.items() if k != "confidence"}))
        for fn, c in sorted(res["confidence"].items()):
            print("  ", fn, {k: round(v, 3) for k, v in c.items() if isinstance(v, float) and k in ("confidence_score", "ptm", "iptm", "complex_plddt", "complex_iplddt")})
    print(f"volume gc-boltz-control/{rid}")
