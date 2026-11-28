"""Boltz-2 + ipSAE on Modal for the Hantaan Gc binders. Adaptation of adaptyvbio/nipah_ipsae_pipeline (MIT, commit 80e0d56).

What is the same as the Adaptyv notebook: Boltz-2 (`boltz predict --write_full_pae`), target = chain A WITH an MSA, binder = chain B with
`msa: empty` (binder sequences never leave Modal), ipsae.py with pae_cutoff 15 and dist_cutoff 15 (ipsae.py is vendored unchanged).
What changed for Gc: target = Gc residues 15-311 (297 aa, mosaic_inputs.json) instead of the Nipah G protein; the target MSA is built once
from the public MSA server (`--make-msa`, sends ONLY the public Gc sequence) and saved as gc_target.a3m, instead of nipah.a3m;
5 diffusion samples per design instead of 1 (i_pTM of a single sample is very noisy), seed 42; controls are added to every run.

    # 0. once: target MSA  ->  gc_project/ipsae_pipeline/gc_target.a3m
    modal run gc_project/ipsae_pipeline/run_boltz_ipsae_modal.py --make-msa-only
    # 1. score a list (name,sequence CSV or FASTA, flag --designs); modes: msa (Adaptyv-like) | nomsa (target single sequence) | both
    modal run --detach gc_project/ipsae_pipeline/run_boltz_ipsae_modal.py --designs gc_project/candidates/candidates_clean.csv --mode both --run-id clean39
    # 2. download structures + per-design json, then analyse (site check + ranking)
    modal volume get gc-boltz-ipsae clean39 <local dir>
    python -I gc_project/ipsae_pipeline/analyze_ipsae.py <local dir> --list gc_project/candidates/candidates_clean.csv --out ipsae_clean39.csv

Choose the workspace with `--profile` or the MODAL_PROFILE environment variable. One L40S per design (about 2-3 minutes), all designs in parallel.
"""
import csv
import json
import os
import random
import subprocess
import sys
import time
from pathlib import Path

import modal

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from boltz_simple import image as _bz_image, weights, CACHE  # noqa: E402

image = _bz_image.add_local_python_source("boltz_simple").add_local_file(str(HERE / "ipsae.py"), "/opt/ipsae.py")
out_vol = modal.Volume.from_name("gc-boltz-ipsae", create_if_missing=True)
app = modal.App(os.environ.get("IPSAE_APP", "gc-boltz-ipsae"), image=image)
GPU = os.environ.get("BOLTZ_GPU", "L40S,A100-40GB,L4").split(",")      # first choice, then fallbacks (more GPUs available at once)
A3M = HERE / "gc_target.a3m"
PAE_CUTOFF, DIST_CUTOFF = 15, 15


def target_seq() -> str:
    t = json.loads((HERE.parent / "mosaic_inputs.json").read_text())["targetSequence"]
    assert len(t) == 297, len(t)
    return t


def yaml_for(target: str, binder: str, msa: bool) -> str:
    y = f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {target}\n"
    y += "      msa: /work/gc_target.a3m\n" if msa else "      msa: empty\n"
    y += f"  - protein:\n      id: B\n      sequence: {binder}\n      msa: empty\n"
    return y


@app.function(gpu=GPU, timeout=60 * 60, volumes={CACHE: weights})
def make_msa(target: str) -> dict:
    """Run Boltz on the target alone with the public MSA server and return every file it wrote under an msa folder."""
    import tempfile
    d = Path(tempfile.mkdtemp())
    (d / "t.yaml").write_text(f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {target}\n")
    r = subprocess.run(["boltz", "predict", str(d / "t.yaml"), "--out_dir", str(d / "o"), "--cache", CACHE, "--use_msa_server",
                        "--seed", "42", "--diffusion_samples", "1"], capture_output=True, text=True)
    print((r.stdout + r.stderr)[-2500:], flush=True)
    files = {str(p.relative_to(d / "o")): p.read_text(errors="replace") for p in (d / "o").rglob("*")
             if p.is_file() and p.suffix in (".a3m", ".csv") and "msa" in str(p)}
    return {"rc": r.returncode, "files": files}


def parse_ipsae(txt: Path) -> dict:
    """ipsae.py writes a comma separated table; returns {'max': row, 'A->B': row, 'B->A': row} with numeric columns only."""
    lines = [l for l in txt.read_text().splitlines() if l.strip() and not l.startswith("#")]
    head = [h.strip() for h in lines[0].split(",")]
    assert "Type" in head, f"unexpected ipsae header: {lines[0][:120]}"
    out = {}
    for l in lines[1:]:
        d = dict(zip(head, [x.strip() for x in l.split(",")]))
        key = "max" if d["Type"] == "max" else f"{d['Chn1']}->{d['Chn2']}"
        row = {}
        for k, v in d.items():
            if k in ("Chn1", "Chn2", "Type", "Model", "PAE", "Dist"):
                continue
            try:
                row[k] = float(v)
            except ValueError:
                pass
        out[key] = row
    return out


@app.function(gpu=GPU, timeout=60 * 60, volumes={CACHE: weights, "/out": out_vol})
def score(job: dict) -> dict:
    t0 = time.time()
    w = Path("/work")
    w.mkdir(exist_ok=True)
    d = Path("/out", job["run_id"], job["mode"], job["name"])
    d.mkdir(parents=True, exist_ok=True)
    if job["msa"]:
        (w / "gc_target.a3m").write_text(job["a3m"])
    yml = w / f"{job['name']}.yaml"
    yml.write_text(yaml_for(job["target"], job["sequence"], job["msa"]))
    (d / "input.yaml").write_text(yml.read_text())
    outdir = Path("/tmp") / f"o_{job['name']}_{job['mode']}"
    cmd = ["boltz", "predict", str(yml), "--out_dir", str(outdir), "--cache", CACHE, "--seed", "42", "--write_full_pae", "--diffusion_samples", "5"]
    print("RUN:", " ".join(cmd), flush=True)
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    tail = []
    for line in proc.stdout:                       # stream so a stuck job can be diagnosed from `modal app logs`
        tail.append(line)
        tail = tail[-40:]
        print(f"[{time.time() - t0:6.0f}s] {line}", end="", flush=True)
    r = type("R", (), {"returncode": proc.wait(), "stdout": "".join(tail), "stderr": ""})()
    print(f"boltz finished rc={r.returncode} after {time.time() - t0:.0f}s", flush=True)
    pred = next(iter(outdir.glob("boltz_results_*/predictions/*")), None)
    res = {"name": job["name"], "mode": job["mode"], "rc": r.returncode, "seconds": None, "models": {}}
    if pred is None:
        res["error"] = (r.stdout + r.stderr)[-1500:]
        return res
    stem = pred.name
    for i in range(5):
        cif, pae = pred / f"{stem}_model_{i}.cif", pred / f"pae_{stem}_model_{i}.npz"
        if not cif.exists() or not pae.exists():
            continue
        p = subprocess.run([sys.executable, "/opt/ipsae.py", str(pae), str(cif), str(PAE_CUTOFF), str(DIST_CUTOFF)], capture_output=True, text=True, timeout=300)
        print(f"ipsae model_{i} rc={p.returncode} at {time.time() - t0:.0f}s", flush=True)
        txt = pred / f"{stem}_model_{i}_{PAE_CUTOFF:02d}_{DIST_CUTOFF:02d}.txt"
        conf = json.loads((pred / f"confidence_{stem}_model_{i}.json").read_text())
        res["models"][i] = {"ipsae": parse_ipsae(txt) if txt.exists() else {"error": (p.stdout + p.stderr)[-500:]},
                            "confidence_score": conf.get("confidence_score"), "iptm": conf.get("iptm"), "ptm": conf.get("ptm"),
                            "complex_plddt": conf.get("complex_plddt")}
        (d / f"model_{i}.cif").write_bytes(cif.read_bytes())
        if txt.exists():
            (d / f"model_{i}_ipsae.txt").write_text(txt.read_text())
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
def main(make_msa_only: bool = False, designs: str = "", mode: str = "both", run_id: str = "", limit: int = 0, no_controls: bool = False):
    """--make-msa-only builds gc_target.a3m; otherwise --designs <csv|fasta> scores every design."""
    tgt = target_seq()
    if make_msa_only:
        res = make_msa.remote(tgt)
        print("rc", res["rc"], "files:", {k: len(v) for k, v in res["files"].items()})
        a3m = next((v for k, v in res["files"].items() if k.endswith(".a3m")), None)
        if a3m is None:  # boltz2 sometimes writes the MSA as csv (key,sequence): convert to a3m
            csvtxt = next((v for k, v in res["files"].items() if k.endswith(".csv")), None)
            assert csvtxt, "no MSA file returned"
            lines = csvtxt.splitlines()[1:]
            a3m = "".join(f">{i}\n{l.split(',', 1)[1]}\n" for i, l in enumerate(lines) if "," in l)
        assert a3m.splitlines()[1].replace("-", "") == tgt, "first MSA sequence is not the query"
        a3m = a3m.replace("\x00", "")          # ColabFold a3m files end with NUL bytes; Boltz crashes on them
        A3M.write_bytes(a3m.replace("\r", "").encode())
        print(f"wrote {A3M}: {a3m.count('>')} sequences")
        return
    assert designs, "give --designs <csv|fasta> (or --make-msa-only)"
    items = read_list(Path(designs))
    if limit:
        items = items[:limit]
    if not no_controls:
        scfv = Path(HERE.parent / "ref_scfv.fasta").read_text().splitlines()[1].strip()
        rnd = random.Random(0)
        ctr = [("ctrl_scfvA5_positive", scfv)]
        for k in (0, 1):
            sh = list(items[k][1])
            rnd.shuffle(sh)
            ctr.append((f"ctrl_shuffled_{items[k][0]}", "".join(sh)))
        items = items + ctr
    modes = ["msa", "nomsa"] if mode == "both" else [mode]
    a3m = A3M.read_text() if "msa" in modes else ""
    if "msa" in modes:
        assert A3M.exists(), "run --make-msa-only first"
    rid = run_id or f"ipsae_{time.strftime('%y%m%d%H%M')}"
    jobs = [{"run_id": rid, "name": n, "sequence": s, "mode": m, "msa": m == "msa", "a3m": a3m, "target": tgt} for m in modes for n, s in items]
    print(f"run_id={rid} designs={len(items)} modes={modes} jobs={len(jobs)} gpu={GPU}", flush=True)
    results = []
    for r in score.map(jobs, return_exceptions=True):
        if isinstance(r, Exception):
            print("JOB FAILED:", repr(r))
            continue
        results.append(r)
        best = max((m["ipsae"].get("max", {}).get("ipSAE", 0) for m in r["models"].values()), default=0)
        print(f"{r['mode']:5} {r['name']:34} rc={r['rc']} models={len(r['models'])} best ipSAE={best:.3f} {r['seconds']}s", flush=True)
    (HERE / f"ipsae_{rid}_summary.json").write_text(json.dumps(results))
    print(f"volume gc-boltz-ipsae/{rid}; summary {HERE / f'ipsae_{rid}_summary.json'}")
