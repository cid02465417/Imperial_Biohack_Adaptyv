"""Score designed binders on Modal: Boltz-2 complex prediction + ipSAE ranking.

    modal run modal_apps/boltz_score.py::warm        # once: cache Boltz weights
    modal run modal_apps/boltz_score.py::prepare_msa # once: build the target MSA
    modal run modal_apps/boltz_score.py::main --csv designs/generated.csv
    modal run modal_apps/boltz_score.py::candidates --which clean   # gc_project/candidates/

This is the step that benefits most from Modal: predicting N designs in complex
with Gc is embarrassingly parallel, so `.map()` fans it across N containers.
Hundreds of predictions go from hours to minutes.

Three things this file exists to get right:

1. **The target MSA is computed once and reused.** Boltz's --use_msa_server
   queries api.colabfold.com. Doing that per design means hundreds of identical
   requests for the same 457-residue target: slow, and rude to a free service.
   We build the MSA once, park it on the Volume, and point every job at it.
   The designed binder gets `msa: empty` - it is de novo, so an MSA is
   meaningless for it and Boltz documents `empty` for exactly this case.

2. **ipsae.py has a path bug we have to design around.** It locates its sibling
   files with `pae_file_path.replace("pae", "plddt")`, which replaces *every*
   occurrence in the whole path. Any directory named with "pae" in it breaks the
   script. So all working directories here are kept free of that substring, and
   design names are sanitised.

3. **Scoring is a separate step from generation** - BoltzGen made these
   sequences, Boltz-2 judges them - but the two are NOT independent models.
   BoltzGen's weight set includes `boltz2_conf_final.ckpt`, so it already uses a
   Boltz-2 confidence model internally. This is a second opinion from a relative,
   not a stranger. Do not describe it as independent validation; add ColabFold/AF2
   as a third filter if that matters. See docs/physics.md section 3.
"""
from __future__ import annotations

import pathlib

import modal

app = modal.App("gc-boltz-score")

cache = modal.Volume.from_name("gc-model-cache", create_if_missing=True)
work = modal.Volume.from_name("gc-work", create_if_missing=True)
VOLUMES = {"/cache": cache, "/work": work}

IPSAE_URL = "https://raw.githubusercontent.com/DunbrackLab/IPSAE/main/ipsae.py"

image = (
    modal.Image.from_registry(
        "nvidia/cuda:12.8.1-cudnn-devel-ubuntu22.04", add_python="3.12"
    )
    .apt_install("git", "wget", "curl", "libgomp1")
    .pip_install("boltz[cuda]==2.2.1", "numpy<2", "pandas")
    .run_commands(f"wget -q {IPSAE_URL} -O /opt/ipsae.py && head -3 /opt/ipsae.py")
    .env({"BOLTZ_CACHE": "/cache/boltz"})
)

GPU = "A100-40GB"
TARGET_FASTA = pathlib.Path(__file__).resolve().parent.parent / "data" / "target" / \
    "Gc_ectodomain_649_1105.fasta"
MSA_PATH = "/cache/msa/gc_target.a3m"
# Deliberately free of the substring "pae" - see note 2 in the module docstring.
WORKROOT = "/work/scored"


def _target_sequence() -> str:
    return "".join(
        l.strip() for l in TARGET_FASTA.read_text().splitlines() if not l.startswith(">")
    )


def _safe(name: str) -> str:
    """Design name usable as a filesystem stem and safe for ipsae.py."""
    out = "".join(c if (c.isalnum() or c in "._-") else "_" for c in name)
    return out.replace("pae", "p_ae") or "design"


@app.function(image=image, volumes=VOLUMES, timeout=3600)
def warm():
    """Pull Boltz-2 weights and CCD data onto the Volume once, on CPU."""
    import subprocess

    pathlib.Path("/cache/boltz").mkdir(parents=True, exist_ok=True)
    d = pathlib.Path("/tmp/w")
    d.mkdir(exist_ok=True)
    (d / "x.yaml").write_text(
        "version: 1\nsequences:\n  - protein:\n      id: A\n"
        "      sequence: MKTAYIAKQRQISFVKSHFSRQ\n      msa: empty\n"
    )
    # A tiny CPU prediction forces the weight + mols.tar download into the cache.
    subprocess.run(
        ["boltz", "predict", str(d / "x.yaml"), "--out_dir", "/tmp/wo",
         "--accelerator", "cpu", "--cache", "/cache/boltz",
         "--diffusion_samples", "1", "--sampling_steps", "10"],
        check=False,
    )
    cache.commit()
    for p in sorted(pathlib.Path("/cache/boltz").iterdir()):
        print("  cached:", p.name)


@app.function(image=image, gpu=GPU, volumes=VOLUMES, timeout=3600)
def prepare_msa():
    """Build the target MSA once via the ColabFold server and store it."""
    import shutil
    import subprocess

    seq = _target_sequence()
    d = pathlib.Path("/tmp/msa")
    d.mkdir(parents=True, exist_ok=True)
    (d / "target.yaml").write_text(
        f"version: 1\nsequences:\n  - protein:\n      id: A\n      sequence: {seq}\n"
    )
    subprocess.run(
        ["boltz", "predict", str(d / "target.yaml"), "--out_dir", str(d / "o"),
         "--use_msa_server", "--cache", "/cache/boltz",
         "--diffusion_samples", "1", "--sampling_steps", "20"],
        check=False,
    )
    found = sorted((d / "o").rglob("*.a3m")) + sorted((d / "o").rglob("*.csv"))
    print("MSA artefacts:", [str(p) for p in found])
    a3m = next((p for p in found if p.suffix == ".a3m"), None)
    if not a3m:
        print("No .a3m produced. Jobs will fall back to msa: empty for the target.")
        return False
    pathlib.Path(MSA_PATH).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(a3m, MSA_PATH)
    cache.commit()
    print(f"target MSA -> {MSA_PATH} ({pathlib.Path(MSA_PATH).stat().st_size} bytes)")
    return True


@app.function(image=image, gpu=GPU, volumes=VOLUMES, timeout=3600, retries=1)
def score_one(job: dict) -> dict:
    """Predict one binder-target complex and return its interface scores."""
    import json
    import subprocess

    name = _safe(job["name"])
    binder = job["sequence"].strip().upper()
    target = job.get("target") or _target_sequence()
    recycling = int(job.get("recycling", 3))
    samples = int(job.get("diffusion_samples", 1))

    d = pathlib.Path(WORKROOT) / name
    d.mkdir(parents=True, exist_ok=True)
    target_msa = MSA_PATH if pathlib.Path(MSA_PATH).exists() else "empty"

    (d / f"{name}.yaml").write_text(
        "version: 1\n"
        "sequences:\n"
        "  - protein:\n"
        "      id: A\n"
        f"      sequence: {binder}\n"
        "      msa: empty\n"
        "  - protein:\n"
        "      id: B\n"
        f"      sequence: {target}\n"
        f"      msa: {target_msa}\n"
    )

    r = subprocess.run(
        ["boltz", "predict", str(d / f"{name}.yaml"), "--out_dir", str(d),
         "--cache", "/cache/boltz", "--write_full_pae",
         "--recycling_steps", str(recycling), "--diffusion_samples", str(samples),
         "--output_format", "mmcif", "--override"],
        capture_output=True, text=True,
    )
    out = {"name": job["name"], "ok": False, "error": ""}
    if r.returncode != 0:
        out["error"] = (r.stderr or r.stdout)[-800:]
        return out

    pred = d / f"boltz_results_{name}" / "predictions" / name
    conf = pred / f"confidence_{name}_model_0.json"
    paef = pred / f"pae_{name}_model_0.npz"
    cif = pred / f"{name}_model_0.cif"
    if not conf.exists():
        out["error"] = f"no confidence json; tree={[str(p.name) for p in pred.rglob('*')][:20]}"
        return out

    c = json.loads(conf.read_text())
    out.update(
        ok=True,
        iptm=c.get("iptm"),
        ptm=c.get("ptm"),
        complex_plddt=c.get("complex_plddt"),
        complex_iplddt=c.get("complex_iplddt"),
        confidence_score=c.get("confidence_score"),
        length=len(binder),
        sequence=binder,
    )
    pci = c.get("pair_chains_iptm") or {}
    try:
        out["pair_iptm_AB"] = pci["0"]["1"]
    except (KeyError, TypeError):
        out["pair_iptm_AB"] = None

    # ipSAE needs pae_*.npz + plddt_*.npz + confidence_*.json + structure, together.
    if paef.exists() and cif.exists():
        ip = subprocess.run(
            ["python", "/opt/ipsae.py", str(paef), str(cif), "10", "10"],
            capture_output=True, text=True,
        )
        summary = pred / f"{name}_model_0_10_10.txt"
        if summary.exists():
            # Parse by header name, not column index, so a changed ipsae.py layout
            # cannot silently shift the numbers. Keep the stronger A->B / B->A row.
            lines = [l.split() for l in summary.read_text().splitlines() if l.strip()]
            hdr = next((f for f in lines if "ipSAE" in f and "Type" in f), None)
            best = None
            if hdr:
                ix = {h: i for i, h in enumerate(hdr)}
                for f in lines:
                    if f is hdr or len(f) <= ix["ipSAE"] or f[ix["Type"]] != "max":
                        continue
                    try:
                        v = float(f[ix["ipSAE"]])
                    except ValueError:
                        continue
                    if best is None or v > best[0]:
                        best = (v, {k: f[ix[k]] for k in ("nres1", "nres2", "pDockQ", "pDockQ2", "LIS")
                                    if k in ix and ix[k] < len(f)})
            if best:
                out["ipsae"] = best[0]
                out.update({k: float(v) for k, v in best[1].items()})
            else:
                out["ipsae"] = None
                out["error"] = "could not parse ipsae summary"
        else:
            out["ipsae"] = None
            out["error"] = f"ipsae produced no summary: {(ip.stderr or ip.stdout)[-300:]}"
    else:
        out["ipsae"] = None
        out["error"] = "missing pae npz or cif (did --write_full_pae take effect?)"

    work.commit()
    return out


META_COLS = ["aimed_epitope", "bound_site", "relation", "i_pTM", "min_pae",
             "n_coldspots", "flag_ig_like", "flag_ubiq_like", "source"]
OUT_COLS = ["name", "sequence", "length", "ipsae", "nres1", "nres2", "iptm",
            "pair_iptm_AB", "ptm", "complex_plddt", "complex_iplddt",
            "confidence_score", "pDockQ", "pDockQ2", "LIS", "site", "method", "error"]


def _run(csv, out_csv, limit=0, recycling=3, diffusion_samples=1):
    import csv as csvmod

    rows = list(csvmod.DictReader(pathlib.Path(csv).open(newline="")))
    if limit:
        rows = rows[:limit]
    names = [r["name"] for r in rows]
    assert len(set(map(_safe, names))) == len(names), "design names collide after sanitising"
    jobs = [
        {"name": r["name"], "sequence": r["sequence"],
         "recycling": recycling, "diffusion_samples": diffusion_samples}
        for r in rows if r.get("sequence")
    ]
    print(f"scoring {len(jobs)} designs from {csv} across Modal containers...")

    meta = {r["name"]: r for r in rows}
    results = []
    for res in score_one.map(jobs, order_outputs=False, return_exceptions=True):
        if isinstance(res, Exception):
            print("  container error:", res)
            continue
        src = meta.get(res["name"], {})
        res.setdefault("site", src.get("site", ""))
        res.setdefault("method", src.get("method", "boltzgen"))
        for k in META_COLS:
            if k in src:
                res.setdefault(k, src[k])
        if not res.get("sequence"):
            res["sequence"] = src.get("sequence", "")
        results.append(res)
        flag = "ok " if res.get("ok") else "ERR"
        print(f"  [{flag}] {res['name']}  ipsae={res.get('ipsae')}  iptm={res.get('iptm')}"
              f"  nres={res.get('nres1')}/{res.get('nres2')}"
              + (f"  {res['error'][:120]}" if res.get("error") else ""))

    good = [r for r in results if r.get("ok")]
    good.sort(key=lambda r: (r.get("ipsae") is None, -(r.get("ipsae") or 0)))
    dest = pathlib.Path(out_csv)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", newline="") as fh:
        w = csvmod.DictWriter(fh, fieldnames=OUT_COLS + META_COLS, extrasaction="ignore")
        w.writeheader()
        for r in good:
            w.writerow(r)
    print(f"\n{len(good)}/{len(jobs)} scored -> {dest}")
    if good:
        print(f"best ipSAE: {good[0].get('ipsae')}  ({good[0]['name']})")
    return good


@app.local_entrypoint()
def main(
    csv: str = "designs/generated.csv",
    out_csv: str = "designs/ranked.csv",
    limit: int = 0,
    recycling: int = 3,
    diffusion_samples: int = 1,
):
    _run(csv, out_csv, limit, recycling, diffusion_samples)
    print("\nNext:  python3 scripts/make_submission.py --score-column ipsae")


@app.local_entrypoint()
def candidates(
    which: str = "clean",   # clean | flagged | both  (clean always runs first)
    limit: int = 0,         # 0 = all; use 5 first
    recycling: int = 3,
    diffusion_samples: int = 1,
):
    """Score gc_project/candidates/ lists. Writes designs/ranked_<set>.csv.

        modal run modal_apps/boltz_score.py::candidates --limit 5
        modal run modal_apps/boltz_score.py::candidates --which clean
        modal run modal_apps/boltz_score.py::candidates --which flagged   # 200 designs, costs more
        modal run modal_apps/boltz_score.py::candidates --which both
    """
    base = pathlib.Path(__file__).resolve().parent.parent
    sets = {"clean": "candidates_clean", "flagged": "candidates_flagged_ig_ubiquitin"}
    order = ["clean", "flagged"] if which == "both" else [which]
    for k in order:
        stem = sets[k]
        _run(str(base / "gc_project" / "candidates" / f"{stem}.csv"),
             str(base / "designs" / f"ranked_{k}.csv"),
             limit, recycling, diffusion_samples)
