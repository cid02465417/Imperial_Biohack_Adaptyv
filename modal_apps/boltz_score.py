"""Score designed binders on Modal: Boltz-2 complex prediction + ipSAE ranking.

    modal run modal_apps/boltz_score.py::warm        # once: cache Boltz weights
    modal run modal_apps/boltz_score.py::prepare_msa # once: build the target MSA
    modal run modal_apps/boltz_score.py --csv designs/generated.csv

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
    # Needed before boltz: several dependencies are sdists built through
    # setuptools.build_meta, which this CUDA base image's pip lacks. Omitting
    # it fails the image build with "Cannot import 'setuptools.build_meta'".
    .pip_install("setuptools", "wheel", "packaging")
    # `numpy<2` is CORRECT here and must not be copied from this file to
    # boltzgen_design.py: boltz 2.2.1 requires numpy<2.0,>=1.26, while
    # boltzgen 0.3.2 pins numpy==2.0.2. The two apps need different numpy,
    # which is fine because they are separate images.
    .pip_install("boltz[cuda]==2.2.1", "numpy<2", "pandas")
    .run_commands(f"wget -q {IPSAE_URL} -O /opt/ipsae.py && head -3 /opt/ipsae.py")
    .env({"BOLTZ_CACHE": "/cache/boltz"})
)

GPU = "A100-40GB"
TARGET_FASTA = pathlib.Path(__file__).resolve().parent.parent / "data" / "target" / \
    "Gc_ectodomain_649_1105.fasta"
MSA_DIR = "/cache/msa"


def _target_msa() -> str:
    """Path of the stored target MSA, or "empty" if none was built.

    Resolved at call time in whichever container is running, rather than from a
    module constant: `prepare_msa` stores a .csv (Boltz's merged MSA) when it
    can and a .a3m otherwise, and `score_one` runs in a different container, so
    a constant set in one would never reach the other. .csv wins when both
    exist, matching what prepare_msa prefers.
    """
    for ext in (".csv", ".a3m"):
        p = pathlib.Path(MSA_DIR) / f"gc_target{ext}"
        if p.exists() and p.stat().st_size > 0:
            return str(p)
    return "empty"
# Deliberately free of the substring "pae" - see note 2 in the module docstring.
WORKROOT = "/work/scored"


def _target_sequence() -> str:
    """LOCAL ONLY. Never call this inside a Modal container.

    `TARGET_FASTA` is derived from `__file__`, and in a container this file
    sits at the image root, so parent.parent is `/` and the lookup becomes
    `/data/target/...` - a FileNotFoundError, because the repo's data
    directory is not shipped into the image. The target sequence is therefore
    read locally and passed in as an argument to every remote function.
    """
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
def build_msa(seq: str):
    """Build the target MSA once via the ColabFold server and store it.

    The sequence is passed in from the local entrypoint; see _target_sequence().
    """
    import shutil
    import subprocess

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
    for p in found:
        print(f"  MSA artefact: {p}  ({p.stat().st_size} bytes)")

    # Prefer Boltz's own `<name>_<n>.csv`: that is the MERGED MSA it built from
    # every ColabFold database. The raw .a3m files are per-database shards -
    # picking the first one alphabetically gets you `bfd.mgnify30...` alone,
    # a far thinner alignment than the one Boltz actually assembled. Boltz
    # accepts both .a3m and .csv for `msa:` (boltz/main.py), so reuse the csv.
    chosen = next((p for p in found if p.suffix == ".csv"), None)
    if chosen is None:
        chosen = max((p for p in found if p.suffix == ".a3m"),
                     key=lambda p: p.stat().st_size, default=None)
    if chosen is None:
        print("No MSA produced. Jobs will fall back to msa: empty for the target.")
        return False
    print(f"  chosen: {chosen.name}")
    dest = pathlib.Path(MSA_DIR) / f"gc_target{chosen.suffix}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(chosen, dest)
    cache.commit()
    print(f"target MSA -> {dest} ({dest.stat().st_size} bytes)")
    return True


@app.function(image=image, gpu=GPU, volumes=VOLUMES, timeout=3600, retries=1)
def score_one(job: dict) -> dict:
    """Predict one binder-target complex and return its interface scores."""
    import json
    import subprocess

    name = _safe(job["name"])
    binder = job["sequence"].strip().upper()
    # Must come from the job: the FASTA is not present in the container.
    target = job.get("target")
    if not target:
        return {"name": job["name"], "ok": False,
                "error": "job carried no target sequence (the container cannot read the repo FASTA)"}
    recycling = int(job.get("recycling", 3))
    samples = int(job.get("diffusion_samples", 1))

    d = pathlib.Path(WORKROOT) / name
    d.mkdir(parents=True, exist_ok=True)
    target_msa = _target_msa()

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
            best = None
            for line in summary.read_text().splitlines():
                f = line.split()
                if len(f) > 5 and f[4] == "max":
                    try:
                        v = float(f[5])
                    except ValueError:
                        continue
                    if best is None or v > best:
                        best = v
            out["ipsae"] = best
        else:
            out["ipsae"] = None
            out["error"] = f"ipsae produced no summary: {(ip.stderr or ip.stdout)[-300:]}"
    else:
        out["ipsae"] = None
        out["error"] = "missing pae npz or cif (did --write_full_pae take effect?)"

    work.commit()
    return out


@app.local_entrypoint()
def prepare_msa():
    """Read the target FASTA locally, then build its MSA on Modal.

        modal run modal_apps/boltz_score.py::prepare_msa
    """
    seq = _target_sequence()
    print(f"target is {len(seq)} aa; building MSA via the ColabFold server")
    ok = build_msa.remote(seq)
    print("MSA stored" if ok else "no MSA produced - scoring will fall back to msa: empty")


@app.local_entrypoint()
def main(
    csv: str = "designs/generated.csv",
    out_csv: str = "designs/ranked.csv",
    limit: int = 0,
    recycling: int = 3,
    diffusion_samples: int = 1,
    target_crop: str = "",
):
    import csv as csvmod

    rows = list(csvmod.DictReader(pathlib.Path(csv).open(newline="")))
    if limit:
        rows = rows[:limit]
    # Read the target once, locally, and ship it with every job.
    target = _target_sequence()
    if target_crop:
        # e.g. "15-311". Construct numbering == PDB numbering for this target
        # (verified), so residue n is simply the nth character, 1-based.
        #
        # This matters more than it looks. Scored against the FULL 457-residue
        # ectodomain, the real binder scFv A5 gets ipSAE 0.0 / i_pTM 0.13,
        # against 0.91 on the 15-311 crop - the positive control fails on the
        # full construct. Domain III (~320-414) swings 140 degrees between the
        # pre- and post-fusion conformations and can pack back over the
        # domain II epitope, so the full-length monomer can bury the very site
        # we are designing against.
        a, b = (int(x) for x in target_crop.split("-"))
        target = target[a - 1:b]
        print(f"target cropped to {target_crop}: {len(target)} aa")
    jobs = [
        {"name": r["name"], "sequence": r["sequence"], "target": target,
         "recycling": recycling, "diffusion_samples": diffusion_samples}
        for r in rows if r.get("sequence")
    ]
    print(f"scoring {len(jobs)} designs across Modal containers...")

    meta = {r["name"]: r for r in rows}
    results = []
    for res in score_one.map(jobs, order_outputs=False, return_exceptions=True):
        if isinstance(res, Exception):
            print("  container error:", res)
            continue
        src = meta.get(res["name"], {})
        res.setdefault("site", src.get("site", ""))
        res.setdefault("method", src.get("method", "boltzgen"))
        if not res.get("sequence"):
            res["sequence"] = src.get("sequence", "")
        results.append(res)
        flag = "ok " if res.get("ok") else "ERR"
        print(f"  [{flag}] {res['name']}  ipsae={res.get('ipsae')}  iptm={res.get('iptm')}"
              + (f"  {res['error'][:120]}" if res.get("error") else ""))

    good = [r for r in results if r.get("ok")]
    good.sort(key=lambda r: (r.get("ipsae") is None, -(r.get("ipsae") or 0)))
    dest = pathlib.Path(out_csv)
    dest.parent.mkdir(parents=True, exist_ok=True)
    cols = ["name", "sequence", "length", "site", "method", "ipsae", "iptm",
            "pair_iptm_AB", "ptm", "complex_plddt", "complex_iplddt",
            "confidence_score", "error"]
    with dest.open("w", newline="") as fh:
        w = csvmod.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in good:
            w.writerow(r)
    print(f"\n{len(good)}/{len(jobs)} scored -> {dest}")
    if good:
        print(f"best ipSAE: {good[0].get('ipsae')}  ({good[0]['name']})")
    print("\nNext:  python3 scripts/make_submission.py --score-column ipsae")
