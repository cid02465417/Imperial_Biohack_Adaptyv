"""Run BoltzGen on Modal to generate binder designs against Gc.

    modal run modal_apps/boltzgen_design.py::warm           # once: cache weights (~6 GB)
    modal run modal_apps/boltzgen_design.py::smoke          # once: check GPU + import
    modal run modal_apps/boltzgen_design.py --spec specs/5ljz_subpatch.yaml \
        --run-name a5_subpatch --num-designs 200 --budget 100

Design decisions worth knowing:

* **We skip BoltzGen's own ESMFold2 scoring** (`--steps design inverse_folding`).
  Three reasons: ESMFold2 weights are ~33 GB on top of BoltzGen's 6 GB; its
  runtime needs a CUDA 13-compatible driver, which we cannot guarantee on a
  Modal host; and scoring with a model related to the generator gives
  correlated errors. We score separately with Boltz-2 + ipSAE in
  `boltz_score.py`, which is architecturally independent. See docs/physics.md.
  Pass --full-pipeline if you want BoltzGen's built-in ranking anyway.

* **Weights live on a Volume.** Without it every cold start re-downloads
  gigabytes and you pay GPU rates for network transfer.

* The target .cif is uploaded with the spec, because BoltzGen resolves paths
  in the YAML relative to the YAML's own directory.
"""
from __future__ import annotations

import pathlib

import modal

app = modal.App("gc-boltzgen")

cache = modal.Volume.from_name("gc-model-cache", create_if_missing=True)
work = modal.Volume.from_name("gc-work", create_if_missing=True)
VOLUMES = {"/cache": cache, "/work": work}

# CUDA 12 base. If BoltzGen's ESMFold2 path is ever needed, this must move to a
# CUDA 13 image and a host driver that supports it.
image = (
    modal.Image.from_registry(
        "nvidia/cuda:12.8.1-cudnn-devel-ubuntu22.04", add_python="3.12"
    )
    .apt_install("git", "wget", "curl", "libgomp1")
    .pip_install("boltzgen", "numpy<2", "pandas")
    .env(
        {
            "HF_HOME": "/cache/hf",
            "HF_HUB_CACHE": "/cache/hf/hub",
            "UV_CACHE_DIR": "/cache/uv",
            "BOLTZGEN_CACHE": "/cache/boltzgen",
        }
    )
)

GPU = "A100-40GB"
AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}


def _seq_from_cif(text: str, chain: str | None = None) -> tuple[str, str]:
    """One-letter sequence of a chain in a CIF, read from ATOM records.

    BoltzGen's docs do not name a file that lists designed sequences in tabular
    form, so we read them out of the structures it writes. Returns (chain, seq).
    """
    lines = text.splitlines()
    cols: list[str] = []
    rows = []
    inloop = False
    for line in lines:
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".", 1)[1])
            inloop = True
            continue
        if inloop:
            if line.startswith("#"):
                break
            if line.startswith("_"):
                continue
            f = line.split()
            if len(f) >= len(cols):
                rows.append(dict(zip(cols, f)))
    if not rows:
        return "", ""

    def cid(r):
        return r.get("auth_asym_id") or r.get("label_asym_id")

    chains: dict[str, dict[str, str]] = {}
    for r in rows:
        if r.get("group_PDB") not in (None, "ATOM"):
            continue
        comp = r.get("label_comp_id", "")
        if comp not in AA3TO1:
            continue
        key = r.get("auth_seq_id") or r.get("label_seq_id")
        chains.setdefault(cid(r), {}).setdefault(key, comp)

    if not chains:
        return "", ""
    pick = chain if chain in chains else min(chains, key=lambda c: len(chains[c]))

    def order(k):
        try:
            return int(k)
        except (TypeError, ValueError):
            return 0

    return pick, "".join(AA3TO1[chains[pick][k]] for k in sorted(chains[pick], key=order))


@app.function(image=image, volumes=VOLUMES, timeout=3600)
def warm():
    """Download BoltzGen weights into the Volume once, on CPU, so GPU runs are fast."""
    import subprocess

    pathlib.Path("/cache/hf").mkdir(parents=True, exist_ok=True)
    pathlib.Path("/cache/boltzgen").mkdir(parents=True, exist_ok=True)
    for repo, fn in [
        ("boltzgen/boltzgen1_diverse", "boltzgen1_diverse.ckpt"),
        ("boltzgen/boltzgen1_adherence", "boltzgen1_adherence.ckpt"),
        ("boltzgen/boltz2_conf_final", "boltz2_conf_final.ckpt"),
        ("boltzgen/inference-data", "mols.zip"),
    ]:
        print(f"[warm] {repo}/{fn}")
        subprocess.run(
            ["python", "-c",
             f"from huggingface_hub import hf_hub_download as d;"
             f"print(d('{repo}', '{fn}'))"],
            check=False,
        )
    cache.commit()
    print("[warm] done; weights cached on the gc-model-cache Volume")


@app.function(image=image, gpu=GPU, volumes=VOLUMES, timeout=900)
def smoke():
    """Cheap check that the image works before you queue a long run."""
    import subprocess
    import torch

    print("torch", torch.__version__, "cuda", torch.cuda.is_available())
    print(torch.cuda.get_device_name(0) if torch.cuda.is_available() else "NO GPU")
    subprocess.run(["boltzgen", "--help"], check=False)
    subprocess.run(["nvidia-smi"], check=False)


@app.function(image=image, gpu=GPU, volumes=VOLUMES, timeout=24 * 3600)
def design(
    run_name: str,
    spec_yaml: str,
    target_cif: bytes,
    target_filename: str,
    num_designs: int = 200,
    budget: int = 100,
    protocol: str = "protein-anything",
    full_pipeline: bool = False,
) -> list[dict]:
    """Run BoltzGen for one design spec. Returns [{name, sequence, ...}]."""
    import subprocess

    run = pathlib.Path("/work") / run_name
    specdir = run / "spec"
    specdir.mkdir(parents=True, exist_ok=True)
    # The YAML references the target relatively; put both in one directory and
    # rewrite the path to a bare filename so it resolves.
    (specdir / target_filename).write_bytes(target_cif)
    fixed = []
    for line in spec_yaml.splitlines():
        if line.strip().startswith("path:"):
            indent = line[: len(line) - len(line.lstrip())]
            line = f"{indent}path: {target_filename}"
        fixed.append(line)
    spec_path = specdir / "design.yaml"
    spec_path.write_text("\n".join(fixed) + "\n")
    print(spec_path.read_text())

    subprocess.run(["boltzgen", "check", str(spec_path)], check=False)

    out = run / "out"
    cmd = [
        "boltzgen", "run", str(spec_path),
        "--output", str(out),
        "--protocol", protocol,
        "--num_designs", str(num_designs),
        "--budget", str(budget),
        "--cache", "/cache/boltzgen",
    ]
    if not full_pipeline:
        # Generate only; we score with Boltz-2 + ipSAE separately.
        cmd += ["--steps", "design", "inverse_folding"]
    print("[run]", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, check=False)
    work.commit()
    if r.returncode != 0:
        print(f"[run] boltzgen exited {r.returncode} - inspecting any partial output")

    designs: list[dict] = []
    seen: set[str] = set()
    # Prefer the final diversity-optimised set, then the ranked set, then raw.
    for sub in ("final_ranked_designs", "intermediate_designs_inverse_folded",
                "intermediate_designs"):
        for cif in sorted((out / sub).rglob("*.cif")) if (out / sub).exists() else []:
            chain, seq = _seq_from_cif(cif.read_text())
            if not seq or seq in seen:
                continue
            seen.add(seq)
            designs.append({
                "name": f"{run_name}_{len(designs):04d}",
                "sequence": seq,
                "length": len(seq),
                "source": f"{sub}/{cif.name}",
                "chain": chain,
            })
        if designs:
            print(f"[run] took sequences from {sub}")
            break

    print(f"[run] {len(designs)} unique designs")
    for d in designs[:5]:
        print(f"  {d['name']}  {d['length']:3d} aa  {d['sequence'][:50]}...")
    if not designs:
        print("[run] NOTHING EXTRACTED. Listing the output tree so you can see why:")
        for p in sorted(out.rglob("*"))[:200]:
            print("   ", p.relative_to(out))
    return designs


@app.local_entrypoint()
def main(
    spec: str = "specs/5ljz_subpatch.yaml",
    run_name: str = "a5_subpatch",
    num_designs: int = 200,
    budget: int = 100,
    protocol: str = "protein-anything",
    target: str = "data/target/5LJZ.cif",
    full_pipeline: bool = False,
    out_csv: str = "designs/generated.csv",
):
    import csv

    spec_text = pathlib.Path(spec).read_text()
    cif = pathlib.Path(target)
    rows = design.remote(
        run_name=run_name,
        spec_yaml=spec_text,
        target_cif=cif.read_bytes(),
        target_filename=cif.name,
        num_designs=num_designs,
        budget=budget,
        protocol=protocol,
        full_pipeline=full_pipeline,
    )
    if not rows:
        print("no designs returned - check the Modal logs")
        return
    dest = pathlib.Path(out_csv)
    dest.parent.mkdir(parents=True, exist_ok=True)
    new = not dest.exists()
    with dest.open("a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "sequence", "length", "source",
                                           "chain", "site", "method", "n_cys"])
        if new:
            w.writeheader()
        for r in rows:
            r.setdefault("site", run_name)
            r.setdefault("method", "boltzgen")
            r["n_cys"] = r["sequence"].count("C")  # downstream keeps n_cys == 0
            w.writerow(r)
    print(f"wrote {len(rows)} designs to {dest}")
