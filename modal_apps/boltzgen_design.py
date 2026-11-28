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
    # setuptools/wheel must exist BEFORE boltzgen: some of its dependencies
    # (pdbeccdutils, hydride) are sdists whose PEP 517 backend is
    # setuptools.build_meta, and this base image ships pip without setuptools.
    # Without this the build dies with "Cannot import 'setuptools.build_meta'".
    .pip_install("setuptools", "wheel", "packaging")
    # Do NOT pin numpy here. boltzgen 0.3.2 requires numpy==2.0.2 exactly, so
    # the old `numpy<2` pin was an unsatisfiable conflict. Let the resolver
    # take numpy from boltzgen's own metadata.
    .pip_install("boltzgen==0.3.2", "pandas")
    .env(
        {
            "HF_HOME": "/cache/hf",
            "HF_HUB_CACHE": "/cache/hf/hub",
            "UV_CACHE_DIR": "/cache/uv",
            "BOLTZGEN_CACHE": "/cache/boltzgen",
        }
    )
)

# Modal validates the GPU request for every function in the app, even when you
# only invoke the CPU-only `warm`. An account without a payment method is
# refused A100s outright, so keep this overridable:
#     GC_GPU=L4 modal run modal_apps/boltzgen_design.py::warm
# A100-40GB is the right choice once billing is set up; L4/A10G (24 GB) are the
# fallbacks and are tight but usable for a ~410-residue target plus binder.
# GC_GPU=none drops the GPU request entirely, which is what lets the CPU-only
# `warm` and `check_spec` run on an account that has no payment method yet.
import os as _os

_gpu_env = _os.environ.get("GC_GPU", "A100-40GB")
GPU = None if _gpu_env.lower() in ("none", "", "cpu") else _gpu_env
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


# BoltzGen resolves every checkpoint through `hf_hub_download(..., cache_dir=args.cache)`,
# so the ONLY directory that matters is whatever we pass to `--cache`. HF_HOME is
# irrelevant to it. warm() and design() must therefore pass the same path, or the
# GPU run silently re-downloads ~6 GB at GPU rates.
BG_CACHE = "/cache/boltzgen"


@app.function(image=image, volumes=VOLUMES, timeout=3600)
def warm():
    """Download BoltzGen weights into the Volume once, on CPU, so GPU runs are fast.

    Uses BoltzGen's own `download` subcommand rather than hand-rolled
    hf_hub_download calls: the artifacts all live in the single repo
    `boltzgen/boltzgen-1` as *filenames* (boltzgen1_diverse.ckpt,
    boltzgen1_adherence.ckpt, boltzgen1_ifold.ckpt, boltz2_conf_final.ckpt,
    boltz2_aff.ckpt) plus `boltzgen/inference-data:mols.zip`. Treating each
    filename as its own repo id - as an earlier version of this file did -
    downloads nothing at all.
    """
    import subprocess

    pathlib.Path(BG_CACHE).mkdir(parents=True, exist_ok=True)
    cmd = ["boltzgen", "download", "all", "--cache", BG_CACHE]
    print("[warm]", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, check=False)
    if r.returncode != 0:
        raise RuntimeError(
            f"boltzgen download failed with exit code {r.returncode}; "
            "nothing was cached, so do not start a GPU run yet"
        )

    total = sum(f.stat().st_size for f in pathlib.Path(BG_CACHE).rglob("*") if f.is_file())
    print(f"[warm] cache now holds {total / 1e9:.1f} GB")
    if total < 1e9:
        raise RuntimeError(f"cache suspiciously small ({total} bytes) - check the log above")
    cache.commit()
    print("[warm] done; weights cached on the gc-model-cache Volume")


@app.function(image=image, volumes=VOLUMES, timeout=1800)
def check_spec(
    spec_yaml: str,
    target_cif: bytes,
    target_filename: str,
    extra_files: dict | None = None,
) -> bool:
    """CPU-only `boltzgen check` on a spec. Catches schema and numbering errors
    before any GPU time, and runs on an account with no GPU access at all."""
    import os
    import subprocess
    import tempfile

    tmp = pathlib.Path(tempfile.mkdtemp())
    (tmp / target_filename).write_bytes(target_cif)
    for name, blob in (extra_files or {}).items():
        (tmp / os.path.basename(name)).write_bytes(blob)

    fixed = []
    for line in spec_yaml.splitlines():
        stripped = line.strip()
        if stripped.startswith("path:"):
            value = stripped[len("path:"):].strip()
            if value:
                indent = line[: len(line) - len(line.lstrip())]
                line = f"{indent}path: {os.path.basename(value)}"
        elif stripped.startswith("- ") and stripped.endswith((".yaml", ".yml", ".cif")):
            indent = line[: len(line) - len(line.lstrip())]
            line = f"{indent}- {os.path.basename(stripped[2:].strip())}"
        fixed.append(line)
    spec_path = tmp / "design.yaml"
    spec_path.write_text("\n".join(fixed) + "\n")
    print(spec_path.read_text(), flush=True)

    r = subprocess.run(
        ["boltzgen", "check", str(spec_path), "--cache", BG_CACHE,
         "--output", str(tmp / "viz")],
        check=False,
    )
    print(f"[check] boltzgen check exit code {r.returncode}")
    viz = ""
    if r.returncode == 0:
        for p in sorted((tmp / "viz").rglob("*.cif")):
            print("   wrote", p.name)
            viz = p.read_text()
    # Return the annotated structure so the caller can confirm GEOMETRICALLY
    # that the binding site BoltzGen resolved is the epitope we meant - the
    # one check that survives any renumbering surprise.
    return {"ok": r.returncode == 0, "viz_cif": viz}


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
    extra_files: dict | None = None,
    inverse_fold_avoid: str = "",
) -> list[dict]:
    """Run BoltzGen for one design spec. Returns [{name, sequence, ...}].

    `extra_files` maps filename -> bytes for anything else the spec references
    (nanobody scaffold .yaml/.cif pairs). Everything is written FLAT into one
    directory, because BoltzGen resolves every path in a spec relative to that
    spec's own directory - including the `path:` inside each scaffold YAML.
    """
    import os
    import subprocess

    run = pathlib.Path("/work") / run_name
    specdir = run / "spec"
    specdir.mkdir(parents=True, exist_ok=True)
    (specdir / target_filename).write_bytes(target_cif)
    for name, blob in (extra_files or {}).items():
        # Guard against a spec trying to escape the directory.
        safe = os.path.basename(name)
        (specdir / safe).write_bytes(blob)
        print(f"[run] staged {safe} ({len(blob)} bytes)")

    # Flatten any `path: some/dir/file.cif` to a bare filename, since every
    # referenced file now sits beside the spec. Two things this must NOT do:
    # clobber a bare `path:` that introduces a YAML *list* of scaffold files
    # (value is empty), and touch the list items themselves.
    fixed = []
    for line in spec_yaml.splitlines():
        stripped = line.strip()
        if stripped.startswith("path:"):
            value = stripped[len("path:"):].strip()
            if value:  # a single inline path; a list header has no value
                indent = line[: len(line) - len(line.lstrip())]
                line = f"{indent}path: {os.path.basename(value)}"
        elif stripped.startswith("- ") and stripped.endswith((".yaml", ".yml", ".cif")):
            indent = line[: len(line) - len(line.lstrip())]
            line = f"{indent}- {os.path.basename(stripped[2:].strip())}"
        fixed.append(line)
    spec_path = specdir / "design.yaml"
    spec_path.write_text("\n".join(fixed) + "\n")
    print(spec_path.read_text())

    # `check` also resolves the moldir through HF, so it needs the same cache.
    chk = subprocess.run(
        ["boltzgen", "check", str(spec_path), "--cache", BG_CACHE], check=False
    )
    if chk.returncode != 0:
        raise RuntimeError(
            f"`boltzgen check` rejected the spec (exit {chk.returncode}). "
            "Fix the YAML before spending GPU time."
        )

    out = run / "out"
    cmd = [
        "boltzgen", "run", str(spec_path),
        "--output", str(out),
        "--protocol", protocol,
        "--num_designs", str(num_designs),
        "--budget", str(budget),
        "--cache", BG_CACHE,
    ]
    if inverse_fold_avoid:
        # Free cysteines are an expression liability in a cell-free system,
        # which is the FIRST gate in Adaptyv's assay - a design that does not
        # express never gets a binding measurement. The 20-design probe put a
        # cysteine in 9 of 20 protein-anything designs, so we disallow them.
        # `nanobody-anything` already defaults to avoiding C, and the scaffold
        # framework cysteines survive regardless because they are fixed
        # residues, not designed ones.
        cmd += ["--inverse_fold_avoid", inverse_fold_avoid]
    if not full_pipeline:
        # Generate only; we score with Boltz-2 + ipSAE separately.
        # NOTE: this drops the `filtering` step, so `final_ranked_designs/` is
        # never written and --budget has no effect - we come back with all
        # `num_designs` sequences from intermediate_designs_inverse_folded and
        # rank them ourselves. Budget only bites under --full-pipeline.
        cmd += ["--steps", "design", "inverse_folding"]
        print(f"[run] generate-only: --budget {budget} is inert, expect ~{num_designs} "
              "sequences back for external scoring")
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
def check_all():
    """CPU-only validation of all four design specs. Run this before any GPU time.

        GC_GPU=none modal run modal_apps/boltzgen_design.py::check_all
    """
    jobs = [
        ("ep1_mini", "specs/5ljz_subpatch.yaml", ""),
        ("ep2_mini", "specs/5ljz_ep2_subpatch.yaml", ""),
        ("ep1_nb", "specs/5ljz_full_nb.yaml", "data/scaffolds/nanobody"),
        ("ep2_nb", "specs/5ljz_ep2_full_nb.yaml", "data/scaffolds/nanobody"),
    ]
    cif = pathlib.Path("data/target/5LJZ.cif")
    results = {}
    for name, spec, scaf in jobs:
        extra = {}
        if scaf:
            for p in sorted(pathlib.Path(scaf).iterdir()):
                if p.is_file() and p.suffix in (".yaml", ".yml", ".cif"):
                    extra[p.name] = p.read_bytes()
        print(f"\n{'=' * 60}\n=== checking {name}: {spec}\n{'=' * 60}", flush=True)
        res = check_spec.remote(
            spec_yaml=pathlib.Path(spec).read_text(),
            target_cif=cif.read_bytes(),
            target_filename=cif.name,
            extra_files=extra,
        )
        results[name] = res["ok"]
        if res.get("viz_cif"):
            dest = pathlib.Path("designs/spec_viz") / f"{name}.cif"
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(res["viz_cif"])
            print(f"  saved annotated structure to {dest}")

    print("\n===== spec check summary =====")
    for name, ok in results.items():
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
    if not all(results.values()):
        raise SystemExit("at least one spec failed `boltzgen check` - do not start a GPU run")
    print("\nNow verify the site GEOMETRICALLY before any GPU time:")
    print("  python3 -I scripts/verify_binding_site.py")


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
    scaffold_dir: str = "",
    inverse_fold_avoid: str = "",
):
    import csv

    spec_text = pathlib.Path(spec).read_text()
    cif = pathlib.Path(target)

    # Nanobody specs reference scaffold .yaml/.cif pairs; ship the whole
    # directory so BoltzGen can resolve them next to the spec.
    extra: dict = {}
    if scaffold_dir:
        sd = pathlib.Path(scaffold_dir)
        for p in sorted(sd.iterdir()):
            if p.is_file() and p.suffix in (".yaml", ".yml", ".cif"):
                extra[p.name] = p.read_bytes()
        if not extra:
            raise SystemExit(f"--scaffold-dir {sd} contained no .yaml/.cif files")
        print(f"shipping {len(extra)} scaffold files from {sd}")

    rows = design.remote(
        run_name=run_name,
        spec_yaml=spec_text,
        target_cif=cif.read_bytes(),
        target_filename=cif.name,
        num_designs=num_designs,
        budget=budget,
        protocol=protocol,
        full_pipeline=full_pipeline,
        extra_files=extra,
        inverse_fold_avoid=inverse_fold_avoid,
    )
    if not rows:
        print("no designs returned - check the Modal logs")
        return
    dest = pathlib.Path(out_csv)
    dest.parent.mkdir(parents=True, exist_ok=True)
    new = not dest.exists()
    with dest.open("a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "sequence", "length", "source",
                                           "chain", "site", "method"])
        if new:
            w.writeheader()
        for r in rows:
            r.setdefault("site", run_name)
            r.setdefault("method", "boltzgen")
            w.writerow(r)
    print(f"wrote {len(rows)} designs to {dest}")
