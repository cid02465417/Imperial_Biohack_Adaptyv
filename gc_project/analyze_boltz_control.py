"""Summarise the Boltz-2 calibration runs (see run_boltz_control_modal.py).

    python -I gc_project/analyze_boltz_control.py <dir from `modal volume get gc-boltz-control <run-id> <dir>`>

Per run and per diffusion sample: i_pTM, ipTM-like chain-pair values, minimum inter-chain PAE (A, both directions; same quantity as
BoltzGen's min_design_to_target_pae), target pLDDT (mean over chain-A CA, B-factor column), and where the binder sits: how many of the
8 hotspots / 24 Epitope-1 residues have a heavy atom within 4.5 A of the binder, and what fraction of all binder-target contacts fall on
Epitope 1. Chain A = Gc residues 15-311 (position + 14 = PDB number), chain B = binder.
"""
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE / "target_config.json").read_text())
EPI1 = set(CFG["epitope1"]["pdb"])
HOT1 = {85, 94, 95, 97, 100, 102, 137, 139}
CUT = 4.5


def sample_files(run_dir: Path):
    for conf in sorted(run_dir.rglob("confidence_*_model_*.json")):
        tag = conf.name.replace("confidence_", "").replace(".json", "")
        cif = next(iter(conf.parent.glob(f"{tag}.cif")), None)
        pae = next(iter(conf.parent.glob(f"pae_{tag}.npz")), None)
        yield tag, conf, cif, pae


def analyse(conf, cif, pae):
    c = json.loads(conf.read_text())
    out = {"iptm": c.get("iptm"), "ptm": c.get("ptm"), "complex_plddt": c.get("complex_plddt")}
    if pae is not None:
        m = np.load(pae)["pae"]
        out["pae_min"] = float(min(m[:297, 297:].min(), m[297:, :297].min()))
        out["pae_mean_inter"] = float((m[:297, 297:].mean() + m[297:, :297].mean()) / 2)
    if cif is not None:
        model = MMCIFParser(QUIET=True).get_structure("m", str(cif))[0]
        chains = {ch.id: ch for ch in model}
        a, b = chains["A"], chains["B"]
        bf = np.array([r["CA"].bfactor for r in a if "CA" in r])
        out["target_plddt"] = float(bf.mean() * (100 if bf.max() <= 1.0 else 1))
        bxyz = np.array([x.coord for x in b.get_atoms() if x.element not in ("H", "D")])
        contacted = {}
        for i, r in enumerate([r for r in a if r.id[0] == " "]):
            pdb = r.id[1] + 14 if r.id[1] <= 297 else r.id[1]   # chain A is numbered 1..297 in the prediction
            axyz = np.array([x.coord for x in r if x.element not in ("H", "D")])
            if len(axyz) and np.linalg.norm(axyz[:, None] - bxyz[None], axis=2).min() < CUT:
                contacted[pdb] = True
        out["n_contact_res"] = len(contacted)
        out["epi1_touched"] = f"{len(EPI1 & set(contacted))}/{len(EPI1)}"
        out["hotspots_touched"] = f"{len(HOT1 & set(contacted))}/{len(HOT1)}"
        out["on_epitope_fraction"] = round(len(EPI1 & set(contacted)) / max(1, len(contacted)), 2)
    return out


def main():
    root = Path(sys.argv[1])
    for run in sorted({p.parent.parent for p in root.rglob("input.yaml")} | {p.parent for p in root.rglob("input.yaml")}):
        if not (run / "input.yaml").exists():
            continue
        print(f"\n=== {run.name}")
        rows = []
        for tag, conf, cif, pae in sample_files(run):
            r = analyse(conf, cif, pae)
            rows.append(r)
            print("  ", tag.split("_model_")[-1], {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
        if rows:
            best = max(rows, key=lambda r: r["iptm"] or -1)
            mean = {k: round(float(np.mean([r[k] for r in rows if isinstance(r.get(k), float)])), 3) for k in ("iptm", "pae_min", "target_plddt") if any(isinstance(r.get(k), float) for r in rows)}
            print("   BEST iptm:", round(best["iptm"], 3), "| pae_min", round(best.get("pae_min", float("nan")), 1), "| target pLDDT", round(best.get("target_plddt", float("nan")), 1),
                  "| epitope-1 touched", best.get("epi1_touched"), "| hotspots", best.get("hotspots_touched"), "| mean over samples:", mean)


if __name__ == "__main__":
    main()
