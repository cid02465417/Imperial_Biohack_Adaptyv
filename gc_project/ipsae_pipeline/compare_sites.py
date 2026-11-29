"""(1) How many designs have a good Boltz-2 ipSAE; (2) do AlphaFold 3 and ColabFold put the binder where Boltz-2 / the intended epitope says?

    python -I gc_project/ipsae_pipeline/compare_sites.py --finalists gc_project/candidates/final/final_shortlist.csv --boltz2 <name>=<run dir with msa/<design>/model_i.cif+result.json> ... \
        --af3 <folder gcnag_<design>> --cf <folder <design>/extracted> --out site_comparison.csv

Interface residues = target residues (PDB numbering = index + 14) with a heavy atom within 4.5 A of the binder, in the best model of each predictor
(Boltz-2 / AF3: highest ipSAE / ranking_score; ColabFold: rank_001). overlap = Jaccard index of the interface residue sets between two predictors (1 = same place, 0 = disjoint).
epi1_frac / epi2_frac = fraction of the 24 / 17 crystal epitope residues touched.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser

ap = argparse.ArgumentParser()
ap.add_argument("--finalists", required=True)
ap.add_argument("--boltz2", nargs="+", required=True, help="dir with msa/<design>/..., several allowed")
ap.add_argument("--af3", required=True)
ap.add_argument("--cf", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
E1 = {78, 82, 83, 84, 85, 86, 93, 94, 95, 96, 97, 98, 100, 101, 102, 135, 136, 137, 138, 139, 141, 232, 234, 235}
E2 = {65, 67, 68, 69, 147, 148, 149, 150, 152, 173, 193, 194, 195, 217, 287, 288, 289}


def interface(path):
    p = PDBParser(QUIET=True) if str(path).endswith(".pdb") else MMCIFParser(QUIET=True)
    s = p.get_structure("m", str(path))[0]
    tgt, bnd = s["A"], s["B"]
    bx = np.array([x.coord for x in bnd.get_atoms() if x.element not in ("H", "D")])
    out = set()
    for r in tgt:
        if r.id[0] != " ":
            continue
        tx = np.array([x.coord for x in r if x.element not in ("H", "D")])
        if np.linalg.norm(tx[:, None] - bx[None], axis=2).min() <= 4.5:
            out.add(r.id[1] + 14)
    return out


def jac(x, y):
    return len(x & y) / len(x | y) if x | y else 0.0


rows = []
for c in csv.DictReader(open(a.finalists, newline="", encoding="utf-8")):
    n = c["name"]
    b2dir = next((Path(d) / "msa" / n for d in a.boltz2 if (Path(d) / "msa" / n / "result.json").exists()), None)
    res = json.loads((b2dir / "result.json").read_text())
    ips = {int(i): m["ipsae"]["max"]["ipSAE"] for i, m in res["models"].items() if "max" in m["ipsae"]}
    b2 = interface(b2dir / f"model_{max(ips, key=ips.get)}.cif")
    j = Path(a.af3) / f"gcnag_{n}"
    best = max(range(5), key=lambda i: json.loads(next(j.glob(f"*_summary_confidences_{i}.json")).read_text())["ranking_score"])
    af = interface(next(j.glob(f"*_model_{best}.cif")))
    cf = interface(next((Path(a.cf) / n / "extracted").glob("*_unrelaxed_rank_001_*.pdb")))
    aim = "E1" if ("ep1" in n or "epitope1" in n or "tam_epi1" in n) else "E2" if ("ep2" in n or "epitope2" in n or "tam_epi2" in n) else "?"
    row = {"name": n, "group": c["group"], "aimed": aim}
    for lab, s in (("boltz2", b2), ("af3", af), ("cf", cf)):
        row[f"{lab}_n_iface"] = len(s)
        row[f"{lab}_epi1_frac"] = round(len(s & E1) / len(E1), 2)
        row[f"{lab}_epi2_frac"] = round(len(s & E2) / len(E2), 2)
    row.update(overlap_b2_af3=round(jac(b2, af), 2), overlap_b2_cf=round(jac(b2, cf), 2), overlap_af3_cf=round(jac(af, cf), 2))
    rows.append(row)
with open(a.out, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"{'name':28} aim | epi1/epi2 fraction touched: Boltz2  AF3   CF   | interface overlap (Jaccard): B2-AF3 B2-CF AF3-CF")
for r in rows:
    print(f"{r['name']:28} {r['aimed']:>3} | {r['boltz2_epi1_frac']:.2f}/{r['boltz2_epi2_frac']:.2f}  {r['af3_epi1_frac']:.2f}/{r['af3_epi2_frac']:.2f}  {r['cf_epi1_frac']:.2f}/{r['cf_epi2_frac']:.2f} |   {r['overlap_b2_af3']:.2f}  {r['overlap_b2_cf']:.2f}  {r['overlap_af3_cf']:.2f}")
m = lambda k: float(np.mean([r[k] for r in rows]))
print(f"\nmean overlap: Boltz2-AF3 {m('overlap_b2_af3'):.2f} | Boltz2-CF {m('overlap_b2_cf'):.2f} | AF3-CF {m('overlap_af3_cf'):.2f}")
for lab in ("boltz2", "af3", "cf"):
    on = sum(max(r[f'{lab}_epi1_frac'], r[f'{lab}_epi2_frac']) >= 0.25 for r in rows)
    print(f"  {lab}: binder touches >= 25% of an epitope in {on}/{len(rows)} designs (best model); mean max epitope fraction {np.mean([max(r[f'{lab}_epi1_frac'], r[f'{lab}_epi2_frac']) for r in rows]):.2f}")
