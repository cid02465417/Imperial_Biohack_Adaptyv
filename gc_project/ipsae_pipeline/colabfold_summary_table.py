"""ColabFold (AF2-multimer) recap per run, same columns as af3_summary_table.py, and a side-by-side comparison with AlphaFold 3.

    python -I gc_project/ipsae_pipeline/colabfold_summary_table.py --runs <folder with <run>/extracted> --af3 af3_server_recap.csv --out-recap colabfold_recap.csv --out-compare compare_af3_colabfold.csv

ColabFold scores json: plddt (per residue), pae (matrix), ptm, iptm, max_pae. Ranking confidence (rank_by multimer) = 0.8*ipTM + 0.2*pTM. Target = the first 297 residues (chain A), binder = the rest.
ipAE = mean PAE between the binder and the target residues (both directions); ipAE_min = smallest inter-chain PAE. Best model = rank_001. No clash flag exists in ColabFold.
"""
import argparse
import csv
import json
import statistics as st
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--runs", required=True)
ap.add_argument("--af3", required=True)
ap.add_argument("--out-recap", required=True)
ap.add_argument("--out-compare", required=True)
ap.add_argument("--target-len", type=int, default=297)
a = ap.parse_args()
T = a.target_len
rows = []
for d in sorted(p for p in Path(a.runs).iterdir() if (p / "extracted").exists()):
    per = []
    for js in sorted(p for p in (d / "extracted").glob("*_scores_rank_*_model_*_seed_*.json") if "af2m" not in p.name):
        s = json.loads(js.read_text())
        pae, pl = np.array(s["pae"]), np.array(s["plddt"])
        ab, ba = pae[:T, T:], pae[T:, :T]
        per.append({"rank": int(js.name.split("_scores_rank_")[1][:3]), "iptm": s["iptm"], "ptm": s["ptm"], "rk": 0.8 * s["iptm"] + 0.2 * s["ptm"], "ipae": float((ab.mean() + ba.mean()) / 2),
                    "ipae_min": float(min(ab.min(), ba.min())), "plddt": float(pl.mean()), "plddt_binder": float(pl[T:].mean()), "max_pae": s["max_pae"]})
    b = min(per, key=lambda r: r["rank"])
    m = lambda k: st.mean(r[k] for r in per)
    rows.append({"run": d.name, "ranking_confidence": round(b["rk"], 2), "ipTM": round(b["iptm"], 2), "pTM": round(b["ptm"], 2), "ipAE_A": round(b["ipae"], 1), "ipAE_min_A": round(b["ipae_min"], 1),
                 "pLDDT": round(b["plddt"], 1), "pLDDT_binder": round(b["plddt_binder"], 1), "max_pae": round(b["max_pae"], 1), "mean5_ipTM": round(m("iptm"), 2), "mean5_ipAE_A": round(m("ipae"), 1), "mean5_pLDDT": round(m("plddt"), 1)})
rows.sort(key=lambda r: -r["ranking_confidence"])
with open(a.out_recap, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print("| run | ranking | ipTM | pTM | ipAE (A) | ipAE min | pLDDT | pLDDT binder | max PAE | ipTM moy. | ipAE moy. |\n|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['run']} | {r['ranking_confidence']} | {r['ipTM']} | {r['pTM']} | {r['ipAE_A']} | {r['ipAE_min_A']} | {r['pLDDT']} | {r['pLDDT_binder']} | {r['max_pae']} | {r['mean5_ipTM']} | {r['mean5_ipAE_A']} |")

af = {r["run"].lower(): r for r in csv.DictReader(open(a.af3, newline="", encoding="utf-8"))}
cmp = []
for r in rows:
    x = af.get(r["run"].lower())
    if not x:
        continue
    cmp.append({"run": r["run"], "AF3_ipTM": x["ipTM"], "CF_ipTM": r["ipTM"], "AF3_ipAE": x["ipAE_A"], "CF_ipAE": r["ipAE_A"], "AF3_ipAE_min": x["ipAE_min_A"], "CF_ipAE_min": r["ipAE_min_A"],
                "AF3_pLDDT": x["pLDDT"], "CF_pLDDT": r["pLDDT"], "AF3_pLDDT_binder": x["pLDDT_binder"], "CF_pLDDT_binder": r["pLDDT_binder"], "AF3_ranking": x["ranking_score"], "CF_ranking": r["ranking_confidence"]})
with open(a.out_compare, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(cmp[0].keys()))
    w.writeheader()
    w.writerows(cmp)
f_ = lambda k: np.array([float(c[k]) for c in cmp])


def rho(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


print(f"\nComparison on {len(cmp)} runs (Spearman rank correlation AF3 vs ColabFold, 18 runs incl. control):")
for lab, k1, k2 in (("ipTM", "AF3_ipTM", "CF_ipTM"), ("ipAE", "AF3_ipAE", "CF_ipAE"), ("pLDDT", "AF3_pLDDT", "CF_pLDDT"), ("pLDDT binder", "AF3_pLDDT_binder", "CF_pLDDT_binder"), ("ranking", "AF3_ranking", "CF_ranking")):
    print(f"  {lab:13} rho = {rho(f_(k1), f_(k2)):+.2f} | mean AF3 {f_(k1).mean():.2f} vs CF {f_(k2).mean():.2f}")
