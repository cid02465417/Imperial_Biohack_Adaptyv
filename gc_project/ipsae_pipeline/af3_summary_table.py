"""One-row-per-job recap of AlphaFold Server results: ranking score, ipTM, pTM, interface PAE (ipAE), pLDDT, clash.

    python -I gc_project/ipsae_pipeline/af3_summary_table.py --jobs <folder(s) with gcnag_<design>/ extracted zips> --out af3_recap.csv

Per job (5 models): values of the BEST model (highest ranking_score) and the mean over the 5 models.
  ranking_score   AlphaFold 3 ranking score (0.8*ipTM + 0.2*pTM + 0.5*disorder - 100*clash)
  ipAE            mean PAE between the binder and the target tokens (both directions, Angstrom, lower = better); ipAE_min = smallest inter-chain PAE
  pLDDT           mean atom pLDDT over all chains, and over the binder chain only (0-100)
  has_clash       number of models (of 5) flagged with a steric clash by AlphaFold (has_clash == 1)
"""
import argparse
import csv
import json
import statistics as st
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--jobs", nargs="+", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
rows = []
for root in a.jobs:
    for job in sorted(Path(root).glob("gcnag_*")):
        per = []
        for i in range(5):
            s = json.loads(next(job.glob(f"*_summary_confidences_{i}.json")).read_text())
            f = json.loads(next(job.glob(f"*_full_data_{i}.json")).read_text())
            pae = np.array(f["pae"])
            ch = np.array(f["token_chain_ids"])
            A_, B_ = ch == "A", ch == "B"
            ab, ba = pae[np.ix_(A_, B_)], pae[np.ix_(B_, A_)]
            at_ch = np.array(f["atom_chain_ids"])
            pl = np.array(f["atom_plddts"])
            per.append({"model": i, "ranking_score": s["ranking_score"], "iptm": s["iptm"], "ptm": s["ptm"], "ipae": float((ab.mean() + ba.mean()) / 2),
                        "ipae_min": float(min(ab.min(), ba.min())), "plddt": float(pl.mean()), "plddt_binder": float(pl[at_ch == "B"].mean()), "has_clash": int(s["has_clash"])})
        b = max(per, key=lambda r: r["ranking_score"])
        m = lambda k: st.mean(r[k] for r in per)
        rows.append({"run": job.name[len("gcnag_"):], "best_model": b["model"], "ranking_score": round(b["ranking_score"], 2), "ipTM": round(b["iptm"], 2), "pTM": round(b["ptm"], 2),
                     "ipAE_A": round(b["ipae"], 1), "ipAE_min_A": round(b["ipae_min"], 1), "pLDDT": round(b["plddt"], 1), "pLDDT_binder": round(b["plddt_binder"], 1),
                     "has_clash_best": b["has_clash"], "clash_models_of_5": sum(r["has_clash"] for r in per),
                     "mean5_ranking": round(m("ranking_score"), 2), "mean5_ipTM": round(m("iptm"), 2), "mean5_ipAE_A": round(m("ipae"), 1), "mean5_pLDDT": round(m("plddt"), 1)})
rows.sort(key=lambda r: -r["ranking_score"])
with open(a.out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
print(f"| run | ranking | ipTM | pTM | ipAE (A) | ipAE min | pLDDT | pLDDT binder | clash (best / n of 5) | mean5 ipTM | mean5 ipAE |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['run']} | {r['ranking_score']} | {r['ipTM']} | {r['pTM']} | {r['ipAE_A']} | {r['ipAE_min_A']} | {r['pLDDT']} | {r['pLDDT_binder']} | {r['has_clash_best']} / {r['clash_models_of_5']} | {r['mean5_ipTM']} | {r['mean5_ipAE_A']} |")
