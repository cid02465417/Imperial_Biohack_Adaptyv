"""Build the submission files: designs_submission.csv (name,sequence ranked best first), submission_table.csv (all measures) and checks.

    python -I gc_project/submission/build_submission.py [--teammate-complex <dir with msa/<name>/result.json> --teammate-mono <dir with <name>/model_i.cif>]

Ranking: teammate winner first (highest Boltz-2 ipSAE of the whole project, independently confirmed by Chai-1), then our 17 AlphaFold-submitted designs by Boltz-2 ipSAE (mean of 5 samples,
MSA mode: the metric Adaptyv's own pipeline uses). AlphaFold 3 appears only as its ranking score. Format checks: one chain, <= 250 aa, 20 standard residues, unique names/sequences.
"""
import argparse
import csv
import json
import statistics as st
import sys
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "ipsae_pipeline"))

ap = argparse.ArgumentParser()
ap.add_argument("--teammate-complex", default="")
ap.add_argument("--teammate-mono", default="")
a = ap.parse_args()

TM_NAME = "e1b_epitope1b_w1_spec_23"
TM_SEQ = "SVEEALRYVRETLAELRAEGADETAISLLESAARLLEGYLDGGLSKEEALKGLRNLLEQAENLLKIKGGESAEKAVEAIKRALDALEA"
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))
ours = rd(ROOT / "candidates" / "final" / "final17_full_table.csv")
ours.sort(key=lambda r: -float(r["B2_ipSAE_mean"]))

rows = []
tm = {"name": TM_NAME, "source": "teammate", "length": len(TM_SEQ), "Cys": TM_SEQ.count("C"), "Ig_like": "non", "aimed_epitope": "E1 (sub-patch B)", "sequence": TM_SEQ,
      "AF3_ranking": "non soumis", "note": "teammate pipeline: Boltz-2 ipSAE 0.683, ipTM 0.90, 5/5 models on site, monomer pLDDT 0.971 / RMSD 0.44 A, Chai-1 (5 models) 0 coldspot; binds epitope 2"}
if a.teammate_complex and (Path(a.teammate_complex) / "msa" / TM_NAME / "result.json").exists():
    import analyze_ipsae as A
    import analyze_monomer as M
    d = Path(a.teammate_complex) / "msa" / TM_NAME
    res = json.loads((d / "result.json").read_text())
    ips = {int(i): m["ipsae"]["max"]["ipSAE"] for i, m in res["models"].items() if "max" in m["ipsae"]}
    sites, cold = [], {}
    for i in ips:
        t = A.touched(d / f"model_{i}.cif")
        e1, e2 = A.binds(t, 1), A.binds(t, 2)
        sites.append("E1+E2" if e1 and e2 else "E1" if e1 else "E2" if e2 else "none")
        cold[i] = len(t & set(A.COLD))
    best = max(ips, key=ips.get)
    on = [s for s in sites if s != "none"]
    tm.update(B2_ipSAE_mean=round(st.mean(ips.values()), 3), B2_ipSAE_std=round(st.stdev(ips.values()), 3),
              B2_ipTM=round(st.mean(m["iptm"] for m in res["models"].values()), 3), B2_models_on_epitope=len(on),
              B2_site=max(set(on), key=on.count) if on else "none", B2_coldspots_best=cold[best], B2_coldspots_max=max(cold.values()))
    if a.teammate_mono:
        free = [M.chain_atoms(p, "A") for p in sorted((Path(a.teammate_mono) / TM_NAME).glob("model_?.cif"))]
        if free:
            ref = M.chain_atoms(d / f"model_{best}.cif", "B")
            tm.update(mono_pLDDT=round(st.mean(M.plddt(f) for f in free) / 100, 3), mono_RMSD_A=round(st.mean(M.rmsd(f, ref) for f in free), 2))
rows.append(tm)
for r in ours:
    rows.append({"name": r["name"], "source": r["source"], "length": r["length"], "Cys": r["Cys"], "Ig_like": r["Ig_like"], "aimed_epitope": r["aimed_epitope"],
                 "B2_ipSAE_mean": r["B2_ipSAE_mean"], "B2_ipSAE_std": r["B2_ipSAE_std"], "B2_ipTM": r["B2_ipTM"], "B2_models_on_epitope": r["B2_models_on_epitope"], "B2_site": r["B2_site"],
                 "B2_coldspots_best": r["B2_coldspots_best"], "B2_coldspots_max": r["B2_coldspots_max"], "mono_pLDDT": r["mono_pLDDT"], "mono_RMSD_A": r["mono_RMSD_A"],
                 "AF3_ranking": r["AF3_ranking"], "sequence": r["sequence"], "note": ""})
for i, r in enumerate(rows, 1):
    r["rank"] = i

# format checks + near-duplicate check (identity = identical aligned residues / shorter length)
al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -10, -0.5, "global"


def ident(s1, s2):
    aln = al.align(s1, s2)[0]
    return sum(1 for (a0, a1), (b0, b1) in zip(*aln.aligned) for x, y in zip(s1[a0:a1], s2[b0:b1]) if x == y) / min(len(s1), len(s2))


problems = []
names = [r["name"] for r in rows]
seqs = [r["sequence"] for r in rows]
if len(set(names)) != len(names) or len(set(seqs)) != len(seqs):
    problems.append("duplicate name or sequence")
for r in rows:
    if len(r["sequence"]) > 250 or set(r["sequence"]) - set("ACDEFGHIKLMNPQRSTVWY"):
        problems.append(f"format: {r['name']}")
mx = max(((ident(rows[i]["sequence"], rows[j]["sequence"]), rows[i]["name"], rows[j]["name"]) for i in range(len(rows)) for j in range(i)), key=lambda x: x[0])
print(f"format check: {'OK' if not problems else problems}; {len(rows)} designs, max pairwise identity {mx[0]:.0%} ({mx[1]} vs {mx[2]})")

with open(HERE / "designs_submission.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["name", "sequence"])
    for r in rows:
        w.writerow([r["name"], r["sequence"]])
cols = ["rank", "name", "source", "length", "Cys", "Ig_like", "aimed_epitope", "B2_ipSAE_mean", "B2_ipSAE_std", "B2_ipTM", "B2_models_on_epitope", "B2_site", "B2_coldspots_best",
        "B2_coldspots_max", "mono_pLDDT", "mono_RMSD_A", "AF3_ranking", "note", "sequence"]
with open(HERE / "submission_table.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows([{k: r.get(k, "") for k in cols} for r in rows])
print("wrote designs_submission.csv and submission_table.csv")
