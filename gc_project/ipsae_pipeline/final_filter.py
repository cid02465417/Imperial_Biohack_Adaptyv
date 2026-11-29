"""Final shortlist: apply the 5 gates to the 3 pass lists together (output of make_pass_lists.py).

    python -I gc_project/ipsae_pipeline/final_filter.py --lists gc_project/candidates/pass_lists --out-dir gc_project/candidates/final

Gates (a design must pass all; the removal table lists every gate a design fails, not only the first):
  site        models_on_epitope >= 3      (>= 3 of 5 Boltz-2 MSA-mode models touch epitope 1 or 2: >= 2 tight or >= 3 full hotspots within 4.5 A)
  glycan      n_coldspots == 0            (coldspots of the 19 around N280, in the BEST complex model = highest ipSAE; n_coldspots_max = worst of the 5 is kept as an informative column)
  monomer     monomer_pLDDT >= 0.80 and monomer_RMSD <= 2.5 A   (free binder vs the best complex model, mean of 3 free samples)
  interface   ipSAE_MSA >= 0.15           (floor anchored on the scFv A5 positive control: ipSAE 0.24 with MSA)
  dedup       if two sequences share > 90 % identity keep only the one with the best ipSAE_MSA
Identity = identical aligned residues / length of the SHORTER sequence, global alignment (BLOSUM62, gap open -10, extend -0.5).
"""
import argparse
import csv
from pathlib import Path

from Bio.Align import PairwiseAligner, substitution_matrices

ap = argparse.ArgumentParser()
ap.add_argument("--lists", required=True, help="folder with the three *_pass CSV files")
ap.add_argument("--out-dir", required=True)
ap.add_argument("--min-on-epitope", type=int, default=3)
ap.add_argument("--min-plddt", type=float, default=0.80)
ap.add_argument("--max-rmsd", type=float, default=2.5)
ap.add_argument("--min-ipsae", type=float, default=0.15)
ap.add_argument("--max-identity", type=float, default=0.90)
a = ap.parse_args()
out = Path(a.out_dir)
out.mkdir(parents=True, exist_ok=True)

rows = []
for p in sorted(Path(a.lists).glob("*_pass.csv")):
    rows += list(csv.DictReader(open(p, newline="", encoding="utf-8")))
print(f"input: {len(rows)} designs from {len(list(Path(a.lists).glob('*_pass.csv')))} lists")

f = lambda r, k: float(r[k]) if r.get(k, "") != "" else float("nan")
gates = {
    "site": lambda r: f(r, "models_on_epitope") >= a.min_on_epitope,
    "glycan": lambda r: f(r, "n_coldspots") == 0,
    "monomer": lambda r: f(r, "monomer_pLDDT") >= a.min_plddt and f(r, "monomer_RMSD") <= a.max_rmsd,
    "interface": lambda r: f(r, "ipSAE_mean") >= a.min_ipsae,
}
passed, removed = [], []
for r in rows:
    fails = [g for g, fn in gates.items() if not fn(r)]
    (removed if fails else passed).append({**r, "failed_gates": "+".join(fails)} if fails else r)

al = PairwiseAligner()
al.substitution_matrix = substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score = -10, -0.5
al.mode = "global"


def identity(s1, s2):
    aln = al.align(s1, s2)[0]
    same = sum(1 for (a0, a1), (b0, b1) in zip(*aln.aligned) for x, y in zip(s1[a0:a1], s2[b0:b1]) if x == y)
    return same / min(len(s1), len(s2))


kept = []
for r in sorted(passed, key=lambda r: -float(r["ipSAE_mean"])):
    clone_of = next((k for k in kept if identity(r["sequence"], k["sequence"]) > a.max_identity), None)
    if clone_of:
        removed.append({**r, "failed_gates": f"dedup(>{int(a.max_identity * 100)}% identical to {clone_of['name']})"})
    else:
        kept.append(r)

COLS = list(rows[0].keys())
with open(out / "final_shortlist.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS)
    w.writeheader()
    w.writerows(kept)
with open(out / "final_shortlist.fasta", "w", encoding="utf-8", newline="\n") as fh:
    for r in kept:
        fh.write(f">{r['name']} group={r['group']} len={r['length']} ipSAE_msa={float(r['ipSAE_mean']):.2f}\n{r['sequence']}\n")
with open(out / "final_removed.csv", "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=COLS + ["failed_gates"])
    w.writeheader()
    w.writerows(removed)

from collections import Counter
print(f"\nper gate (designs failing it, independent): " + ", ".join(f"{g}={sum(not fn(r) for r in rows)}" for g, fn in gates.items()))
print("by group  (input -> shortlist): " + ", ".join(f"{g}: {sum(r['group'] == g for r in rows)} -> {sum(r['group'] == g for r in kept)}" for g in dict.fromkeys(r['group'] for r in rows)))
print(f"\nSHORTLIST: {len(kept)} designs")
print(f"{'name':28} {'group':13} {'len':>3} {'site':5} {'on_ep':>5} {'cold(max)':>9} {'ipSAE':>6} {'std':>5} {'pLDDT':>6} {'RMSD':>5} Ig Ub")
for r in kept:
    print(f"{r['name']:28} {r['group']:13} {r['length']:>3} {r['bound_site']:5} {r['models_on_epitope']:>5} {r['n_coldspots']:>4}({r['n_coldspots_max']}) {float(r['ipSAE_mean']):>6.2f} "
          f"{float(r['ipSAE_std']):>5.2f} {float(r['monomer_pLDDT']):>6.2f} {float(r['monomer_RMSD']):>5.2f} {r['flag_ig_like'][:1]:>2} {r['flag_ubiq_like'][:1]:>2}")
