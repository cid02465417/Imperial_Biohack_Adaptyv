"""Group the validated candidates into the 3 'pass the tests' lists (CSV + FASTA) in <out-dir>.

    python -I gc_project/ipsae_pipeline/make_pass_lists.py --out-dir gc_project/candidates/pass_lists

  1 friend_pass            teammate's Tier 1 (17) that pass the 4 gates of validate_candidates.py (>= 3/5 models on epitope, 0 coldspot in the best model,
                           monomer pLDDT >= 0.80, monomer RMSD < 4 A)
  2 mine_clean_pass        our clean list after the ipSAE filters (3 designs: off-target / glycan clash / noise rules of filter_by_ipsae.py)
  3 mine_flagged_pass      our Ig-like / ubiquitin-flagged list after the same filters (76), keeping the designs whose free binder folds into the bound
                           shape: monomer pLDDT >= 80 and mean free-vs-bound RMSD (3 free samples x 5 Boltz-2 complex models) <= 2.5 A  (73 designs)
"""
import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

ap = argparse.ArgumentParser()
ap.add_argument("--out-dir", default=str(ROOT / "candidates" / "pass_lists"))
a = ap.parse_args()
out = Path(a.out_dir)
out.mkdir(parents=True, exist_ok=True)


def rd(p):
    return list(csv.DictReader(open(p, newline="", encoding="utf-8")))


def flags(p):
    return {r["name"]: r for r in rd(p)}


mono = {r["name"]: r for r in rd(HERE / "monomer79.csv")}
friend_meta = flags(ROOT / "friend_tier1_17.csv")
clean_meta = flags(ROOT / "candidates" / "candidates_clean_filtered.csv")
flag_meta = flags(ROOT / "candidates" / "candidates_flagged_filtered.csv")

lists = {
    "1_friend_pass": ("friend", [r for r in rd(ROOT / "friend_tier1_validated.csv") if r["pass_all"] == "True"], friend_meta),
    "2_mine_clean_pass": ("mine_clean", rd(ROOT / "candidates" / "validated_mine_clean3.csv"), clean_meta),
    "3_mine_flagged_pass": ("mine_flagged", [r for r in rd(ROOT / "candidates" / "validated_mine_flagged76.csv")
                                             if float(mono[r["name"]]["plddt_mean"]) >= 80 and mono[r["name"]]["rmsd_b2_mean"] != ""
                                             and float(mono[r["name"]]["rmsd_b2_mean"]) <= 2.5], flag_meta),
}
COLS = ["name", "group", "length", "bound_site", "models_on_epitope", "n_coldspots", "n_coldspots_max", "ipSAE_mean", "ipSAE_std", "ipSAE_max", "ipTM_mean",
        "monomer_pLDDT", "monomer_RMSD", "monomer_RMSD_min", "flag_ig_like", "flag_ubiq_like", "sequence"]
for fn, (grp, rows, meta) in lists.items():
    rows = sorted(rows, key=lambda r: -float(r["ipSAE_mean"]))
    with open(out / f"{fn}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        for r in rows:
            m = meta.get(r["name"], {})
            w.writerow({**{k: r.get(k, "") for k in COLS}, "group": grp, "flag_ig_like": m.get("flag_ig_like", ""), "flag_ubiq_like": m.get("flag_ubiq_like", "")})
    with open(out / f"{fn}.fasta", "w", encoding="utf-8", newline="\n") as f:
        for r in rows:
            f.write(f">{r['name']} group={grp} len={r['length']} ipSAE_msa={float(r['ipSAE_mean']):.2f}\n{r['sequence']}\n")
    print(f"{fn}: {len(rows)} designs")
