"""Build the two shareable candidate lists from the cross-epitope check.

    .venv\\Scripts\\python.exe -I gc_project\\make_candidate_lists.py [--cross gate1_cross_epitope_check.csv] [--audit gate1_audit_all_930.csv] [--out-dir candidates]

Selection (all rules are the ones of run_gate1_audit.py + run_cross_epitope_check.py):
  Gate A  developability : 0 Cys, Ala <= 20 %, K+E <= 55 %, no homopolymer >= 5
  site    binds E1 and/or E2 (>= 2 tight or >= 3 full hotspots within 4.5 A) and touches 0 of the 19 glycan coldspots
  CLEAN   = the above AND not Ig-like (> 35 % identity to scFv A5 VH/VL or framework motifs) AND not ubiquitin-like (> 40 % identity)
  FLAGGED = the above but Ig-like and/or ubiquitin-like (kept "in case a good one hides in there")
Outputs in <out-dir>: candidates_clean.csv/.fasta, candidates_flagged_ig_ubiquitin.csv/.fasta, cif/clean/*.cif, cif/flagged/*.cif
Sorted by i_pTM (descending) only to give a stable order: i_pTM is noisy, do NOT treat it as the final ranking.
"""
import argparse
import csv
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--cross", default=str(ROOT / "gate1_cross_epitope_check.csv"))
ap.add_argument("--audit", default=str(ROOT / "gate1_audit_all_930.csv"))
ap.add_argument("--cif-root", default=str(ROOT))
ap.add_argument("--out-dir", default=str(ROOT / "candidates"))
ap.add_argument("--no-cif", action="store_true", help="do not copy CIFs")
a = ap.parse_args()
out = Path(a.out_dir)
out.mkdir(parents=True, exist_ok=True)

audit = {r["name"]: r for r in csv.DictReader(open(a.audit, newline="", encoding="utf-8"))}
good = [r for r in csv.DictReader(open(a.cross, newline="", encoding="utf-8")) if r["good"] == "True"]
isflag = lambda r: r["flag_ig_like"] == "True" or r["flag_ubiq_like"] == "True"

COLS = ["name", "sequence", "length", "aimed_epitope", "bound_site", "relation", "i_pTM", "min_pae", "n_coldspots",
        "hot1_tight", "hot1_full", "hot2_tight", "hot2_full", "epi1_res_touched", "epi2_res_touched",
        "pI", "GRAVY", "pct_ala", "pct_KE", "id_scfv_max", "id_ubiquitin", "flag_ig_like", "flag_ubiq_like", "source", "cif"]


def row(r, sub):
    au = audit.get(r["name"], {})
    return {"name": r["name"], "sequence": r["sequence"], "length": r["length"], "aimed_epitope": r["design_epitope"],
            "bound_site": r["site"], "relation": r["relation"], "i_pTM": r["i_pTM"], "min_pae": r["min_pae"], "n_coldspots": r["n_coldspots"],
            **{k: r[k] for k in ("hot1_tight", "hot1_full", "hot2_tight", "hot2_full", "epi1_res_touched", "epi2_res_touched")},
            "pI": au.get("pI", ""), "GRAVY": au.get("GRAVY", ""), "pct_ala": au.get("pct_ala", ""), "pct_KE": au.get("pct_KE", ""),
            "id_scfv_max": r["id_scfv_max"], "id_ubiquitin": r["id_ubiquitin"], "flag_ig_like": r["flag_ig_like"], "flag_ubiq_like": r["flag_ubiq_like"],
            "source": r["source"], "cif": f"cif/{sub}/{r['name']}.cif"}


def write(name, sub, rows):
    rows = sorted(rows, key=lambda r: -float(r["i_pTM"]))
    with open(out / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=COLS)
        wr.writeheader()
        wr.writerows(row(r, sub) for r in rows)
    with open(out / f"{name}.fasta", "w", encoding="utf-8", newline="\n") as f:
        for r in rows:
            f.write(f">{r['name']} len={r['length']} aim=E{r['design_epitope']} site={r['site']} iPTM={float(r['i_pTM']):.2f}\n{r['sequence']}\n")
    if not a.no_cif:
        d = out / "cif" / sub
        d.mkdir(parents=True, exist_ok=True)
        for r in rows:
            shutil.copyfile(Path(a.cif_root) / r["cif_path"], d / f"{r['name']}.cif")
    return rows


clean = write("candidates_clean", "clean", [r for r in good if not isflag(r)])
flagged = write("candidates_flagged_ig_ubiquitin", "flagged", [r for r in good if isflag(r)])
print(f"good (Gate A + binds E1/E2 + 0 coldspots): {len(good)}")
for lab, L in (("CLEAN", clean), ("FLAGGED", flagged)):
    ig = sum(r["flag_ig_like"] == "True" for r in L)
    ub = sum(r["flag_ubiq_like"] == "True" for r in L)
    print(f"{lab:8} {len(L):4}  intended {sum(r['relation']=='intended' for r in L)}, CROSS {sum(r['relation']=='CROSS' for r in L)}, both {sum(r['relation']=='both' for r in L)} | "
          f"aimed E1 {sum(r['design_epitope']=='1' for r in L)} / E2 {sum(r['design_epitope']=='2' for r in L)} | Ig-like {ig}, ubiquitin-like {ub} | i_pTM>=0.5: {sum(float(r['i_pTM'])>=0.5 for r in L)}")
print("wrote", out)
