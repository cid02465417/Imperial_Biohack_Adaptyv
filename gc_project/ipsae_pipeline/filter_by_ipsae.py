"""Filter a candidates list with the Boltz-2 + ipSAE results (run_boltz_ipsae_modal.py -> analyze_ipsae.py), applying three removal rules in order.

    python -I gc_project/ipsae_pipeline/filter_by_ipsae.py --candidates gc_project/candidates/candidates_clean.csv \
        --ipsae-csv gc_project/ipsae_pipeline/ipsae_clean39.csv --run-dir <local folder with msa/<design>/model_i.cif> \
        --out gc_project/candidates/candidates_clean_filtered

Rules (a design is removed by the FIRST rule it fails):
  1  off-target     : binder touches epitope 1 or 2 (>= 2 tight or >= 3 full hotspots, 4.5 A) in fewer than --min-on-site (2) of the 5 MSA-mode models
  2  glycan clash   : N280 touched, or >= --cold-n (4) of the 19 coldspots touched, in >= --majority (3) of the 5 MSA-mode models
                      (1-2 coldspots at the border are tolerated: to be re-checked later with the explicit sugar)
  3  pure noise     : ipSAE mean < --noise (0.05) in BOTH the msa and the nomsa mode (not applied when the nomsa result is missing)
Outputs <out>.csv / <out>.fasta (survivors, with the ipSAE columns) and <out>_removed.csv (name + rule that removed it).
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_ipsae as A  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--candidates", required=True)
ap.add_argument("--ipsae-csv", required=True)
ap.add_argument("--run-dir", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--min-on-site", type=int, default=2)
ap.add_argument("--cold-n", type=int, default=4)
ap.add_argument("--majority", type=int, default=3)
ap.add_argument("--noise", type=float, default=0.05)
a = ap.parse_args()

cand = {r["name"]: r for r in csv.DictReader(open(a.candidates, newline="", encoding="utf-8"))}
ip = {}
for r in csv.DictReader(open(a.ipsae_csv, newline="", encoding="utf-8")):
    ip.setdefault(r["name"], {})[r["mode"]] = r
COLD = set(A.COLD)
keep, removed = [], []
for name, c in cand.items():
    m = ip.get(name, {})
    if "msa" not in m:
        removed.append({"name": name, "rule": "no_msa_result"})
        continue
    msa, nom = m["msa"], m.get("nomsa")
    touch = sum(s != "none" for s in msa["sites_per_model"].split("/"))
    n280 = n_cold = 0
    for i in range(5):
        f = Path(a.run_dir) / "msa" / name / f"model_{i}.cif"
        if not f.exists():
            continue
        t = A.touched(f) & COLD
        n280 += 280 in t
        n_cold += len(t) >= a.cold_n
    ipm = float(msa["ipsae_mean"])
    ipn = float(nom["ipsae_mean"]) if nom else None
    rule = ("1_off_target" if touch < a.min_on_site else
            "2_glycan_clash" if (n280 >= a.majority or n_cold >= a.majority) else
            "3_noise" if (ipn is not None and ipm < a.noise and ipn < a.noise) else "")
    if rule:
        removed.append({"name": name, "rule": rule, "models_on_epitope_msa": touch, "models_N280": n280, "models_ge_cold_n": n_cold, "ipsae_msa": ipm, "ipsae_nomsa": ipn})
        continue
    row = dict(c)
    row.update({"ipsae_msa_mean": ipm, "ipsae_msa_m0": msa["ipsae_m0"], "ipsae_nomsa_mean": "" if nom is None else ipn,
                "iptm_msa": msa["iptm_mean"], "models_on_epitope_msa": touch, "msa_site": msa["site"], "models_N280": n280, "models_ge_cold_n": n_cold,
                "nomsa_on_site": "" if nom is None else nom["on_site"]})
    keep.append(row)
keep.sort(key=lambda r: -r["ipsae_msa_mean"])
out = Path(a.out)
with open(f"{out}.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(keep[0].keys()))
    w.writeheader()
    w.writerows(keep)
with open(f"{out}.fasta", "w", encoding="utf-8", newline="\n") as f:
    for r in keep:
        f.write(f">{r['name']} len={r['length']} ipSAE_msa={r['ipsae_msa_mean']:.2f}\n{r['sequence']}\n")
cols = list(dict.fromkeys(k for r in removed for k in r))
with open(f"{out}_removed.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(removed)
from collections import Counter
print(f"{len(cand)} candidates -> {len(keep)} kept; removed: {dict(Counter(r['rule'] for r in removed))}")
