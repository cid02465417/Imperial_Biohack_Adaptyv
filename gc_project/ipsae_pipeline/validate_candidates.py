"""Two-step Boltz-2 validation table for any candidate list: complex + ipSAE + geometry (test 1) and monomer fold stability (test 2).

    python -I gc_project/ipsae_pipeline/validate_candidates.py --candidates friend_tier1_17.csv \
        --complex-dir <folder holding msa/<name>/{model_i.cif,result.json}> --mono-dir <folder holding <name>/model_i.cif> --out friend_tier1_validated.csv

Inputs come from run_boltz_ipsae_modal.py (--mode msa, 5 samples) and run_boltz_monomer_modal.py (3 samples), see README.md.
Per design (columns of the output):
  ipSAE_mean/std/max, ipTM_mean   over the 5 complex samples (ipsae.py 'max' row, pae/dist cutoff 15/15; std = sample standard deviation)
  models_on_epitope               models (of 5) touching epitope 1 or 2: >= 2 tight or >= 3 full hotspots within 4.5 A (same rule as the Gate-1 audit)
  bound_site                      most frequent site among the 5 models (E1 / E2 / E1+E2 / none)
  n_coldspots                     coldspot residues (of the 19 around N280) touched in the BEST complex model (highest ipSAE); n_coldspots_max = worst of the 5 models
  monomer_pLDDT                   mean pLDDT of the free binder (0-1), 3 samples;  monomer_RMSD = mean over the 3 free samples of the backbone RMSD (N, CA, C, O, Angstrom)
                                  against the best complex model's binder;  monomer_RMSD_min = best of the 3
  pass_all                        models_on_epitope >= 3 AND n_coldspots == 0 AND monomer_pLDDT >= 0.80 AND monomer_RMSD < 4.0
"""
import argparse
import csv
import json
import statistics as st
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze_ipsae as A  # noqa: E402
import analyze_monomer as M  # noqa: E402

COLD = set(A.COLD)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--complex-dir", required=True)
    ap.add_argument("--mono-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-on-epitope", type=int, default=3)
    ap.add_argument("--min-plddt", type=float, default=0.80)
    ap.add_argument("--max-rmsd", type=float, default=4.0)
    a = ap.parse_args()
    rows = []
    for c in csv.DictReader(open(a.candidates, newline="", encoding="utf-8")):
        n = c["name"]
        row = {"name": n, "length": c["length"], "friend_site": c.get("site", ""), "friend_ipsae_crop": c.get("ipsae_crop", "")}
        rj = Path(a.complex_dir) / "msa" / n / "result.json"
        if not rj.exists():
            row["error"] = "no complex result"
            rows.append(row)
            continue
        res = json.loads(rj.read_text())
        models = {int(i): m for i, m in res["models"].items() if "max" in m["ipsae"]}
        ips = {i: m["ipsae"]["max"]["ipSAE"] for i, m in models.items()}
        iptm = [m["iptm"] for m in models.values() if m.get("iptm") is not None]
        sites, cold = {}, {}
        for i in models:
            t = A.touched(Path(a.complex_dir) / "msa" / n / f"model_{i}.cif")
            e1, e2 = A.binds(t, 1), A.binds(t, 2)
            sites[i] = "E1+E2" if e1 and e2 else "E1" if e1 else "E2" if e2 else "none"
            cold[i] = len(t & COLD)
        best = max(ips, key=lambda i: (ips[i], models[i].get("iptm") or 0))
        on = [s for s in sites.values() if s != "none"]                  # most frequent site among the models that touch an epitope
        site_count = {s: on.count(s) for s in set(on)} or {"none": 5}
        row.update(ipSAE_mean=round(st.mean(ips.values()), 3), ipSAE_std=round(st.stdev(ips.values()), 3) if len(ips) > 1 else 0.0,
                   ipSAE_max=round(max(ips.values()), 3), ipTM_mean=round(st.mean(iptm), 3) if iptm else "", n_models=len(models),
                   models_on_epitope=sum(s != "none" for s in sites.values()), bound_site=max(site_count, key=site_count.get),
                   n_coldspots=cold[best], n_coldspots_max=max(cold.values()), best_model=best)
        free = [M.chain_atoms(p, "A") for p in sorted((Path(a.mono_dir) / n).glob("model_?.cif"))]
        if free:
            ref = M.chain_atoms(Path(a.complex_dir) / "msa" / n / f"model_{best}.cif", "B")
            r = [M.rmsd(f, ref) for f in free]
            row.update(monomer_pLDDT=round(st.mean(M.plddt(f) for f in free) / 100, 3), monomer_RMSD=round(st.mean(r), 2), monomer_RMSD_min=round(min(r), 2),
                       monomer_samples=len(free))
        else:
            row["error"] = "no monomer result"
        row["pass_all"] = bool(row.get("models_on_epitope", 0) >= a.min_on_epitope and row.get("n_coldspots", 1) == 0
                               and row.get("monomer_pLDDT", 0) >= a.min_plddt and row.get("monomer_RMSD", 99) < a.max_rmsd)
        row["sequence"] = c["sequence"]
        rows.append(row)
    rows.sort(key=lambda r: -(r.get("ipSAE_mean") or -1))
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} designs, pass_all = {sum(bool(r.get('pass_all')) for r in rows)}")
    print(f"gates: models_on_epitope >= {a.min_on_epitope}, n_coldspots == 0 (best model), monomer_pLDDT >= {a.min_plddt}, monomer_RMSD < {a.max_rmsd} A")
    print(f"{'name':20} {'len':>3} {'site':6} {'on_ep':>5} {'cold':>4} {'ipSAE_mean':>10} {'std':>5} {'pLDDT':>6} {'RMSD':>5}  pass")
    for r in rows:
        print(f"{r['name']:20} {r['length']:>3} {r.get('bound_site', '-'):6} {r.get('models_on_epitope', '-')!s:>5} {r.get('n_coldspots', '-')!s:>4} "
              f"{r.get('ipSAE_mean', '-')!s:>10} {r.get('ipSAE_std', '-')!s:>5} {r.get('monomer_pLDDT', '-')!s:>6} {r.get('monomer_RMSD', '-')!s:>5}  {'PASS' if r.get('pass_all') else '-'}")


if __name__ == "__main__":
    main()
