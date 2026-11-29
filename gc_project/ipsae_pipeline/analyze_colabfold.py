"""Analyse ColabFold (AF2-multimer v3, 5 models) target + binder results from biomodals/modal_alphafold.py, same metrics as the Boltz-2 / AlphaFold 3 tables.

    python -I gc_project/ipsae_pipeline/analyze_colabfold.py --runs <folder with <design>/<design>.result.zip> --candidates gc_project/candidates/final/final_shortlist.csv --out colabfold_results.csv

Input per design: the zip written by modal_alphafold.py (--return-all-files) with <design>_unrelaxed_rank_00N_alphafold2_multimer_v3_model_M_seed_000.pdb and the matching *_scores_*.json.
Chains: A = Gc 15-311 (297 aa, residue number + 14 = PDB number), B = binder. No glycan in ColabFold: coldspot contacts only (19 residues around N280).
Columns: ipSAE_mean/std/max (ipsae.py, 15/15, AF2 json PAE), ipTM_mean, models_on_epitope, bound_site, n_coldspots (best model by ipSAE) / n_coldspots_max, n280_models.
"""
import argparse
import csv
import json
import statistics as st
import subprocess
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ipsae as A  # noqa: E402

COLD = set(A.COLD)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cand = {r["name"].lower(): r for r in csv.DictReader(open(a.candidates, newline="", encoding="utf-8"))}
    rows = []
    for d in sorted(p for p in Path(a.runs).iterdir() if p.is_dir()):
        c = cand.get(d.name.lower())
        z = next(d.glob("*.result.zip"), None)
        if c is None or z is None:
            continue
        ex = d / "extracted"
        if not ex.exists():
            zipfile.ZipFile(z).extractall(ex)
        ips, iptm, sites, cold, n280 = {}, [], {}, {}, 0
        for pdb in sorted(ex.glob("*_unrelaxed_rank_*_model_*_seed_*.pdb")):
            js = next(ex.glob(pdb.name.replace("_unrelaxed_", "_scores_").replace(".pdb", ".json")))
            subprocess.run([sys.executable, str(HERE / "ipsae.py"), str(js), str(pdb), "15", "15"], capture_output=True, text=True, timeout=300)
            txt = pdb.with_name(pdb.stem + "_15_15.txt")
            lines = [l for l in txt.read_text().splitlines() if l.strip() and not l.startswith("#")]
            head = [h.strip() for h in lines[0].split(",")]
            v = 0.0
            for l in lines[1:]:
                r = dict(zip(head, [x.strip() for x in l.split(",")]))
                if r.get("Type") == "max" and {r["Chn1"], r["Chn2"]} == {"A", "B"}:
                    v = float(r["ipSAE"])
            k = pdb.name
            ips[k] = v
            iptm.append(json.loads(js.read_text()).get("iptm", float("nan")))
            t = A.touched(pdb)
            e1, e2 = A.binds(t, 1), A.binds(t, 2)
            sites[k] = "E1+E2" if e1 and e2 else "E1" if e1 else "E2" if e2 else "none"
            cold[k] = len(t & COLD)
            n280 += 280 in t
        if not ips:
            continue
        best = max(ips, key=ips.get)
        on = [s for s in sites.values() if s != "none"]
        cnt = {s: on.count(s) for s in set(on)} or {"none": 1}
        rows.append({"name": c["name"], "group": c.get("group", ""), "length": c["length"], "n_models": len(ips), "ipSAE_mean": round(st.mean(ips.values()), 3),
                     "ipSAE_std": round(st.stdev(ips.values()), 3) if len(ips) > 1 else 0.0, "ipSAE_max": round(max(ips.values()), 3), "ipTM_mean": round(st.mean(iptm), 3),
                     "models_on_epitope": len(on), "bound_site": max(cnt, key=cnt.get), "n_coldspots": cold[best], "n_coldspots_max": max(cold.values()), "n280_models": n280,
                     "boltz2_ipSAE_mean": c.get("ipSAE_mean", ""), "boltz2_models_on_epitope": c.get("models_on_epitope", ""), "boltz2_site": c.get("bound_site", ""),
                     "flag_ig_like": c.get("flag_ig_like", ""), "sequence": c["sequence"]})
    rows.sort(key=lambda r: -r["ipSAE_mean"])
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} designs")
    print(f"{'name':28} {'grp':12} {'len':>3} {'site':5} {'on_ep':>5} {'cold':>4}/{'max':<3} {'ipSAE':>6} {'std':>5} {'ipTM':>5} | Boltz2 ipSAE/on_ep/site")
    for r in rows:
        print(f"{r['name']:28} {r['group'][:12]:12} {r['length']:>3} {r['bound_site']:5} {r['models_on_epitope']:>5} {r['n_coldspots']:>4}/{r['n_coldspots_max']:<3} {r['ipSAE_mean']:>6.2f} {r['ipSAE_std']:>5.2f} {r['ipTM_mean']:>5.2f} | {r['boltz2_ipSAE_mean']}/{r['boltz2_models_on_epitope']}/{r['boltz2_site']}")


if __name__ == "__main__":
    main()
