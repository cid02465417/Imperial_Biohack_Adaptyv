"""Analyse AlphaFold Server (AlphaFold 3) results of target(+NAG on N280) + binder jobs, same metrics as the Boltz-2 validation plus the explicit glycan.

    python -I gc_project/ipsae_pipeline/analyze_af3_server.py --jobs <folder with one extracted zip per job: gcnag_<design>/> \
        --candidates gc_project/candidates/final/final_shortlist.csv --out af3_results.csv

AlphaFold Server output per job: fold_<job>_model_0..4.cif, fold_<job>_full_data_0..4.json (PAE), fold_<job>_summary_confidences_0..4.json.
Chains: A = Gc 15-311 (297 aa, residue number + 14 = PDB number), B = binder, C = the N-acetyl-glucosamine placed on N266 of chain A (= N280).
Per design, over the 5 models:
  ipSAE_mean/std/max     ipsae.py (vendored, pae/dist cutoff 15/15), best direction ('max' row) for chains A-B
  ipTM_mean              AlphaFold 3 interface pTM (summary_confidences)
  models_on_epitope      models touching epitope 1 or 2 (>= 2 tight or >= 3 full hotspots within 4.5 A), bound_site = most frequent site
  n_coldspots / _max     coldspots (19 residues around N280) touched in the best model (highest ipSAE) / worst of the 5
  n280_models            models where the binder touches N280 itself
  glycan_contact_models  models where a binder heavy atom is within 4.5 A of the explicit NAG; glycan_min_dist_best = closest distance in the best model
"""
import argparse
import csv
import statistics as st
import subprocess
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_ipsae as A  # noqa: E402

COLD = set(A.COLD)


def ipsae_ab(job: Path, i: int) -> float:
    stem = next(job.glob(f"*_model_{i}.cif"))
    pae = next(job.glob(f"*_full_data_{i}.json"))
    subprocess.run([sys.executable, str(HERE / "ipsae.py"), str(pae), str(stem), "15", "15"], capture_output=True, text=True, timeout=300)
    txt = stem.with_name(stem.stem + "_15_15.txt")
    lines = [l for l in txt.read_text().splitlines() if l.strip() and not l.startswith("#")]
    head = [h.strip() for h in lines[0].split(",")]
    best = 0.0
    for l in lines[1:]:
        d = dict(zip(head, [x.strip() for x in l.split(",")]))
        if d.get("Type") == "max" and {d["Chn1"], d["Chn2"]} == {"A", "B"}:
            best = float(d["ipSAE"])
    return best


def glycan_contact(cif: Path):
    s = MMCIFParser(QUIET=True).get_structure("m", str(cif))[0]
    if "C" not in [c.id for c in s]:
        return None
    nag = np.array([a.coord for a in s["C"].get_atoms() if a.element not in ("H", "D")])
    bx = np.array([a.coord for a in s["B"].get_atoms() if a.element not in ("H", "D")])
    return float(np.linalg.norm(nag[:, None] - bx[None], axis=2).min())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    cand = {r["name"].lower(): r for r in csv.DictReader(open(a.candidates, newline="", encoding="utf-8"))}
    rows = []
    for job in sorted(Path(a.jobs).glob("gcnag_*")):
        name = job.name[len("gcnag_"):]
        c = cand.get(name.lower())
        if c is None:
            continue
        ips, iptm, sites, cold, n280, gl = {}, [], {}, {}, 0, {}
        for i in range(5):
            cif = next(job.glob(f"*_model_{i}.cif"))
            ips[i] = ipsae_ab(job, i)
            import json
            iptm.append(json.loads(next(job.glob(f"*_summary_confidences_{i}.json")).read_text())["iptm"])
            t = A.touched(cif)
            e1, e2 = A.binds(t, 1), A.binds(t, 2)
            sites[i] = "E1+E2" if e1 and e2 else "E1" if e1 else "E2" if e2 else "none"
            cold[i] = len(t & COLD)
            n280 += 280 in t
            gl[i] = glycan_contact(cif)
        best = max(ips, key=ips.get)
        on = [s for s in sites.values() if s != "none"]
        cnt = {s: on.count(s) for s in set(on)} or {"none": 5}
        gd = [d for d in gl.values() if d is not None]
        rows.append({"name": c["name"], "group": c.get("group", ""), "length": c["length"], "ipSAE_mean": round(st.mean(ips.values()), 3), "ipSAE_std": round(st.stdev(ips.values()), 3),
                     "ipSAE_max": round(max(ips.values()), 3), "ipTM_mean": round(st.mean(iptm), 3), "models_on_epitope": len(on), "bound_site": max(cnt, key=cnt.get),
                     "n_coldspots": cold[best], "n_coldspots_max": max(cold.values()), "n280_models": n280,
                     "glycan_contact_models": sum(d <= 4.5 for d in gd), "glycan_min_dist_best": round(gl[best], 1) if gl[best] is not None else "",
                     "boltz2_ipSAE_mean": c.get("ipSAE_mean", ""), "boltz2_models_on_epitope": c.get("models_on_epitope", ""), "boltz2_site": c.get("bound_site", ""),
                     "flag_ig_like": c.get("flag_ig_like", ""), "sequence": c["sequence"]})
    rows.sort(key=lambda r: -r["ipSAE_mean"])
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} designs")
    print(f"{'name':28} {'grp':12} {'len':>3} {'site':5} {'on_ep':>5} {'cold':>4}/{'max':<3} {'ipSAE':>6} {'std':>5} {'ipTM':>5} {'glyc(n/d)':>9} | Boltz2 ipSAE/on_ep/site")
    for r in rows:
        print(f"{r['name']:28} {r['group'][:12]:12} {r['length']:>3} {r['bound_site']:5} {r['models_on_epitope']:>5} {r['n_coldspots']:>4}/{r['n_coldspots_max']:<3} {r['ipSAE_mean']:>6.2f} {r['ipSAE_std']:>5.2f} {r['ipTM_mean']:>5.2f} "
              f"{r['glycan_contact_models']:>4}/{r['glycan_min_dist_best']!s:>4} | {r['boltz2_ipSAE_mean']}/{r['boltz2_models_on_epitope']}/{r['boltz2_site']}")


if __name__ == "__main__":
    main()
