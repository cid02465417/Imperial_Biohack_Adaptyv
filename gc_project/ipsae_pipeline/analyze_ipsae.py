"""Summarise a Boltz-2 + ipSAE run (output of run_boltz_ipsae_modal.py) into one table, one row per design and mode.

    modal volume get gc-boltz-ipsae <run-id> <local dir>
    python -I gc_project/ipsae_pipeline/analyze_ipsae.py <local dir> --list gc_project/candidates/candidates_clean.csv --out ipsae_clean39.csv

<local dir> holds <mode>/<design>/{model_0..4.cif, model_i_ipsae.txt, result.json}.  Columns:
  ipsae_m0      ipSAE of model_0 only = what the Adaptyv notebook reports (1 sample)
  ipsae_mean/best/min   over the 5 diffusion samples ('max' row of ipsae.py = best direction, pae/dist cutoff 15/15)
  ipsae_BtoA    mean over samples of the binder->target direction;  iptm_mean = Boltz i_pTM
  on_site       number of models (of 5) in which the binder touches >= 2 tight or >= 3 full hotspots of epitope 1 or 2 AND 0 of the 19 coldspots
  site          most frequent epitope hit (E1 / E2 / none); coldspot_models = models touching any coldspot
Boltz writes the target as chain A numbered 1..297 (= PDB number - 14); the residue names are checked against the target sequence.
A design is a good candidate when ipsae_mean is high AND on_site is high: the calibration showed that a good score can come with the wrong site.
"""
import argparse
import csv
import json
import statistics as st
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser

HERE = Path(__file__).resolve().parent
E1_RES = [78, 82, 83, 84, 85, 86, 93, 94, 95, 96, 97, 98, 100, 101, 102, 135, 136, 137, 138, 139, 141, 232, 234, 235]
E2_RES = [65, 67, 68, 69, 147, 148, 149, 150, 152, 173, 193, 194, 195, 217, 287, 288, 289]
HOT = {1: {"tight": [95, 97, 100, 102], "full": [85, 94, 95, 97, 100, 102, 137, 139]},
       2: {"tight": [67, 68, 148, 150, 195], "full": [65, 67, 68, 69, 147, 148, 150, 152, 193, 194, 195]}}
COLD = [34, 191, 203, 204, 207, 273, 274, 277, 278, 280, 282, 283, 284, 292, 294, 296, 297, 298, 299]
OFFSET = 14                                             # PDB number = index in the 297 aa target + 14
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L",
       "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
TARGET = json.loads((HERE.parent / "mosaic_inputs.json").read_text())["targetSequence"]
NEED = sorted(set(E1_RES) | set(E2_RES) | set(COLD))


def touched(cif: Path) -> set:
    from Bio.PDB import PDBParser
    parser = PDBParser(QUIET=True) if str(cif).endswith(".pdb") else MMCIFParser(QUIET=True)   # .pdb: ColabFold / AF2-multimer output
    s = parser.get_structure("m", str(cif))[0]
    tgt, bnd = s["A"], s["B"]
    mp = {r.id[1] + OFFSET: r for r in tgt if r.id[0] == " "}
    ok = sum(n in mp and AA3.get(mp[n].get_resname(), "X") == TARGET[n - OFFSET - 1] for n in NEED)
    assert ok >= len(NEED) - 1, f"numbering mismatch in {cif} ({ok}/{len(NEED)})"
    bx = np.array([a.coord for a in bnd.get_atoms() if a.element not in ("H", "D")])
    out = set()
    for n in NEED:
        if n in mp:
            tx = np.array([a.coord for a in mp[n] if a.element not in ("H", "D")])
            if np.linalg.norm(tx[:, None] - bx[None], axis=2).min() <= 4.5:
                out.add(n)
    return out


def binds(t: set, e: int) -> bool:
    return len(t & set(HOT[e]["tight"])) >= 2 or len(t & set(HOT[e]["full"])) >= 3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--list", default="", help="the candidates CSV that was scored (adds aimed epitope, relation, BoltzGen i_pTM, flags)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    meta = {}
    if a.list:
        meta = {r["name"]: r for r in csv.DictReader(open(a.list, newline="", encoding="utf-8"))}
    rows = []
    for rj in sorted(Path(a.run_dir).glob("*/*/result.json")):
        res = json.loads(rj.read_text())
        mode, name, d = res["mode"], res["name"], rj.parent
        ip = {int(i): m for i, m in res["models"].items() if "max" in m["ipsae"]}
        if not ip:
            rows.append({"name": name, "mode": mode, "n_models": 0})
            continue
        v = lambda key, i: ip[i]["ipsae"]["max"].get(key, float("nan"))
        ipsae = [v("ipSAE", i) for i in sorted(ip)]
        sites, cold_models, on_site = [], 0, 0
        for i in sorted(ip):
            t = touched(d / f"model_{i}.cif")
            e1, e2 = binds(t, 1), binds(t, 2)
            cold = bool(t & set(COLD))
            sites.append("E1+E2" if e1 and e2 else "E1" if e1 else "E2" if e2 else "none")
            cold_models += cold
            on_site += (e1 or e2) and not cold
        m = meta.get(name, {})
        rows.append({
            "name": name, "mode": mode, "n_models": len(ip),
            "ipsae_m0": round(ipsae[0], 3), "ipsae_mean": round(st.mean(ipsae), 3), "ipsae_best": round(max(ipsae), 3), "ipsae_min": round(min(ipsae), 3),
            "ipsae_BtoA": round(st.mean(ip[i]["ipsae"].get("B->A", {}).get("ipSAE", float("nan")) for i in ip), 3),
            "iptm_mean": round(st.mean(ip[i]["iptm"] for i in ip), 3), "pdockq2_mean": round(st.mean(v("pDockQ2", i) for i in ip), 3),
            "on_site": on_site, "coldspot_models": cold_models, "site": Counter(sites).most_common(1)[0][0], "sites_per_model": "/".join(sites),
            "aimed_epitope": m.get("aimed_epitope", ""), "boltzgen_relation": m.get("relation", ""), "boltzgen_i_pTM": m.get("i_pTM", ""),
            "flag_ig_like": m.get("flag_ig_like", ""), "flag_ubiq_like": m.get("flag_ubiq_like", ""), "length": m.get("length", ""),
            "sequence": m.get("sequence", ""), "seconds": res.get("seconds")})
    rows.sort(key=lambda r: (r["mode"] != "msa", -(r.get("ipsae_mean") or -1)))
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=cols)
        wr.writeheader()
        wr.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} rows")
    for mode in dict.fromkeys(r["mode"] for r in rows):
        R = [r for r in rows if r["mode"] == mode and r.get("n_models")]
        ctr = [r for r in R if r["name"].startswith("ctrl_")]
        D = [r for r in R if not r["name"].startswith("ctrl_")]
        print(f"\n== mode {mode}: {len(D)} designs")
        for r in ctr:
            print(f"  control {r['name'][:40]:40} ipSAE mean {r['ipsae_mean']:.3f} (m0 {r['ipsae_m0']:.3f}) iptm {r['iptm_mean']:.2f} on_site {r['on_site']}/5 site {r['site']}")
        if D:
            ms = [r["ipsae_mean"] for r in D]
            print(f"  designs ipSAE mean: median {st.median(ms):.3f}, max {max(ms):.3f}; ipSAE >= 0.4: {sum(x >= 0.4 for x in ms)}; on_site >= 3/5: {sum(r['on_site'] >= 3 for r in D)}")
            print(f"  {'name':30} ipSAE m0/mean/best  iptm  on_site site   BoltzGen aim relation iPTM")
            for r in sorted(D, key=lambda r: -r["ipsae_mean"])[:15]:
                print(f"  {r['name'][:30]:30} {r['ipsae_m0']:.2f}/{r['ipsae_mean']:.2f}/{r['ipsae_best']:.2f}  {r['iptm_mean']:.2f}  {r['on_site']}/5   {r['site']:5}  E{r['aimed_epitope']:>1} {r['boltzgen_relation']:8} {r['boltzgen_i_pTM'][:4]}")


if __name__ == "__main__":
    main()
