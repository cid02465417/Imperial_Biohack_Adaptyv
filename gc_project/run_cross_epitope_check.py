"""Cross-epitope check on the designs that pass Gate A (developability): which epitope does each design REALLY bind in the refolded complex?

    .venv\\Scripts\\python.exe -I gc_project\\run_cross_epitope_check.py

A design aimed at epitope 1 that lands on epitope 2 (or the reverse) is still useful, so each design is tested against BOTH sites
(heavy-atom distance <= 4.5 A, PDB numbering):  binds_E1 / binds_E2 = (>= 2 tight hotspots OR >= 3 full hotspots of that epitope);
the residue-level overlap with the full crystal epitopes (24 and 17 residues) is reported too. Coldspots (19 glycan residues) must be untouched.
Output: gate1_cross_epitope_check.csv (717 Gate-A-passing designs).
"""
import csv
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser

ROOT = Path(__file__).resolve().parent
CIF_ROOT = ROOT                      # folder the relative cif_path column is resolved against (--cif-root)
E1_RES = [78, 82, 83, 84, 85, 86, 93, 94, 95, 96, 97, 98, 100, 101, 102, 135, 136, 137, 138, 139, 141, 232, 234, 235]                    # 24
E2_RES = [65, 67, 68, 69, 147, 148, 149, 150, 152, 173, 193, 194, 195, 217, 287, 288, 289]                                              # 17
HOT = {1: {"tight": [95, 97, 100, 102], "full": [85, 94, 95, 97, 100, 102, 137, 139]},
       2: {"tight": [67, 68, 148, 150, 195], "full": [65, 67, 68, 69, 147, 148, 150, 152, 193, 194, 195]}}
COLD = [34, 191, 203, 204, 207, 273, 274, 277, 278, 280, 282, 283, 284, 292, 294, 296, 297, 298, 299]
REF = "".join((ROOT / "target_457.fasta").read_text().splitlines()[1:])
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L",
       "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
NEED = sorted(set(E1_RES) | set(E2_RES) | set(COLD))


def touched_sets(cif_path):
    s = MMCIFParser(QUIET=True).get_structure("d", str(CIF_ROOT / cif_path))[0]
    ch = sorted(s, key=lambda c: -sum(1 for r in c if r.id[0] == " "))
    tgt, bnd = ch[0], ch[1]
    mp = {r.id[1]: r for r in tgt if r.id[0] == " "}
    assert sum(n in mp and AA3.get(mp[n].get_resname(), "X") == REF[n - 1] for n in NEED) >= len(NEED) - 1, f"numbering mismatch in {cif_path}"
    bx = np.array([a.coord for a in bnd.get_atoms() if a.element not in ("H", "D")])
    out = set()
    for n in NEED:
        if n in mp and np.linalg.norm(np.array([a.coord for a in mp[n] if a.element not in ("H", "D")])[:, None] - bx[None], axis=2).min() <= 4.5:
            out.add(n)
    return out


def main():
    import argparse
    global CIF_ROOT
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit", default=str(ROOT / "gate1_audit_all_930.csv"), help="output of run_gate1_audit.py")
    ap.add_argument("--cif-root", default=str(ROOT))
    ap.add_argument("--out", default=str(ROOT / "gate1_cross_epitope_check.csv"))
    a = ap.parse_args()
    CIF_ROOT = Path(a.cif_root)
    rows = [r for r in csv.DictReader(open(a.audit, newline="", encoding="utf-8")) if r["dev_pass"] == "True"]
    res = []
    for r in rows:
        t = touched_sets(r["cif_path"])
        d = {"name": r["name"], "source": r["source"], "design_epitope": r["epitope"][-1], "length": r["length"], "i_pTM": r["i_pTM"], "min_pae": r["min_pae"],
             # informational flags from the Gate 1 audit (never used to reject): identity to scFv A5 VH/VL and to ubiquitin
             "flag_ig_like": r["flag_ig_like"], "flag_ubiq_like": r["flag_ubiq_like"], "id_scfv_max": r["id_scfv_max"], "id_ubiquitin": r["id_ubiquitin"]}
        for e in (1, 2):
            d[f"hot{e}_tight"] = len(t & set(HOT[e]["tight"]))
            d[f"hot{e}_full"] = len(t & set(HOT[e]["full"]))
            d[f"epi{e}_res_touched"] = len(t & set(E1_RES if e == 1 else E2_RES))
            d[f"binds_E{e}"] = d[f"hot{e}_tight"] >= 2 or d[f"hot{e}_full"] >= 3
        d["n_coldspots"] = len(t & set(COLD))
        d["site"] = "E1+E2" if d["binds_E1"] and d["binds_E2"] else "E1" if d["binds_E1"] else "E2" if d["binds_E2"] else "neither"
        d["relation"] = ("none" if d["site"] == "neither" else "both" if d["site"] == "E1+E2" else
                         "intended" if d["site"][-1] == d["design_epitope"] else "CROSS")
        d["good"] = d["site"] != "neither" and d["n_coldspots"] == 0
        d["sequence"] = r["sequence"]
        d["cif_path"] = r["cif_path"]
        res.append(d)
    cols = list(res[0].keys())
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=cols)
        wr.writeheader()
        wr.writerows(res)
    f_ = lambda x: float(x["i_pTM"])
    print(f"Gate-A-passing designs analysed: {len(res)}\n")
    print("Where do they really bind (hotspot rule), and are they clean of coldspots?")
    print(f"{'design aimed at':16} {'intended site':>14} {'CROSS site':>11} {'both':>5} {'neither':>8}   | clean of coldspots: intended / CROSS / both")
    for e in ("1", "2"):
        R = [x for x in res if x["design_epitope"] == e]
        c = lambda rel, clean=False: sum(1 for x in R if x["relation"] == rel and (x["n_coldspots"] == 0 or not clean))
        print(f"epitope {e} (n={len(R):3}) {c('intended'):>14} {c('CROSS'):>11} {c('both'):>5} {c('none'):>8}   | {c('intended', True)} / {c('CROSS', True)} / {c('both', True)}")
    good = [x for x in res if x["good"]]
    print(f"\nGOOD (binds E1 and/or E2 by the hotspot rule AND 0 coldspots): {len(good)} of {len(res)}  -> intended {sum(x['relation']=='intended' for x in good)}, "
          f"CROSS {sum(x['relation']=='CROSS' for x in good)}, both {sum(x['relation']=='both' for x in good)}")
    for lab, lo, hi in (("i_pTM >= 0.50", 0.50, 9), ("0.35 <= i_pTM < 0.50", 0.35, 0.50)):
        S = [x for x in good if lo <= f_(x) < hi]
        print(f"  {lab}: {len(S)}  (intended {sum(x['relation']=='intended' for x in S)}, CROSS {sum(x['relation']=='CROSS' for x in S)}, both {sum(x['relation']=='both' for x in S)})")
    print("\nCROSS designs with 0 coldspots, best i_pTM first (design aimed at one epitope, bound to the other):")
    print(f"{'name':28} aim site iPTM  len hotE1t/f  hotE2t/f  E1res E2res")
    for x in sorted([x for x in good if x["relation"] == "CROSS"], key=lambda x: -f_(x))[:15]:
        print(f"{x['name']:28} {x['design_epitope']:>3} {x['site']:>4} {f_(x):>5.2f} {x['length']:>4}   {x['hot1_tight']}/{x['hot1_full']:<2}      {x['hot2_tight']}/{x['hot2_full']:<2}     {x['epi1_res_touched']:>3}  {x['epi2_res_touched']:>3}")
    print("\nTop 10 GOOD designs overall by i_pTM (any relation):")
    for x in sorted(good, key=lambda x: -f_(x))[:10]:
        print(f"{x['name']:28} aim {x['design_epitope']} -> {x['site']:6} {x['relation']:8} iPTM {f_(x):.2f} len {x['length']} cold {x['n_coldspots']}")


if __name__ == "__main__":
    main()
