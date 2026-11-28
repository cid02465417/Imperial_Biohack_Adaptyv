"""Tight hotspot sub-patches (max pairwise CA distance <= 16 A) for each epitope, measured on 5LJY.cif chain A.

    python -I gc_project/select_hotspots.py        # prints the table and writes hotspots_tight.json

Score of a residue = number of heavy-atom pairs < 4.5 A to the antibody it was taken from (epitope 1: scFv A5 in 5LJY;
epitope 2: Fab 4G2 in 6Z06, mapped to 5LJY numbering) + HYDRO_BONUS if the residue is hydrophobic. All k-subsets (k = 5, else 4)
whose max pairwise CA distance is <= SPAN are enumerated and the best total score wins. Residues that have a glycan coldspot
within COLD_MIN heavy-atom Angstrom are excluded first (a hotspot next to a not_binding residue would fight itself).
"""
import itertools
import json
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser

HERE = Path(__file__).resolve().parent
SPAN, HYDRO_BONUS, COLD_MIN = 16.0, 15.0, 5.0
HYDRO = set("AVILMFWYP")
HOT = {"epitope1": [85, 94, 95, 97, 100, 102, 137, 139], "epitope2": [65, 67, 68, 69, 147, 148, 150, 152, 193, 194, 195]}
COLD = [34, 191, 203, 204, 207, 273, 274, 277, 278, 280, 282, 283, 284, 292, 294, 296, 297, 298, 299]
# 5LJY number -> 6Z06 number for epitope-2 residues (alignment of section 5 of target_report.md)
MAP_6Z06 = {65: 723, 67: 725, 68: 726, 69: 727, 147: 805, 148: 806, 150: 808, 152: 810, 193: 851, 194: 852, 195: 853}
AA = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
      "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def heavy(res):
    return np.array([a.coord for a in res if a.element not in ("H", "D")])


def pairs_to(res, other_atoms):
    return int((np.linalg.norm(heavy(res)[:, None] - other_atoms[None], axis=2) < 4.5).sum())


def main():
    y = MMCIFParser(QUIET=True).get_structure("y", str(HERE / "data" / "5LJY.cif"))[0]
    A = {r.id[1]: r for r in y["A"] if r.id[0] == " "}
    ab5 = np.vstack([heavy(r) for c in "HL" for r in y[c] if r.id[0] == " "])
    z = PDBParser(QUIET=True).get_structure("z", str(HERE / "data" / "6Z06.pdb"))[0]
    Z = {r.id[1]: r for r in z["A"] if r.id[0] == " "}
    ab6 = np.vstack([heavy(r) for c in "HL" for r in z[c] if r.id[0] == " "])
    cold_xyz = {c: heavy(A[c]) for c in COLD}
    out = {}
    for epi, hs in HOT.items():
        ca = {n: A[n]["CA"].coord for n in hs}
        D = {(a, b): float(np.linalg.norm(ca[a] - ca[b])) for a in hs for b in hs}
        print(f"\n=== {epi}: {len(hs)} hotspots, max pairwise CA distance = {max(D.values()):.1f} A")
        contacts = {n: (pairs_to(A[n], ab5) if epi == "epitope1" else pairs_to(Z[MAP_6Z06[n]], ab6)) for n in hs}
        near_cold = {n: min(float(np.linalg.norm(heavy(A[n])[:, None] - cold_xyz[c][None], axis=2).min()) for c in COLD) for n in hs}
        score = {n: contacts[n] + (HYDRO_BONUS if AA[A[n].get_resname()] in HYDRO else 0.0) for n in hs}
        print("res  aa  contact_pairs  hydrophobic  nearest_coldspot_A  score")
        for n in hs:
            print(f"{n:>3}  {AA[A[n].get_resname()]}   {contacts[n]:>6}        {'yes' if AA[A[n].get_resname()] in HYDRO else 'no ':>3}        {near_cold[n]:>6.1f}          {score[n]:>6.1f}")
        ok = [n for n in hs if near_cold[n] >= COLD_MIN]
        dropped = [n for n in hs if n not in ok]
        if dropped:
            print(f"excluded (coldspot within {COLD_MIN} A): {dropped}")
        best = None
        for k in (5, 4):
            for sub in itertools.combinations(ok, k):
                span = max(D[(a, b)] for a in sub for b in sub)
                if span <= SPAN:
                    s = sum(score[n] for n in sub)
                    if best is None or s > best[0]:
                        best = (s, sub, span)
            if best:
                break
        s, sub, span = best
        print(f"--> tight sub-patch ({len(sub)} residues): {','.join('A%d' % n for n in sub)} | max CA span {span:.1f} A | score {s:.0f}")
        out[epi] = {"hotspots": ",".join(str(n) for n in sub), "max_ca_span_A": round(span, 1), "excluded_near_coldspot": dropped,
                    "residues": {str(n): {"aa": AA[A[n].get_resname()], "contact_pairs": contacts[n]} for n in sub}}
    (HERE / "hotspots_tight.json").write_text(json.dumps(out, indent=1))
    print("\nwrote hotspots_tight.json")


if __name__ == "__main__":
    main()
