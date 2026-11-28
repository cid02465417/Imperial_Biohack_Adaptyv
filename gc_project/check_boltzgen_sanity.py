"""Sanity check of a BoltzGen run: length, cysteines, real contact with Epitope 1 hotspots, i_pTM.

    python -I gc_project/check_boltzgen_sanity.py <downloaded run dir> [epitope1|epitope2]

The run dir is what `modal volume get gc-boltzgen-out <run-id> <dir>` produces. Structures are read from
intermediate_designs_inverse_folded/refold_cif (the refolded complex, primary input of BoltzGen's own analysis).
Pass criteria (user): >=1 design with 80-120 aa, contacting the hotspots, i_pTM >= 0.5. 'Contacting' here = at least
HOTSPOT_MIN of the hotspot residues have a heavy atom within 4.5 A of the binder (the exact counts are printed).
"""
import csv
import sys
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBParser
from Bio.Data.PDBData import protein_letters_3to1_extended as T1
import numpy as np

HERE = Path(__file__).resolve().parent
HOT = {"epitope1": [85, 94, 95, 97, 100, 102, 137, 139], "epitope2": [65, 67, 68, 69, 147, 148, 150, 152, 193, 194, 195]}
COLD = [34, 191, 203, 204, 207, 273, 274, 277, 278, 280, 282, 283, 284, 292, 294, 296, 297, 298, 299]
CUT, HOTSPOT_MIN, IPTM_MIN = 4.5, 4, 0.5


def aa(r):
    n = r.get_resname()
    return T1.get(n) or T1.get(n.title()) or "X"


def heavy(res):
    return np.array([a.coord for a in res if a.element not in ("H", "D")])


def load_reference_numbers():
    """PDB numbers + residue letters of the cropped target, in sequence order."""
    s = PDBParser(QUIET=True).get_structure("c", str(HERE / "target_crop_15_311.pdb"))[0]["A"]
    return [(r.id[1], aa(r)) for r in s]


def main():
    root = Path(sys.argv[1])
    epi = sys.argv[2] if len(sys.argv) > 2 else "epitope1"
    ref = load_reference_numbers()
    ref_aa = dict(ref)
    cifs = sorted(root.rglob("refold_cif/*.cif"))
    print(f"{len(cifs)} refolded complexes found under {root}")
    metrics = {}
    for m in root.rglob("all_designs_metrics.csv"):
        rows = list(csv.DictReader(open(m, newline="")))
        print("metrics file:", m.relative_to(root), "| rows:", len(rows))
        print("metric columns:", [c for c in rows[0] if any(k in c.lower() for k in ("iptm", "ptm", "pae", "plddt", "rmsd", "sequence", "length"))])
        for r in rows:
            metrics[r.get(next((c for c in r if c.lower() in ("id", "design", "design_id", "name", "file_name")), list(r)[0]))] = r
    passed = []
    print("\nname | binder len | n_cys | hotspots touched | coldspots touched | numbering | i_pTM-like metrics")
    for cif in cifs:
        model = MMCIFParser(QUIET=True).get_structure("d", str(cif))[0]
        chains = sorted(model, key=lambda c: -len([r for r in c if r.id[0] == " "]))
        tgt, bnd = chains[0], chains[1]
        tres = [r for r in tgt if r.id[0] == " "]
        bseq = "".join(aa(r) for r in bnd if r.id[0] == " ")
        # numbering: direct if hotspot residue letters match, else by order of the 271 resolved residues
        direct = {r.id[1]: r for r in tres}
        ok_direct = sum(aa(direct[n]) == ref_aa[n] for n in HOT[epi] if n in direct)
        if ok_direct >= len(HOT[epi]) - 1:
            numbering, mapping = "PDB numbers kept", direct
        elif len(tres) == len(ref) and all(aa(r) == a for r, (_, a) in zip(tres, ref)):
            numbering, mapping = "renumbered (mapped by order)", {n: r for r, (n, _) in zip(tres, ref)}
        else:
            numbering, mapping = f"UNVERIFIED (direct letters ok {ok_direct}/{len(HOT[epi])})", direct
        bxyz = np.array([a.coord for a in bnd.get_atoms() if a.element not in ("H", "D")])
        def touched(ids):
            hit = []
            for n in ids:
                if n in mapping and (np.linalg.norm(heavy(mapping[n])[:, None] - bxyz[None], axis=2).min() < CUT):
                    hit.append(n)
            return hit
        h, c = touched(HOT[epi]), touched(COLD)
        mt = next((v for k, v in metrics.items() if k and k in cif.stem), None)
        iptm = {k: round(float(mt[k]), 3) for k in ("design_to_target_iptm", "iptm", "min_design_to_target_pae") if mt and mt.get(k) not in ("", None)}
        print(f"{cif.stem} | {len(bseq)} | {bseq.count('C')} | {len(h)}/{len(HOT[epi])} {h} | {len(c)}/{len(COLD)} | {numbering} | {iptm}")
        best = float(iptm.get("design_to_target_iptm", "nan"))
        if 80 <= len(bseq) <= 120 and len(h) >= HOTSPOT_MIN and best >= IPTM_MIN and bseq.count("C") == 0:
            passed.append(cif.stem)
    print(f"\nPASS (80-120 aa, 0 Cys, >= {HOTSPOT_MIN} hotspots touched, i_pTM-like >= {IPTM_MIN}): {len(passed)} -> {passed}")


if __name__ == "__main__":
    main()
