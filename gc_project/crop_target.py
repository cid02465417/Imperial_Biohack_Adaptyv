"""Crop target_full_5LJY.pdb to chain A residues 15-311 and validate hotspot/coldspot residues."""
import sys
from pathlib import Path

from Bio.PDB import PDBParser, PDBIO, Select

ROOT = Path(__file__).resolve().parent
LO, HI = 15, 311
COLD = "A34,A86,A90,A107,A129,A191,A203,A204,A207,A273,A274,A277,A278,A280,A282,A283,A284,A292,A294,A296,A297,A298,A299"
HOT1 = "A85,A94,A95,A97,A100,A102,A137,A139"
HOT2 = "A65,A67,A68,A69,A147,A148,A150,A152,A193,A194,A195"


class Crop(Select):
    def accept_chain(self, c):
        return c.id == "A"

    def accept_residue(self, r):
        return r.id[0] == " " and LO <= r.id[1] <= HI


def main():
    s = PDBParser(QUIET=True).get_structure("t", str(ROOT / "target_full_5LJY.pdb"))
    io = PDBIO()
    io.set_structure(s)
    out = ROOT / "target_crop_15_311.pdb"
    io.save(str(out), Crop())
    c = PDBParser(QUIET=True).get_structure("c", str(out))[0]
    res = {r.id[1]: r.get_resname() for ch in c for r in ch}
    chains = [ch.id for ch in c]
    nums = sorted(res)
    print(f"chains: {chains}; residues: {len(res)}; range {nums[0]}-{nums[-1]}; "
          f"atoms: {sum(1 for _ in c.get_atoms())}; hetero: {sum(1 for r in c.get_residues() if r.id[0] != ' ')}")
    missing_in = [n for n in range(nums[0], nums[-1] + 1) if n not in res]
    print("internal gaps (unresolved):", missing_in)
    ok = True
    for name, spec in (("hotspots epitope 1", HOT1), ("hotspots epitope 2", HOT2), ("coldspots", COLD)):
        items = [x.strip() for x in spec.split(",")]
        absent = [x for x in items if int(x[1:]) not in res or x[0] != "A"]
        print(f"{name}: {len(items)} requested, {len(items) - len(absent)} present, absent: {absent or 'none'}")
        ok &= not absent
    print("VALIDATION:", "PASS" if ok and chains == ["A"] else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
