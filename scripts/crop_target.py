#!/usr/bin/env python3
"""Cut Gc down to the stretch around the scFv A5 epitope, so design/prediction
runs fit on a small GPU.

Writes a single-chain PDB containing one contiguous residue range of the target
chain. Contiguous on purpose: chopping a chain into pieces gives folding and
docking tools free ends that do not exist in the real protein.

The brief says to say in the pitch if you cropped - docs/site-rationale.md has
the slot for it, and this script prints the exact range to paste there.

Usage:
  python3 scripts/crop_target.py                           # epitope +/- 40 aa
  python3 scripts/crop_target.py --start 40 --end 275      # explicit, PDB numbering
  python3 scripts/crop_target.py --pdb data/target/5LJZ.pdb --out data/target/Gc_crop_apo.pdb
"""
from __future__ import annotations

import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# scFv A5 epitope, PDB numbering of 5LJY chain A (= UniProt - 648).
EPITOPE_PDB = (78, 235)
MARGIN = 40


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=ROOT / "data" / "target" / "5LJY.pdb")
    ap.add_argument("--chain", default="A", help="target chain to keep")
    ap.add_argument("--start", type=int, default=None, help="first residue, PDB numbering")
    ap.add_argument("--end", type=int, default=None, help="last residue, PDB numbering")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "target" / "Gc_crop.pdb")
    ap.add_argument("--offset", type=int, default=648, help="UniProt number - PDB number")
    args = ap.parse_args()

    if not args.pdb.exists():
        print(f"missing {args.pdb} - run scripts/fetch_target.py first")
        return 1

    start = args.start if args.start is not None else EPITOPE_PDB[0] - MARGIN
    end = args.end if args.end is not None else EPITOPE_PDB[1] + MARGIN

    kept, seen = [], []
    for line in args.pdb.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[21] != args.chain:
            continue
        if line[17:20].strip() == "HOH":
            continue
        resi = int(line[22:26])
        if start <= resi <= end:
            kept.append(line)
            if not seen or seen[-1] != resi:
                seen.append(resi)

    if not kept:
        print(f"nothing kept - is chain {args.chain} right, and {start}-{end} in range?")
        return 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(
        f"REMARK   Gc crop from {args.pdb.name} chain {args.chain}, "
        f"PDB residues {seen[0]}-{seen[-1]} "
        f"(UniProt P08668 {seen[0] + args.offset}-{seen[-1] + args.offset})\n"
        + "\n".join(kept) + "\nTER\nEND\n"
    )
    print(f"wrote {args.out}")
    print(f"  {len(seen)} residues modelled in range {start}-{end} (PDB numbering)")
    print(f"  PDB     {seen[0]}-{seen[-1]}")
    print(f"  UniProt {seen[0] + args.offset}-{seen[-1] + args.offset}")
    print("\nFor the pitch: \"target cropped to UniProt "
          f"{seen[0] + args.offset}-{seen[-1] + args.offset} of Gc "
          f"({len(seen)} of 457 residues), the contiguous stretch carrying the scFv A5 "
          "epitope, to fit design and prediction on one GPU.\"")
    print("\nSanity check before you trust it: open the crop next to the full chain and "
          "confirm the epitope face is intact and you have not exposed a big new hydrophobic "
          "surface that designs will stick to instead.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
