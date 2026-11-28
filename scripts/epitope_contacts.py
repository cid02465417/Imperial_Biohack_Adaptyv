#!/usr/bin/env python3
"""Find the scFv A5 epitope on Gc from PDB 5LJY.

Lists every chain in the structure, then reports Gc residues within a cutoff of
any heavy atom of the antibody chains. Those residues are the "safe" site named
in the brief, and the hotspot list you hand to BindCraft / RFdiffusion.

Usage:
  python3 scripts/epitope_contacts.py                      # auto: 5LJY, 4.5 A
  python3 scripts/epitope_contacts.py --cutoff 5.0
  python3 scripts/epitope_contacts.py --target A --binder H L
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_PDB = ROOT / "data" / "target" / "5LJY.pdb"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}


def parse_pdb(path: Path):
    """-> {chain: [(resseq, icode, resname, np.array(n_atoms, 3))]} , first model only."""
    chains: dict[str, dict] = {}
    order: dict[str, list] = {}
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        resname = line[17:20].strip()
        if resname not in AA3TO1:
            continue  # drop waters, glycans, ions
        element = line[76:78].strip() or line[12:16].strip()[0]
        if element == "H":
            continue
        altloc = line[16]
        if altloc not in (" ", "A"):
            continue
        chain = line[21]
        key = (line[22:26].strip(), line[26])
        xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        d = chains.setdefault(chain, {})
        if key not in d:
            d[key] = [resname, []]
            order.setdefault(chain, []).append(key)
        d[key][1].append(xyz)
    out = {}
    for chain, residues in chains.items():
        out[chain] = [
            (int(k[0]), k[1].strip(), residues[k][0], np.asarray(residues[k][1], float))
            for k in order[chain]
        ]
    return out


def uniprot_offset(target_residues) -> int | None:
    """Work out (UniProt number - PDB number) by finding the chain in P08668.

    5LJY/5LJZ number the Gc ectodomain from 1, so PDB 1 = UniProt 649 (offset 648).
    Checked rather than assumed, because getting this wrong silently moves every
    hotspot by 648 residues.
    """
    fasta = ROOT / "data" / "target" / "P08668.fasta"
    if not fasta.exists():
        return None
    full = "".join(l.strip() for l in fasta.read_text().splitlines() if not l.startswith(">"))
    probe = "".join(AA3TO1[r[2]] for r in target_residues[:30])
    i = full.find(probe)
    if i < 0 or full.find(probe, i + 1) >= 0:
        return None  # not found, or ambiguous
    return (i + 1) - target_residues[0][0]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    ap.add_argument("--cutoff", type=float, default=4.5, help="heavy-atom distance, A")
    ap.add_argument("--target", help="chain ID of Gc (default: longest chain)")
    ap.add_argument("--binder", nargs="*", help="chain IDs of scFv (default: all others)")
    ap.add_argument("--offset", type=int, default=None,
                    help="UniProt number - PDB number (default: work it out from P08668.fasta)")
    args = ap.parse_args()

    if not args.pdb.exists():
        print(f"missing {args.pdb} - run scripts/fetch_target.py first")
        return 1

    chains = parse_pdb(args.pdb)
    print(f"{args.pdb.name}: {len(chains)} protein chain(s)")
    for cid, res in sorted(chains.items()):
        seq = "".join(AA3TO1[r[2]] for r in res)
        print(f"  chain {cid}: {len(res):4d} residues  {res[0][0]}-{res[-1][0]}  {seq[:40]}...")

    target = args.target or max(chains, key=lambda c: len(chains[c]))
    binders = args.binder or [c for c in chains if c != target]
    print(f"\ntarget (Gc) = chain {target}; binder (scFv A5) = chain(s) {', '.join(binders)}")

    offset = args.offset if args.offset is not None else uniprot_offset(chains[target])
    if offset is None:
        print("WARNING: could not map PDB numbering onto UniProt P08668 - "
              "UniProt columns below are omitted. Pass --offset yourself.")
    else:
        print(f"numbering: UniProt P08668 number = PDB number + {offset} "
              f"(PDB {chains[target][0][0]}-{chains[target][-1][0]} = "
              f"UniProt {chains[target][0][0] + offset}-{chains[target][-1][0] + offset})")

    bxyz = np.concatenate([np.concatenate([r[3] for r in chains[b]]) for b in binders])
    hits = []
    for resseq, icode, resname, axyz in chains[target]:
        d = np.sqrt(((axyz[:, None, :] - bxyz[None, :, :]) ** 2).sum(-1)).min()
        if d <= args.cutoff:
            hits.append((resseq, icode, AA3TO1[resname], round(float(d), 2)))

    print(f"\nGc residues within {args.cutoff} A of the scFv ({len(hits)} residues):")
    print(f"  {'residue':<10} {'PDB':>5} {'UniProt':>8}   min dist")
    for resseq, icode, aa, d in hits:
        up = f"{resseq + offset}" if offset is not None else "-"
        print(f"  {aa + str(resseq) + icode:<10} {resseq:>5} {up:>8}   {d} A")

    print(f"\nhotspot string, PDB numbering (for tools reading {args.pdb.name}):")
    print("  " + ",".join(f"{target}{r[0]}" for r in hits))
    if offset is not None:
        print("hotspot string, UniProt numbering (for tools indexing the 649-1105 construct):")
        print("  " + ",".join(f"{target}{r[0] + offset}" for r in hits))
    print("ranges (PDB): " + ranges([r[0] for r in hits]))
    if offset is not None:
        print("ranges (UniProt): " + ranges([r[0] + offset for r in hits]))
    return 0


def ranges(nums: list[int], gap: int = 3) -> str:
    runs, start, prev = [], nums[0], nums[0]
    for n in nums[1:] + [None]:
        if n is None or n - prev > gap:
            runs.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = n
        prev = n if n is not None else prev
    return ", ".join(runs)


if __name__ == "__main__":
    raise SystemExit(main())
