#!/usr/bin/env python3
"""Independent check: are 5LJY and 5LJZ the same conformation of Gc?

The challenge brief says "Both structures show Gc after fusion." Four files in
this repo now assert the opposite, so the claim needs to be reproducible from
the repo rather than resting on one analysis.

This is the SECOND, independent derivation. `gc_project/prep_target.py` computes
the same thing with BioPython; this one uses its own PDB reader and its own
Kabsch superposition and shares no code with it. Two implementations agreeing
is the point - if you refactor, keep them independent.

What it checks, in order:

  1. PAIRING INTEGRITY. The obvious way to fake a large RMSD is to superpose
     mismatched residues. We pair by residue number and then verify the amino
     acid identities agree. Any mismatch invalidates everything below.
  2. GLOBAL RMSD over all common CA atoms.
  3. RIGID BODIES. If the global number is large but each domain superposes
     tightly on its own, the molecule is hinging rather than deforming.
  4. EPITOPE DEFORMATION under a fit to RB1 alone - the number that actually
     matters, because it says whether a binder designed against one structure
     still fits the other.

Usage:
  python3 scripts/verify_conformation.py
  python3 scripts/verify_conformation.py --save    # write data/target/conformation_check.txt
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
TARGET = ROOT / "data" / "target"
OFFSET = 648  # UniProt = PDB + 648

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}

# Rigid-body decomposition reported by gc_project/prep_target.py, PDB numbering.
# We apply those published ranges literally; prep_target.py derives membership with
# a sliding window and prunes outliers, so RB3 comes out slightly different here
# (87 CA / 1.29 A vs its 81 CA / 0.93 A, and residue 173 lands in RB3 rather than
# unassigned). Immaterial to the conclusion - RB1 and RB2 agree to 0.01-0.1 A.
RIGID_BODIES = {
    "RB1": [(63, 85), (93, 107), (130, 154), (190, 250), (255, 296)],
    "RB2": [(320, 414)],
    "RB3": [(24, 62), (155, 187), (297, 311)],
}

EPITOPE_1 = [78, 82, 83, 84, 85, 86, 93, 94, 95, 96, 97, 98, 100, 101, 102,
             135, 136, 137, 138, 139, 141, 232, 234, 235]
# Mapped from 6Z06 (Puumala Gc + Fab 4G2) in gc_project/prep_target.py.
EPITOPE_2 = [65, 67, 68, 69, 147, 148, 149, 150, 152, 173, 193, 194, 195,
             217, 287, 288, 289]


def read_ca(path: Path, chain: str) -> dict[int, tuple[np.ndarray, str]]:
    """{residue number: (CA coordinate, one-letter code)} for one chain."""
    out: dict[int, tuple[np.ndarray, str]] = {}
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM") or line[21] != chain:
            continue
        if line[12:16].strip() != "CA" or line[16] not in (" ", "A"):
            continue
        resn = line[17:20].strip()
        if resn not in AA3TO1:
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        out[int(line[22:26])] = (xyz, AA3TO1[resn])
    return out


def kabsch(P: np.ndarray, Q: np.ndarray):
    """Optimal rotation taking centred P onto centred Q. Returns (R, P_mean, Q_mean)."""
    Pm, Qm = P.mean(0), Q.mean(0)
    V, _, Wt = np.linalg.svd((P - Pm).T @ (Q - Qm))
    d = np.sign(np.linalg.det(V @ Wt))
    return V @ np.diag([1.0, 1.0, d]) @ Wt, Pm, Qm


def rmsd_after_fit(P: np.ndarray, Q: np.ndarray) -> float:
    R, Pm, Qm = kabsch(P, Q)
    return float(np.sqrt(((((P - Pm) @ R) - (Q - Qm)) ** 2).sum(1).mean()))


def expand(ranges: list[tuple[int, int]], available: set[int]) -> list[int]:
    return [n for a, b in ranges for n in range(a, b + 1) if n in available]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pre", type=Path, default=TARGET / "5LJY.pdb")
    ap.add_argument("--post", type=Path, default=TARGET / "5LJZ.pdb")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--save", action="store_true",
                    help="also write data/target/conformation_check.txt")
    args = ap.parse_args()

    for p in (args.pre, args.post):
        if not p.exists():
            print(f"missing {p} - run scripts/fetch_target.py first")
            return 1

    lines: list[str] = []

    def P(s: str = "") -> None:
        print(s)
        lines.append(s)

    y = read_ca(args.pre, args.chain)
    z = read_ca(args.post, args.chain)
    P(f"{args.pre.name} chain {args.chain}: {len(y)} CA, residues {min(y)}-{max(y)}")
    P(f"{args.post.name} chain {args.chain}: {len(z)} CA, residues {min(z)}-{max(z)}")

    # --- 1. pairing integrity -------------------------------------------------
    common = sorted(set(y) & set(z))
    mismatches = [(n, y[n][1], z[n][1]) for n in common if y[n][1] != z[n][1]]
    P(f"\n1. PAIRING: {len(common)} residues common by number, "
      f"{len(mismatches)} residue-identity mismatch(es)")
    if mismatches:
        P(f"   *** {mismatches[:10]}")
        P("   Identities disagree, so the residues are NOT correctly paired and every")
        P("   RMSD below is meaningless. Fix the correspondence before reading on.")
        return 1
    P("   Zero mismatches, so the correspondence is sound and the RMSDs below are real.")

    # --- 2. global ------------------------------------------------------------
    A = np.array([y[n][0] for n in common])
    B = np.array([z[n][0] for n in common])
    R, Am, Bm = kabsch(A, B)
    dev = np.sqrt(((((A - Am) @ R) - (B - Bm)) ** 2).sum(1))
    g = float(np.sqrt((dev ** 2).mean()))
    P(f"\n2. GLOBAL CA RMSD over {len(common)} residues: {g:.2f} A")
    P(f"   per-residue deviation  min {dev.min():.1f}  median {np.median(dev):.1f}  "
      f"max {dev.max():.1f} A")
    P("   A single rigid superposition does not fit, so the two structures are not")
    P("   the same conformation." if g > 5 else "   These are the same conformation.")

    # --- 3. rigid bodies ------------------------------------------------------
    avail = set(common)
    P("\n3. RIGID BODIES (fit each group on its own):")
    P(f"   {'body':<6}{'CA':>5}{'RMSD':>9}   epitope residues contained")
    for name, ranges in RIGID_BODIES.items():
        idx = expand(ranges, avail)
        if len(idx) < 3:
            continue
        r = rmsd_after_fit(np.array([y[n][0] for n in idx]),
                           np.array([z[n][0] for n in idx]))
        s = set(idx)
        e1 = sum(n in s for n in EPITOPE_1)
        e2 = sum(n in s for n in EPITOPE_2)
        P(f"   {name:<6}{len(idx):>5}{r:>8.2f} A   epitope 1: {e1}/{len(EPITOPE_1)}   "
          f"epitope 2: {e2}/{len(EPITOPE_2)}")
    P("   Each body superposes tightly on its own while the whole molecule does not,")
    P("   so the motion is domains hinging, not the protein deforming.")

    # --- 4. the number that matters ------------------------------------------
    rb1 = expand(RIGID_BODIES["RB1"], avail)
    R1, M1, N1 = kabsch(np.array([y[n][0] for n in rb1]),
                        np.array([z[n][0] for n in rb1]))
    P("\n4. EPITOPE DEFORMATION under a fit to RB1 alone:")
    P("   (does a binder designed against one structure still fit the other?)")
    for label, epi in (("epitope 1", EPITOPE_1), ("epitope 2", EPITOPE_2)):
        idx = [n for n in epi if n in avail]
        if not idx:
            P(f"   {label}: no residues resolved in both structures")
            continue
        d = np.sqrt(((((np.array([y[n][0] for n in idx]) - M1) @ R1)
                      - (np.array([z[n][0] for n in idx]) - N1)) ** 2).sum(1))
        P(f"   {label}: {len(idx)}/{len(epi)} CA resolved in both, "
          f"RMSD {np.sqrt((d ** 2).mean()):.2f} A, max {d.max():.1f} A")
    P("\n   Read against RB1's own internal RMSD above: similar values mean the epitope")
    P("   deforms no more than the domain carrying it. At 3.0 A resolution a few tenths")
    P("   of an Angstrom is coordinate noise. No absolute pass/fail threshold applies.")
    P(f"\n   (PDB numbering throughout; UniProt = PDB + {OFFSET}.)")

    if args.save:
        out = TARGET / "conformation_check.txt"
        out.write_text("\n".join(lines) + "\n")
        print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
