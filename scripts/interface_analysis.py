#!/usr/bin/env python3
"""Physical characterisation of the scFv A5 interface on Gc.

`epitope_contacts.py` answers "which residues touch?". This answers "which
residues matter, and what shape is the site?" - the quantities that actually
constrain a design:

  * buried surface area (dSASA) on complex formation, total and per residue.
    dSASA is the single best geometric predictor of whether a site can be
    bound at all, and per-residue dSASA is a better hotspot criterion than
    minimum distance - a residue can be 3 A away and bury almost nothing.
  * the epitope's spatial extent, and whether it is one patch or several.
    A ~55-residue miniprotein presents a binding face roughly 20-25 A across;
    if the epitope spans more than that, a design must choose a sub-patch.
  * charge and hydrophobicity, which set the complementary composition of the
    binder.
  * N-X-S/T glycosylation sequons across the whole construct - including the
    parts absent from the crystal, which are exactly the ones a structure-only
    analysis would miss.

SASA by Shrake-Rupley with a golden-spiral sphere (200 points, 1.4 A probe) and
a uniform 1.70 A heavy-atom radius. The uniform radius makes absolute areas
approximate (~5-10%); relative per-residue ranking, which is what we use, is
robust to it.

Usage:  python3 scripts/interface_analysis.py
        python3 scripts/interface_analysis.py --points 500   # finer, slower
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))  # so `python3 -I` finds the sibling
from epitope_contacts import AA3TO1, parse_pdb  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OFFSET = 648  # UniProt = PDB + 648
HYDROPHOBIC = set("AVLIMFWYC")


def sphere(n: int) -> np.ndarray:
    i = np.arange(n, dtype=float) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    theta = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(theta) * np.sin(phi), np.sin(theta) * np.sin(phi), np.cos(phi)]


def flatten(residues):
    xyz, owner = [], []
    for j, (_, _, _, atoms) in enumerate(residues):
        for p in atoms:
            xyz.append(p)
            owner.append(j)
    return np.asarray(xyz), np.asarray(owner)


def sasa(xyz, context=None, n=200, probe=1.4, radius=1.70):
    """Per-atom SASA of `xyz`, occluded by itself plus optional `context`."""
    sph = sphere(n)
    env = xyz if context is None else np.vstack([xyz, context])
    R = radius + probe
    out = np.zeros(len(xyz))
    for k in range(len(xyz)):
        d = np.linalg.norm(env - xyz[k], axis=-1)
        nb = np.where((d < 2 * R) & (d > 1e-6))[0]
        acc = np.ones(n, bool)
        if len(nb):
            pts = xyz[k] + R * sph
            acc = ~(np.linalg.norm(pts[:, None] - env[nb][None, :], axis=-1) < R).any(1)
        out[k] = 4 * np.pi * R ** 2 * acc.mean()
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", type=Path, default=ROOT / "data" / "target" / "5LJY.pdb")
    ap.add_argument("--target", default="A")
    ap.add_argument("--points", type=int, default=200)
    ap.add_argument("--min-dsasa", type=float, default=1.0,
                    help="report residues burying at least this much, A^2")
    args = ap.parse_args()

    if not args.pdb.exists():
        print(f"missing {args.pdb} - run scripts/fetch_target.py first")
        return 1

    chains = parse_pdb(args.pdb)
    tgt = chains[args.target]
    binder = [c for c in chains if c != args.target]
    xt, owner = flatten(tgt)
    xb = np.vstack([flatten(chains[c])[0] for c in binder])

    free = sasa(xt, n=args.points)
    bound = sasa(xt, xb, n=args.points)
    delta = free - bound

    buried = {}
    for j, (resi, _, resn, _) in enumerate(tgt):
        v = float(delta[owner == j].sum())
        if v >= args.min_dsasa:
            buried[resi] = (AA3TO1[resn], v)

    total = sum(v for _, v in buried.values())
    print(f"=== Interface: chain {args.target} vs {'+'.join(binder)} in {args.pdb.name} ===\n")
    print(f"buried surface area on the target side: {total:.0f} A^2")
    print("  reference: antibody-antigen interfaces typically bury 600-900 A^2 per side;")
    print("  de novo miniprotein binders that work usually bury 700-1000 A^2.\n")

    print(f"{'residue':<9}{'UniProt':>8}{'dSASA':>9}  {'':<20}")
    for resi, (aa, v) in sorted(buried.items(), key=lambda x: -x[1][1]):
        bar = "#" * int(v / 5)
        print(f"{aa + str(resi):<9}{resi + OFFSET:>8}{v:>9.0f}  {bar}")

    top = sorted(buried, key=lambda r: -buried[r][1])[:6]
    print(f"\ntop-6 hotspots by buried area (use these, not the closest-contact list):")
    print("  PDB:     " + ",".join(f"{args.target}{r}" for r in sorted(top)))
    print("  UniProt: " + ",".join(f"{args.target}{r + OFFSET}" for r in sorted(top)))

    # --- shape ---
    epi = set(buried)
    pts = np.vstack([a for (r, _, _, a) in tgt if r in epi])
    c = pts.mean(0)
    span = float(np.linalg.norm(pts[:, None] - pts[None, :], axis=-1).max())
    rg = float(np.sqrt(((pts - c) ** 2).sum(1).mean()))
    print(f"\nepitope shape: {len(epi)} residues, Rg {rg:.1f} A, max span {span:.1f} A")
    if span > 28:
        print(f"  {span:.0f} A is wider than one miniprotein face (~20-25 A).")
        print("  A single small binder cannot cover all of it - pick a sub-patch deliberately.")

    # --- where should a binder of a given size sit? ---
    # Scan a sphere over every epitope residue centre and sum the buried area it
    # captures. This answers the real design question directly, instead of
    # clustering, which chains across a continuous surface and tells you nothing.
    cents = {r: np.vstack([a for (rr, _, _, a) in tgt if rr == r]).mean(0) for r in sorted(epi)}
    print("\nbest sub-patch for a binder of each size "
          "(sphere scan over epitope residue centres):")
    print(f"  {'binder face':<14}{'captures':>10}{'of total':>10}   centred on")
    for face in (16.0, 22.0, 28.0, 43.0):
        best = max(
            cents,
            key=lambda ctr: sum(
                buried[r][1] for r in cents
                if np.linalg.norm(cents[r] - cents[ctr]) <= face / 2
            ),
        )
        within = [r for r in cents if np.linalg.norm(cents[r] - cents[best]) <= face / 2]
        area = sum(buried[r][1] for r in within)
        aas = [buried[r][0] for r in within]
        net = sum(a in "KR" for a in aas) - sum(a in "DE" for a in aas)
        label = {16.0: "peptide ~16A", 22.0: "mini ~22A",
                 28.0: "VHH/scFv ~28A", 43.0: "whole site"}[face]
        print(f"  {label:<14}{area:>9.0f}A{area / total:>9.0%}   "
              f"{buried[best][0]}{best + OFFSET}  ({len(within)} res, net {net:+d})")
        print(f"                {' '.join(f'{buried[r][0]}{r + OFFSET}' for r in sorted(within))}")

    aas = [v[0] for v in buried.values()]
    nb, na = sum(a in "KR" for a in aas), sum(a in "DE" for a in aas)
    print(f"\ncomposition: hydrophobic fraction "
          f"{sum(a in HYDROPHOBIC for a in aas) / len(aas):.2f} (typical surface ~0.30), "
          f"{nb} basic / {na} acidic, net {nb - na:+d}")
    print(f"  -> a complementary binder should run net "
          f"{'acidic' if nb > na else 'basic'} across its interface face.")

    # --- glycans, over the whole construct, not just the crystal ---
    fa = ROOT / "data" / "target" / "Gc_ectodomain_649_1105.fasta"
    if fa.exists():
        seq = "".join(l.strip() for l in fa.read_text().splitlines() if not l.startswith(">"))
        modelled = {r + OFFSET for r, _, _, _ in tgt}
        print(f"\nN-linked glycosylation sequons (N-X-S/T, X != P) across all {len(seq)} residues:")
        found = False
        for i in range(len(seq) - 2):
            if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in "ST":
                found = True
                up = 649 + i
                where = ""
                if up in modelled:
                    p = np.vstack([a for (r, _, _, a) in tgt if r + OFFSET == up]).mean(0)
                    d = float(np.linalg.norm(p - c))
                    where = (f"{d:.0f} A from the epitope centre"
                             + ("  <-- COULD OCCLUDE" if d < 25 else ""))
                else:
                    where = "not resolved in the crystal - position unknown"
                print(f"  N{up} ({seq[i:i + 3]})  {where}")
        if not found:
            print("  none")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
