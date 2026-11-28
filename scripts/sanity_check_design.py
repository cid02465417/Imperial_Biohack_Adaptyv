#!/usr/bin/env python3
"""Step-4 sanity gate: does a design physically contact the epitope hotspots?

  python3 -I scripts/sanity_check_design.py DESIGN.cif --binder B \
      --hotspots e1 [--confidence confidence_*.json] [--min-iptm 0.5]

Pass = at least --min-contacts hotspot residues have a binder heavy atom within
--cutoff A AND (if a confidence file is given) i_pTM >= --min-iptm.

Residues are matched on auth_seq_id of the target chain (PDB numbering). If a
tool renumbers the target chain in its output CIF, the check reports it - it
compares the residue names it finds against the 5LJY identities and refuses to
pass when they disagree, rather than silently measuring the wrong residues.

POSITIVE CONTROL (known to pass - the scFv A5 on Gc):
  python3 -I scripts/sanity_check_design.py data/target/5LJY.cif --binder H,L --hotspots e1
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

HOTSPOTS = {
    "e1": {85: "PHE", 94: "TYR", 95: "GLU", 97: "PRO", 100: "THR", 102: "LYS",
           137: "ASP", 139: "LEU"},
    "e2": {65: "GLY", 67: "ASP", 68: "VAL", 69: "HIS", 147: "LYS", 148: "ILE",
           150: "THR", 152: "ARG", 193: "SER", 194: "GLN", 195: "GLY"},
}


def read_atoms(path: Path):
    """[(chain, auth_seq_id, comp, xyz)] for ATOM rows, first model only."""
    cols: list[str] = []
    atoms = []
    model = None
    for line in path.read_text().splitlines():
        if line.startswith("_atom_site."):
            cols.append(line.split(".", 1)[1].strip())
        elif cols and line.startswith(("ATOM", "HETATM")):
            r = dict(zip(cols, line.split()))
            m = r.get("pdbx_PDB_model_num", "1")
            model = model or m
            if m != model or r["group_PDB"] != "ATOM":
                continue
            if r.get("type_symbol") == "H":
                continue
            atoms.append((r["auth_asym_id"], int(r["auth_seq_id"]), r["label_comp_id"],
                          (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))))
    return atoms


def iptm_from(path: Path) -> float | None:
    d = json.loads(path.read_text())
    for k in ("iptm", "protein_iptm", "design_iptm", "i_ptm"):
        if k in d:
            return float(d[k])
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cif", type=Path)
    ap.add_argument("--binder", required=True, help="binder chain id(s), comma-separated")
    ap.add_argument("--target", default="A")
    ap.add_argument("--hotspots", choices=list(HOTSPOTS), default="e1")
    ap.add_argument("--confidence", type=Path, help="Boltz/BoltzGen confidence JSON")
    ap.add_argument("--cutoff", type=float, default=4.5)
    ap.add_argument("--min-contacts", type=int, default=1)
    ap.add_argument("--min-iptm", type=float, default=0.5)
    a = ap.parse_args()

    want = HOTSPOTS[a.hotspots]
    binder = set(a.binder.split(","))
    atoms = read_atoms(a.cif)

    tgt = {(r, c) for ch, r, c, _ in atoms if ch == a.target}
    names = dict(tgt)
    wrong = {r: (want[r], names.get(r)) for r in want if names.get(r) != want[r]}
    if wrong:
        print(f"FAIL: target chain {a.target} residue identities disagree with 5LJY "
              f"(auth number: expected, found) {wrong}\n"
              "      numbering in this CIF is shifted or the chain id is wrong.")
        return 2

    bat = [x for x in atoms if x[0] in binder]
    if not bat:
        print(f"FAIL: no atoms for binder chain(s) {sorted(binder)}")
        return 2

    c2 = a.cutoff ** 2
    mind: dict[int, float] = defaultdict(lambda: 1e9)
    for ch, r, c, p in atoms:
        if ch != a.target or r not in want:
            continue
        for _, _, _, q in bat:
            d2 = sum((p[i] - q[i]) ** 2 for i in range(3))
            if d2 < mind[r]:
                mind[r] = d2

    contacted = sorted(r for r in want if mind[r] <= c2)
    print(f"{a.cif.name}: binder {sorted(binder)} vs {a.hotspots} hotspots "
          f"(heavy atoms <= {a.cutoff} A)")
    for r in want:
        d = mind[r] ** 0.5 if mind[r] < 1e8 else float("inf")
        print(f"  A{r:<4d}{want[r].title():4s} {d:6.2f} A  {'CONTACT' if r in contacted else ''}")
    ok = len(contacted) >= a.min_contacts
    print(f"contacted {len(contacted)}/{len(want)} hotspots (need >= {a.min_contacts})")

    if a.confidence:
        ip = iptm_from(a.confidence)
        if ip is None:
            print(f"i_pTM: no iptm key in {a.confidence.name}")
            ok = False
        else:
            print(f"i_pTM = {ip:.3f} (need >= {a.min_iptm})")
            ok = ok and ip >= a.min_iptm
    else:
        print("i_pTM: not checked (no --confidence given) - gate is incomplete")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
