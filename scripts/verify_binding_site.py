#!/usr/bin/env python3
"""Confirm BoltzGen resolved our binding site to the residues we actually meant.

WHY THIS EXISTS

`boltzgen check` exiting 0 only means the YAML is well formed. It does not tell
you that `binding: 82..86` landed on PDB residues 82-86. That mapping is the
one this project keeps getting burned by, and BoltzGen resolves it as

    array_position = chain_start + N - 1

over the chain's FULL residue array, unresolved residues included. 5LJZ chain A
is unresolved at 1-5, and BoltzGen prints "Removing leading unresolved:
SER,GLU,THR,PRO,LEU" while parsing it - proof that those five residues are
present in the array and that index N is therefore construct/PDB numbering,
with no 5-residue shift. This script checks that empirically instead of
trusting the reading.

HOW

`boltzgen check --output` writes an annotated mmCIF whose B-factor column is

    100 * is_designed  +  80 * binding_type        (UNSPECIFIED 0, BINDING 1, NOT_BINDING 2)

so a target residue carrying the BINDING restraint has B == 80, and one we
excluded via `not_binding: "all"` has B == 160. We read the residues at B == 80
and compare them - number AND amino-acid identity - against the epitope.

Run after `scripts/run_boltzgen_modal.sh check`:

    python3 -I scripts/verify_binding_site.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VIZ = ROOT / "designs" / "spec_viz"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}

BINDING_BFACTOR = 80.0

# What each spec is supposed to restrain, in PDB / construct numbering, with
# the residue identity we verified against 5LJZ. UniProt = these + 648.
EXPECTED = {
    "ep1_mini": {
        82: "K", 83: "T", 84: "S", 85: "F", 86: "H",
        93: "K", 94: "Y", 95: "E", 96: "Y", 97: "P", 98: "W", 99: "H", 100: "T",
        135: "Y",
    },
    "ep2_mini": {
        65: "G", 67: "D", 68: "V", 69: "H",
        147: "K", 148: "I", 149: "I", 150: "T", 152: "R",
        194: "Q", 287: "T", 288: "D", 289: "E",
    },
    "ep1_nb": {
        78: "R", 82: "K", 83: "T", 84: "S", 85: "F", 86: "H",
        93: "K", 94: "Y", 95: "E", 96: "Y", 97: "P", 98: "W", 99: "H",
        100: "T", 101: "A", 102: "K",
        135: "Y", 136: "L", 137: "D", 138: "Q", 139: "L", 140: "K", 141: "P",
        232: "D", 233: "K", 234: "G", 235: "F",
    },
    "ep2_nb": {
        65: "G", 67: "D", 68: "V", 69: "H",
        147: "K", 148: "I", 149: "I", 150: "T", 152: "R",
        173: "N", 193: "S", 194: "Q", 195: "G", 217: "S",
        287: "T", 288: "D", 289: "E",
    },
}


def read_atoms(path: Path) -> list[dict]:
    cols: list[str] = []
    rows: list[dict] = []
    inloop = False
    with path.open() as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                cols.append(line.strip().split(".", 1)[1])
                inloop = True
                continue
            if inloop:
                if line.startswith("#"):
                    break
                if line.startswith("_"):
                    continue
                f = line.split()
                if len(f) >= len(cols):
                    rows.append(dict(zip(cols, f)))
    return rows


def binding_residues(path: Path) -> dict[tuple[str, int], str]:
    """(chain, auth_seq_id) -> one-letter code, for residues restrained BINDING."""
    out: dict[tuple[str, int], str] = {}
    for r in read_atoms(path):
        if r.get("group_PDB") != "ATOM":
            continue
        comp = r.get("label_comp_id", "")
        if comp not in AA3TO1:
            continue
        try:
            b = float(r.get("B_iso_or_equiv", "0"))
        except ValueError:
            continue
        if abs(b - BINDING_BFACTOR) > 1e-6:
            continue
        chain = r.get("auth_asym_id") or r.get("label_asym_id")
        try:
            num = int(r.get("auth_seq_id"))
        except (TypeError, ValueError):
            continue
        out[(chain, num)] = AA3TO1[comp]
    return out


def main() -> int:
    if not VIZ.is_dir():
        print(f"no {VIZ} - run `scripts/run_boltzgen_modal.sh check` first")
        return 1

    all_ok = True
    for name, expected in EXPECTED.items():
        path = VIZ / f"{name}.cif"
        print(f"\n=== {name} ===")
        if not path.exists():
            print(f"  MISSING {path}")
            all_ok = False
            continue

        found = binding_residues(path)
        if not found:
            print("  FAIL: no residue carries the BINDING restraint (B-factor 80).")
            print("        The binding spec did not reach the target chain.")
            all_ok = False
            continue

        chains = {c for c, _ in found}
        if len(chains) != 1:
            print(f"  WARNING: binding residues span several chains: {sorted(chains)}")
        chain = sorted(chains)[0]
        got = {n: aa for (c, n), aa in found.items() if c == chain}

        missing = sorted(set(expected) - set(got))
        extra = sorted(set(got) - set(expected))
        wrong = sorted(n for n in set(expected) & set(got) if expected[n] != got[n])

        print(f"  chain {chain}: {len(got)} residues restrained BINDING")
        print("  got:      " + ",".join(f"{got[n]}{n}" for n in sorted(got)))

        if missing:
            print(f"  FAIL missing:   {missing}")
        if extra:
            print(f"  FAIL unexpected:{extra}")
        if wrong:
            for n in wrong:
                print(f"  FAIL identity:  residue {n} is {got[n]}, expected {expected[n]}"
                      f"  <-- NUMBERING IS SHIFTED")
        if not (missing or extra or wrong):
            offs = sorted(expected)
            print(f"  PASS: exactly the intended {len(expected)} residues, "
                  f"identities all match ({offs[0]}..{offs[-1]} PDB = "
                  f"{offs[0] + 648}..{offs[-1] + 648} UniProt)")
        else:
            all_ok = False

    print("\n" + "=" * 60)
    print("ALL SPECS VERIFIED" if all_ok else "VERIFICATION FAILED - do not start a GPU run")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
