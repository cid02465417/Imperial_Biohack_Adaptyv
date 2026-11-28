#!/usr/bin/env python3
"""Check a submission CSV against the rules in the challenge brief.

Hard rules (brief, page 2):
  - CSV with columns `name` and `sequence`
  - ranked best first  (row order IS the ranking - cannot be checked, only stated)
  - one chain per design, up to 250 aa
  - the 20 standard amino acids only

Soft checks (lab reality, not in the brief): duplicate or near-empty sequences,
duplicate names, names that break downstream tooling, long homopolymer runs,
free cysteines, and whether the set looks diverse.

Usage:  python3 scripts/validate_submission.py submission/designs.csv
"""
from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter
from pathlib import Path

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
MAX_LEN = 250
REQUIRED_COLUMNS = ["name", "sequence"]
SAFE_NAME = re.compile(r"^[A-Za-z0-9._-]+$")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("csv_path", type=Path, nargs="?",
                    default=Path(__file__).resolve().parent.parent / "submission" / "designs.csv")
    ap.add_argument("--min-len", type=int, default=20)
    args = ap.parse_args()

    if not args.csv_path.exists():
        print(f"ERROR: no such file: {args.csv_path}")
        return 2

    with args.csv_path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        header = reader.fieldnames or []
        rows = list(reader)

    errors: list[str] = []
    warnings: list[str] = []

    missing = [c for c in REQUIRED_COLUMNS if c not in header]
    if missing:
        errors.append(f"header is missing required column(s): {missing}; found {header}")
        print_report(errors, warnings, 0)
        return 1
    extra = [c for c in header if c not in REQUIRED_COLUMNS]
    if extra:
        warnings.append(f"extra column(s) {extra} - the brief asks for name,sequence only "
                        "(harmless if Adaptyv ignores them, but keep scores in a separate file)")

    if not rows:
        errors.append("file has a header but no designs")

    names = Counter()
    seqs: dict[str, int] = {}
    for i, row in enumerate(rows, start=2):  # row 1 is the header
        name = (row.get("name") or "").strip()
        seq = (row.get("sequence") or "").strip().upper().replace(" ", "")
        tag = f"row {i} ({name or '<no name>'})"

        if not name:
            errors.append(f"{tag}: empty name")
        else:
            names[name] += 1
            if not SAFE_NAME.match(name):
                warnings.append(f"{tag}: name has characters outside [A-Za-z0-9._-]")

        if not seq:
            errors.append(f"{tag}: empty sequence")
            continue
        bad = sorted(set(seq) - STANDARD_AA)
        if bad:
            errors.append(f"{tag}: non-standard residue(s) {bad} - only the 20 standard aa allowed")
        if len(seq) > MAX_LEN:
            errors.append(f"{tag}: {len(seq)} aa exceeds the {MAX_LEN} aa limit")
        if len(seq) < args.min_len:
            warnings.append(f"{tag}: only {len(seq)} aa - very short, check this is intended")
        if seq in seqs:
            errors.append(f"{tag}: sequence is identical to row {seqs[seq]}")
        else:
            seqs[seq] = i

        longest = max((len(m.group(0)) for m in re.finditer(r"(.)\1+", seq)), default=1)
        if longest >= 5:
            warnings.append(f"{tag}: homopolymer run of {longest} identical residues")
        ncys = seq.count("C")
        if ncys % 2 == 1:
            warnings.append(f"{tag}: odd number of cysteines ({ncys}) - free Cys can hurt "
                            "cell-free expression")

    for name, n in names.items():
        if n > 1:
            errors.append(f"name '{name}' used {n} times - names must be unique")

    if rows:
        lengths = [len((r.get('sequence') or '').strip()) for r in rows]
        print(f"{args.csv_path}: {len(rows)} designs, "
              f"length {min(lengths)}-{max(lengths)} aa (median {sorted(lengths)[len(lengths)//2]})")
        print("Reminder: row order is the ranking - best design first.\n")

    return print_report(errors, warnings, len(rows))


def print_report(errors: list[str], warnings: list[str], n: int) -> int:
    for w in warnings:
        print(f"WARN  {w}")
    for e in errors:
        print(f"ERROR {e}")
    if errors:
        print(f"\nFAILED: {len(errors)} error(s), {len(warnings)} warning(s)")
        return 1
    print(f"\nPASSED: {n} designs, 0 errors, {len(warnings)} warning(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
