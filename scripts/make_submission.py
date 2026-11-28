#!/usr/bin/env python3
"""Turn the scored design table into the submission CSV.

Reads designs/ranked.csv (our working table: any columns we like, one row per
design), sorts by the chosen score, drops duplicates and anything that breaks
the rules, and writes submission/designs.csv with exactly `name,sequence` in
rank order.

Keeping the two files apart means the scores we reason with never leak into the
file Adaptyv parses.

Usage:
  python3 scripts/make_submission.py                       # sort by ipsae, descending
  python3 scripts/make_submission.py --score-column pae --ascending
  python3 scripts/make_submission.py --keep-order          # trust the row order as-is
  python3 scripts/make_submission.py --limit 100
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
MAX_LEN = 250


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranked", type=Path, default=ROOT / "designs" / "ranked.csv")
    ap.add_argument("--out", type=Path, default=ROOT / "submission" / "designs.csv")
    ap.add_argument("--score-column", default="ipsae")
    ap.add_argument("--ascending", action="store_true", help="lower score is better")
    ap.add_argument("--keep-order", action="store_true", help="do not sort; file order is the rank")
    ap.add_argument("--limit", type=int, default=None, help="keep only the top N")
    args = ap.parse_args()

    if not args.ranked.exists():
        print(f"no such file: {args.ranked}\n"
              "Build it as you score designs - see designs/README.md for the columns.")
        return 2

    df = pd.read_csv(args.ranked)
    n0 = len(df)
    for col in ("name", "sequence"):
        if col not in df.columns:
            print(f"ERROR: {args.ranked} has no '{col}' column; found {list(df.columns)}")
            return 1

    df["name"] = df["name"].astype(str).str.strip()
    df["sequence"] = df["sequence"].astype(str).str.strip().str.upper().str.replace(r"\s+", "", regex=True)

    def drop(mask, why):
        nonlocal df
        n = int(mask.sum())
        if n:
            for nm in df.loc[mask, "name"].head(5):
                print(f"  dropped {nm}: {why}")
            if n > 5:
                print(f"  ... and {n - 5} more: {why}")
            df = df.loc[~mask].copy()

    drop(df["sequence"].str.len() == 0, "empty sequence")
    drop(df["sequence"].str.len() > MAX_LEN, f"longer than {MAX_LEN} aa")
    drop(df["sequence"].apply(lambda s: bool(set(s) - STANDARD_AA)), "non-standard residue")
    drop(df.duplicated("sequence", keep="first"), "duplicate sequence")
    drop(df.duplicated("name", keep="first"), "duplicate name")

    if not args.keep_order:
        if args.score_column not in df.columns:
            print(f"ERROR: no '{args.score_column}' column to sort by; found {list(df.columns)}.\n"
                  "Use --score-column or --keep-order.")
            return 1
        df = df.sort_values(args.score_column, ascending=args.ascending, kind="mergesort")
        print(f"sorted by {args.score_column} ({'ascending' if args.ascending else 'descending'})")
    else:
        print("kept the existing row order as the ranking")

    if args.limit:
        df = df.head(args.limit)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    df[["name", "sequence"]].to_csv(args.out, index=False)
    print(f"\nwrote {args.out}: {len(df)} designs (from {n0} rows)")
    print(f"rank 1 = {df.iloc[0]['name']}" if len(df) else "WARNING: file is empty")
    print(f"\nNow run: python3 scripts/validate_submission.py {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
