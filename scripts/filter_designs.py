#!/usr/bin/env python3
"""Cheap sequence-level triage of BoltzGen output, before paying to score it.

WHY

Scoring dominates the budget: each design becomes a ~590-residue Boltz-2
complex prediction, so scoring N designs costs roughly 3x generating them.
Every design removed here is money not spent, and the filters below are all
things a structure prediction would not have rescued anyway.

We skip BoltzGen's own `filtering` step (it needs the folding/analysis steps we
deliberately do not run), so these checks stand in for its cheap half. They are
sequence-only and deliberately conservative: the aim is to drop designs that
are obviously unusable, not to guess which ones bind. Ranking is ipSAE's job.

WHAT IS REJECTED, and why each one matters for Adaptyv's assay

  hard rules (the submission is invalid otherwise)
    - non-standard residues, length > 250, empty sequence

  expression and handling liabilities - the FIRST gate is cell-free expression,
  and a design that does not express never gets a binding measurement at all
    - free cysteine in a miniprotein: no framework to pair with, so it invites
      scrambling and disulfide-linked dimers. Nanobodies are exempt: their two
      framework cysteines are the canonical C22-C96 pair and are expected.
    - odd cysteine count in a nanobody: an unpaired cysteine on top of the
      canonical pair.
    - hydrophobic fraction above --max-hydrophobic: aggregation and poor
      solubility. The 20-design probe threw up designs at 0.67 and 0.75.
    - a single amino acid above --max-single-aa of the sequence, or a
      homopolymer run of --max-run or more: low-complexity junk, and the kind
      of composition outlier BoltzGen's own `filter_biased` removes.

  duplicates
    - exact duplicate sequences, keeping the first occurrence.

Nothing here looks at the target, so it cannot bias the eventual ranking toward
either epitope.

Usage
    python3 -I scripts/filter_designs.py designs/run_*.csv -o designs/filtered.csv
    python3 -I scripts/filter_designs.py designs/run_*.csv -o designs/filtered.csv \
        --per-site 50 --max-hydrophobic 0.5
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
HYDROPHOBIC = set("AVLIMFWYC")
MAX_LEN = 250
COLS = ["name", "sequence", "length", "source", "chain", "site", "method"]


def longest_run(seq: str) -> int:
    best = run = 1
    for a, b in zip(seq, seq[1:]):
        run = run + 1 if a == b else 1
        best = max(best, run)
    return best if seq else 0


def is_nanobody(row: dict) -> bool:
    """A nanobody track, by its site label - set by the Modal run name."""
    return "nb" in (row.get("site") or "").lower()


def judge(row: dict, args) -> str | None:
    """Return a rejection reason, or None to keep."""
    seq = (row.get("sequence") or "").strip().upper()
    if not seq:
        return "empty sequence"
    bad = sorted(set(seq) - STANDARD_AA)
    if bad:
        return f"non-standard residue(s) {''.join(bad)}"
    if len(seq) > MAX_LEN:
        return f"length {len(seq)} > {MAX_LEN}"
    if len(seq) < args.min_length:
        return f"length {len(seq)} < {args.min_length}"

    cys = seq.count("C")
    if is_nanobody(row):
        if cys % 2:
            return f"odd cysteine count ({cys}) - unpaired cysteine"
    elif cys:
        return f"{cys} free cysteine(s) in a miniprotein"

    hyd = sum(seq.count(c) for c in HYDROPHOBIC) / len(seq)
    if hyd > args.max_hydrophobic:
        return f"hydrophobic fraction {hyd:.2f} > {args.max_hydrophobic}"

    aa, n = Counter(seq).most_common(1)[0]
    if n / len(seq) > args.max_single_aa:
        return f"{aa} is {n / len(seq):.0%} of the sequence"

    run = longest_run(seq)
    if run >= args.max_run:
        return f"homopolymer run of {run}"
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("inputs", nargs="+", type=Path, help="generated CSV(s)")
    ap.add_argument("-o", "--out", type=Path, default=Path("designs/filtered.csv"))
    ap.add_argument("--max-hydrophobic", type=float, default=0.55)
    ap.add_argument("--max-single-aa", type=float, default=0.25)
    ap.add_argument("--max-run", type=int, default=5)
    ap.add_argument("--min-length", type=int, default=30)
    ap.add_argument("--per-site", type=int, default=0,
                    help="keep at most N per site, so one track cannot crowd out "
                         "another before scoring (0 = no cap)")
    args = ap.parse_args()

    rows: list[dict] = []
    for p in args.inputs:
        if not p.exists():
            print(f"missing {p}", file=sys.stderr)
            return 2
        with p.open(newline="") as fh:
            rows.extend(csv.DictReader(fh))
    if not rows:
        print("no rows read", file=sys.stderr)
        return 2

    kept: list[dict] = []
    seen: set[str] = set()
    reasons: Counter = Counter()
    per_site: Counter = Counter()

    for r in rows:
        seq = (r.get("sequence") or "").strip().upper()
        if seq in seen:
            reasons["duplicate sequence"] += 1
            continue
        why = judge(r, args)
        if why:
            reasons[why.split(" (")[0].split(" - ")[0]] += 1
            continue
        site = r.get("site") or "?"
        if args.per_site and per_site[site] >= args.per_site:
            reasons[f"over --per-site cap ({site})"] += 1
            continue
        seen.add(seq)
        per_site[site] += 1
        r["sequence"] = seq
        r["length"] = str(len(seq))
        kept.append(r)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLS, extrasaction="ignore")
        w.writeheader()
        w.writerows(kept)

    print(f"read {len(rows)} designs from {len(args.inputs)} file(s)")
    print(f"kept {len(kept)} -> {args.out}\n")
    if reasons:
        print("rejected:")
        for why, n in reasons.most_common():
            print(f"  {n:5d}  {why}")
    print("\nkept per site:")
    for site, n in sorted(per_site.items()):
        print(f"  {n:5d}  {site}")
    if not kept:
        print("\nNOTHING KEPT - loosen the thresholds before scoring.")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
