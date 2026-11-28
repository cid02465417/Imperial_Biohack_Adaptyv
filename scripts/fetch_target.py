#!/usr/bin/env python3
"""Fetch everything describing the target into data/target/.

  PDB 5LJZ  Hantaan Gc ectodomain alone, 1.6 A (post-fusion)
  PDB 5LJY  Gc with the antibody fragment scFv A5, 3.0 A
  UniProt P08668  Hantaan M polyprotein; Gc ectodomain = residues 649-1105

Writes the full UniProt sequence and the cropped 649-1105 construct (the exact
stretch Adaptyv expresses, Acro PRN-V52H4) as FASTA.

Usage:  python3 scripts/fetch_target.py
"""
from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "data" / "target"

PDB_IDS = ["5LJZ", "5LJY"]
UNIPROT = "P08668"
ECTO_START, ECTO_END = 649, 1105  # 1-based, inclusive; 457 aa


def get(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "binder-design-setup/1.0"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read().decode()


def wrap(seq: str, width: int = 60) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    for pdb_id in PDB_IDS:
        for ext in ("pdb", "cif"):
            dest = OUT / f"{pdb_id}.{ext}"
            if dest.exists():
                print(f"[skip] {dest.name} already present")
                continue
            url = f"https://files.rcsb.org/download/{pdb_id}.{ext}"
            print(f"[get ] {url}")
            dest.write_text(get(url))

    fasta = get(f"https://rest.uniprot.org/uniprotkb/{UNIPROT}.fasta")
    (OUT / f"{UNIPROT}.fasta").write_text(fasta)
    seq = "".join(line.strip() for line in fasta.splitlines() if not line.startswith(">"))
    print(f"[ok  ] {UNIPROT} full polyprotein: {len(seq)} aa")

    ecto = seq[ECTO_START - 1 : ECTO_END]
    assert len(ecto) == 457, f"expected 457 aa ectodomain, got {len(ecto)}"
    header = (
        f">HTNV_Gc_ecto|{UNIPROT}|{ECTO_START}-{ECTO_END}|"
        f"{len(ecto)}aa target construct (Acro PRN-V52H4)"
    )
    (OUT / "Gc_ectodomain_649_1105.fasta").write_text(f"{header}\n{wrap(ecto)}\n")
    print(f"[ok  ] Gc ectodomain {ECTO_START}-{ECTO_END}: {len(ecto)} aa -> "
          f"data/target/Gc_ectodomain_649_1105.fasta")
    print(f"       starts {ecto[:12]}... ends ...{ecto[-12:]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
