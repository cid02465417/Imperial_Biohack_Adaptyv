"""Monomer analysis: mean pLDDT of the free binder (Boltz-2, no partner, no MSA, 3 samples) and free-vs-bound backbone RMSD.

    modal volume get --force gc-boltz-ipsae-mono mono79 <dir>
    python -I gc_project/ipsae_pipeline/analyze_monomer.py <dir>/mono79 --out monomer79.csv \
        --spec <filtered.csv> <boltz2 run dir with msa/<name>/model_i.cif> <folder with the BoltzGen <name>.cif> [--spec ...]

For every design:
  plddt_mean          mean over residues (CA B-factor, 0-100) and over the 3 free samples; plddt_min_sample = worst sample
  rmsd_b2_mean/min    free sample vs the binder (chain B) of each Boltz-2 complex model (MSA mode, 5 models): 3 x 5 pairs
  rmsd_bg_mean/min    free sample vs the binder in the BoltzGen refolded complex (3 pairs)
  rmsd_free_spread    mean RMSD between the 3 free samples (is the free fold stable?)
RMSD = backbone (N, CA, C, O) of all residues after optimal superposition; the bound binder and the free binder have identical sequences.
A low RMSD and a high pLDDT mean the binder folds on its own into the shape it takes in the complex (pre-organisation), which is expected of a real binder.
"""
import argparse
import csv
import itertools
import statistics as st
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser, Superimposer

BB = ("N", "CA", "C", "O")


def chain_atoms(cif: Path, chain_id: str = ""):
    s = MMCIFParser(QUIET=True).get_structure("m", str(cif))[0]
    if chain_id:
        ch = s[chain_id]
    else:                                                   # BoltzGen complexes: target = longest chain, binder = the other one
        ch = sorted(s, key=lambda c: -sum(1 for r in c if r.id[0] == " "))[1]
    res = [r for r in ch if r.id[0] == " "]
    return res


def bb(res):
    return [r[a] for r in res for a in BB if a in r]


def rmsd(r1, r2):
    a1, a2 = bb(r1), bb(r2)
    if len(a1) != len(a2) or not a1:
        return float("nan")
    sup = Superimposer()
    sup.set_atoms(a1, a2)
    return float(sup.rms)


def plddt(res):
    v = np.array([r["CA"].get_bfactor() for r in res if "CA" in r])
    return float(v.mean() * (100 if v.max() <= 1.0 else 1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir")
    ap.add_argument("--spec", nargs=3, action="append", required=True, metavar=("LIST_CSV", "BOLTZ2_RUN_DIR", "BOLTZGEN_CIF_DIR"),
                    help="candidates CSV, the Boltz-2 complex run folder (msa/<name>/model_i.cif), the folder with <name>.cif of BoltzGen; repeatable")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for spec in a.spec:
        lst, b2dir, bgdir = spec
        for c in csv.DictReader(open(lst, newline="", encoding="utf-8")):
            n = c["name"]
            free = [chain_atoms(Path(a.run_dir) / n / f"model_{i}.cif", "A") for i in range(3) if (Path(a.run_dir) / n / f"model_{i}.cif").exists()]
            row = {"name": n, "list": Path(lst).stem, "length": c["length"], "n_free_samples": len(free)}
            if not free:
                rows.append(row)
                continue
            pl = [plddt(f) for f in free]
            row.update(plddt_mean=round(st.mean(pl), 1), plddt_min_sample=round(min(pl), 1))
            b2 = [chain_atoms(p, "B") for p in sorted((Path(b2dir) / "msa" / n).glob("model_?.cif"))]
            if not b2:
                print(f"WARNING: no Boltz-2 bound models under {Path(b2dir) / 'msa' / n}", flush=True)
            r_b2 = [rmsd(f, b) for f in free for b in b2]
            bgf = Path(bgdir) / f"{n}.cif"
            r_bg = [rmsd(f, chain_atoms(bgf)) for f in free] if bgf.exists() else []
            spread = [rmsd(x, y) for x, y in itertools.combinations(free, 2)]
            ok = lambda v: [x for x in v if x == x]
            row.update(rmsd_b2_mean=round(st.mean(ok(r_b2)), 2) if ok(r_b2) else "", rmsd_b2_min=round(min(ok(r_b2)), 2) if ok(r_b2) else "",
                       rmsd_bg_mean=round(st.mean(ok(r_bg)), 2) if ok(r_bg) else "", rmsd_bg_min=round(min(ok(r_bg)), 2) if ok(r_bg) else "",
                       rmsd_free_spread=round(st.mean(ok(spread)), 2) if ok(spread) else "")
            for k in ("ipsae_msa_mean", "ipsae_nomsa_mean", "models_on_epitope_msa", "msa_site", "aimed_epitope", "flag_ig_like", "flag_ubiq_like", "sequence"):
                row[k] = c.get(k, "")
            rows.append(row)
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    D = [r for r in rows if "plddt_mean" in r]
    print(f"wrote {a.out}: {len(rows)} designs, {len(D)} with monomer models")
    for lab in dict.fromkeys(r["list"] for r in D):
        L = [r for r in D if r["list"] == lab]
        pm = [r["plddt_mean"] for r in L]
        rb = [r["rmsd_b2_mean"] for r in L if r.get("rmsd_b2_mean") != ""]
        rg = [r["rmsd_bg_mean"] for r in L if r.get("rmsd_bg_mean") != ""]
        print(f"\n{lab}: {len(L)} designs | pLDDT mean: median {st.median(pm):.1f} (min {min(pm):.1f}, max {max(pm):.1f}) | pLDDT >= 70: {sum(p >= 70 for p in pm)}")
        if rb:
            print(f"  free vs Boltz-2 bound: median RMSD {st.median(rb):.2f} A | <= 2.5 A: {sum(x <= 2.5 for x in rb)}")
        if rg:
            print(f"  free vs BoltzGen bound: median RMSD {st.median(rg):.2f} A | <= 2.5 A: {sum(x <= 2.5 for x in rg)}")
        print(f"  {'name':32} pLDDT  RMSD_b2(mean/min) RMSD_bg  spread  ipSAE_msa")
        for r in sorted(L, key=lambda r: -r["plddt_mean"])[:12]:
            print(f"  {r['name'][:32]:32} {r['plddt_mean']:5.1f}  {r.get('rmsd_b2_mean', '')!s:>6}/{r.get('rmsd_b2_min', '')!s:<6}   {r.get('rmsd_bg_mean', '')!s:>6}  {r.get('rmsd_free_spread', '')!s:>6}  {float(r['ipsae_msa_mean']):.2f}")


if __name__ == "__main__":
    main()
