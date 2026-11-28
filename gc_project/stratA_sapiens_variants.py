"""Strategy A: framework-only variants of scFv A5 with Sapiens (BioPhi), CDRs and canonical cysteines frozen.

    <sapiens venv>\\python gc_project/stratA_sapiens_variants.py        (needs: pip install sapiens; CPU only)

Core scFv = gc_project/ref_scfv.fasta record 1 (236 aa): VH 1-113, linker 114-129 (GGGGSGGGGSGGSALS), VL 130-236.
CDRs = Kabat CDRs read from the residue numbering of 5LJY chains H and L (H1 31-35B, H2 50-65, H3 95-102; L1 24-34, L2 50-56, L3 89-97).
Frozen: all CDR residues (incl. NS216 at the start of CDR-L3), the linker, and the 4 canonical Cys (C22, C96, C150, C215).

Finding: Sapiens already rates the parent's residue as the most probable one at 156 of 161 framework positions, so only 5 substitutions
raise the Sapiens probability. Two outputs are therefore written:
  stratA_scfv_variants.csv            STRICT: only substitutions that RAISE the Sapiens probability (P(new) > P(parent residue), P(new) >= 0.30),
                                      15 distinct variants of 3-5 mutations (all 3/4/5-subsets of the 5 candidates, best 15 by total gain).
  stratA_scfv_variants_up_to12.csv    RELAXED: up to 12 mutations (P(new) >= 0.10, 10 'top-n' variants n=3..12 + 5 weighted-random); includes
                                      substitutions that Sapiens scores LOWER than the parent residue (reported in the report).
Substitutions that would create a new N-X-S/T sequon, NG or ND motif, or a second NS, are skipped; never to Cys.
"""
import csv
import itertools
import re
from pathlib import Path

import numpy as np
import sapiens

HERE = Path(__file__).resolve().parent
LINKER = "GGGGSGGGGSGGSALS"
CANON_CYS = [22, 96, 150, 215]
KABAT = {"H": {"H1": (31, 35), "H2": (50, 65), "H3": (95, 102)}, "L": {"L1": (24, 34), "L2": (50, 56), "L3": (89, 97)}}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L",
       "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}

core = "".join(open(HERE / "ref_scfv.fasta").read().split(">")[1].splitlines()[1:])
assert len(core) == 236 and core[113:129] == LINKER, "unexpected parent scFv"
VH_END, VL_START = 113, 130


def chain_residues(cid):
    seen, out = set(), []
    for l in open(HERE / "data" / "5LJY.pdb"):
        if l.startswith("ATOM") and l[21] == cid:
            key = (int(l[22:26]), l[26].strip())
            if key not in seen:
                seen.add(key)
                out.append((key[0], AA3.get(l[17:20], "X")))
    return out


def cdr_positions():
    pos, names = set(), {}
    for cid, offset in (("H", 0), ("L", VL_START - 1)):
        res = chain_residues(cid)
        assert core[offset:offset + len(res)] == "".join(a for _, a in res), f"5LJY chain {cid} does not match the core scFv"
        for name, (a, b) in KABAT[cid].items():
            idx = [offset + i + 1 for i, (n, _) in enumerate(res) if a <= n <= b]
            names[name] = (idx[0], idx[-1], "".join(core[i - 1] for i in idx))
            pos.update(idx)
    return pos, names


CDR, CDR_NAMES = cdr_positions()
FROZEN = CDR | set(range(114, 130)) | set(CANON_CYS)
assert all(core[p - 1] == "C" for p in CANON_CYS) and core[215:217] == "NS" and 216 == CDR_NAMES["L3"][0] and 217 in CDR


def scores(seq):
    return sapiens.predict_scores(seq[:VH_END], "H"), sapiens.predict_scores(seq[VL_START - 1:], "L")


def motif_ok(seq):
    return len(re.findall(r"(?=N[^P][ST])", seq)) == 0 and "NG" not in seq and "ND" not in seq and seq.count("NS") == 1


def prob(sc, p, aa):
    df, i = (sc[0], p - 1) if p <= VH_END else (sc[1], p - VL_START)
    return float(df.iloc[i][aa])


SC = scores(core)
FW = [p for p in range(1, 237) if p not in FROZEN]
ALL = []                                   # best alternative residue at every framework position
for p in FW:
    df, i = (SC[0], p - 1) if p <= VH_END else (SC[1], p - VL_START)
    row = df.iloc[i].drop("C")
    best = row.drop(core[p - 1], errors="ignore").idxmax()
    ALL.append({"pos": p, "from": core[p - 1], "to": best, "p_best": float(row[best]), "p_cur": float(df.iloc[i][core[p - 1]])})
for c in ALL:
    c["gain"] = c["p_best"] - c["p_cur"]
n_best_is_cur = sum(c["gain"] < 0 for c in ALL)
print(f"framework positions {len(FW)}; the parent residue is already more probable than any alternative at {n_best_is_cur}; "
      f"improving substitutions: {[(c['from'] + str(c['pos']) + c['to']) for c in ALL if c['gain'] > 0]}")


def apply(muts):
    s = list(core)
    for m in muts:
        s[m["pos"] - 1] = m["to"]
    return "".join(s)


def label(m):
    return f"{'VH' if m['pos'] <= VH_END else 'VL'}:{m['from']}{m['pos']}{m['to']}"


def pick(ordered, n):
    chosen = []
    for c in ordered:
        if motif_ok(apply(chosen + [c])):
            chosen.append(c)
        if len(chosen) == n:
            return chosen
    raise RuntimeError(f"only {len(chosen)} compatible candidates, need {n}")


# ---- strict set ---------------------------------------------------------------------------------------------------------------------
strict_c = sorted([c for c in ALL if c["gain"] > 0 and c["p_best"] >= 0.30], key=lambda c: -c["gain"])
subsets = [list(s) for k in (3, 4, 5) for s in itertools.combinations(strict_c, k) if motif_ok(apply(list(s)))]
subsets.sort(key=lambda s: (-sum(c["gain"] for c in s)))
strict = [("scfv_A5_parent", [])] + [(f"scfv_A5_v{i + 1:02d}", sorted(s, key=lambda c: c["pos"])) for i, s in enumerate(subsets[:15])]

# ---- relaxed set (up to 12 mutations) -----------------------------------------------------------------------------------------------
wide_c = sorted([c for c in ALL if c["p_best"] >= 0.10], key=lambda c: -c["gain"])
wide = [("scfv_A5_parent", [])] + [(f"scfv_A5_v{k:02d}", pick(wide_c, n)) for k, n in enumerate(range(3, 13), 1)]
rng = np.random.default_rng(0)
w = np.array([max(c["gain"], 0.0) + 0.05 for c in wide_c]) ** 2
seen = {apply(m) for _, m in wide}
for j, n in enumerate([3, 5, 7, 9, 11], 11):
    for _ in range(2000):
        m = pick([wide_c[i] for i in rng.choice(len(wide_c), size=len(wide_c), replace=False, p=w / w.sum())], n)
        if apply(m) not in seen:
            seen.add(apply(m))
            wide.append((f"scfv_A5_v{j:02d}", sorted(m, key=lambda c: c["pos"])))
            break
    else:
        raise RuntimeError("could not draw a distinct random variant")
wide = [wide[0]] + [(n, sorted(m, key=lambda c: c["pos"])) for n, m in wide[1:]]


def mean_p(seq):
    sc = scores(seq)
    return float(np.mean([prob(sc, p, seq[p - 1]) for p in FW]))


def write_and_verify(variants, csv_name, title):
    rows = [{"name": n, "sequence": apply(m), "n_mutations": len(m), "mutations_list": ";".join(label(x) for x in m)} for n, m in variants]
    assert len({r["sequence"] for r in rows}) == len(rows) == 16
    with open(HERE / csv_name, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["name", "sequence", "n_mutations", "mutations_list"])
        wr.writeheader()
        wr.writerows(rows)
    parent_p = mean_p(core)
    print(f"\n=== {title}: {csv_name}\n{'name':16} {'n':>2}  VH  VL  CDRmod Cysmod  linker NS216  mean P(framework) (parent {parent_p:.4f})  lowered-by-Sapiens")
    rep = []
    for (name, muts), r in zip(variants, rows):
        s = r["sequence"]
        diff = [i + 1 for i in range(236) if s[i] != core[i]]
        nvh, nvl = sum(p <= VH_END for p in diff), sum(p >= VL_START for p in diff)
        cdr_mod = len([p for p in diff if p in CDR])
        cys_mod = len([p for p in diff if p in CANON_CYS]) + abs(s.count("C") - core.count("C"))
        assert len(s) == 236 and s[113:129] == LINKER and cdr_mod == 0 and cys_mod == 0 and s[215:217] == "NS" and len(diff) == r["n_mutations"]
        assert not [p for p in diff if p in FROZEN] and motif_ok(s)
        mp, low = mean_p(s), sum(1 for m in muts if m["gain"] < 0)
        rep.append((name, len(diff), nvh, nvl, cdr_mod, cys_mod, mp, low))
        print(f"{name:16} {len(diff):>2}  {nvh:>2}  {nvl:>2}  {cdr_mod:>6} {cys_mod:>6}   same  intact  {mp:.4f} ({mp - parent_p:+.4f})        {low}")
    return rep, parent_p


rep_s, parent_p = write_and_verify(strict, "stratA_scfv_variants.csv", "STRICT (only substitutions that raise the Sapiens probability)")
rep_w, _ = write_and_verify(wide, "stratA_scfv_variants_up_to12.csv", "RELAXED (up to 12 mutations, includes substitutions Sapiens scores lower)")
print("\nBoth files: 16 distinct sequences of 236 aa, linker identical, 0 CDR residues modified, 0 canonical Cys modified "
      "(C22 C96 C150 C215, total Cys = 4), NS216 intact, no new N-X-S/T / NG / ND motif.")

with open(HERE / "stratA_report.md", "w", encoding="utf-8") as f:
    f.write("# Strategy A - scFv A5 framework variants (Sapiens, CPU)\n\n")
    f.write("Parent = `5LJY_scFv_A5_core` (236 aa). Sapiens `predict_scores` on VH and VL separately.\n\n")
    f.write("Frozen (Kabat numbering of 5LJY chains H/L, core numbering): " + ", ".join(f"{k} {v[0]}-{v[1]} `{v[2]}`" for k, v in CDR_NAMES.items()) +
            "; linker 114-129; canonical Cys C22, C96, C150, C215 (NS216 = first residues of CDR-L3).\n\n")
    f.write(f"**Key finding:** of {len(FW)} framework positions, Sapiens already rates the parent residue as the most probable at {n_best_is_cur}. "
            "Only these substitutions raise the Sapiens probability: " + ", ".join(f"{c['from']}{c['pos']}{c['to']} (P {c['p_cur']:.2f} -> {c['p_best']:.2f})" for c in ALL if c['gain'] > 0) +
            ". This is consistent with the BioPhi OASis baseline (VH identity 0.93, VL 1.00): scFv A5 is already a human framework, so there is little to humanize.\n\n")
    for title, rep in (("STRICT: `stratA_scfv_variants.csv`", rep_s), ("RELAXED: `stratA_scfv_variants_up_to12.csv` (includes substitutions that LOWER the Sapiens score)", rep_w)):
        f.write(f"## {title}\n\n| variant | mutations | VH | VL | CDR modified | canonical Cys modified | mean Sapiens P(framework) | substitutions scored lower than parent |\n|---|---|---|---|---|---|---|---|\n")
        for n, k, a, b, c, d, mp, low in rep:
            f.write(f"| {n} | {k} | {a} | {b} | {c} | {d} | {mp:.4f} | {low} |\n")
        f.write(f"\nParent mean P = {parent_p:.4f}.\n\n")
    f.write("Verified for all rows of both files: 236 aa, linker identical, 0 CDR residues modified, 0 canonical Cys modified, NS216 intact, "
            "no new N-X-S/T / NG / ND motif, 16 distinct sequences.\n")
print("wrote stratA_report.md")
