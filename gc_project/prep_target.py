#!/usr/bin/env python3
"""prep_target.py - target preparation for the hantavirus Gc campaign (v2).

Downloads 5LJY (Hantaan Gc + scFv A5), 5LJZ (Gc post-fusion), 6Z06 (Puumala Gc + Fab 4G2) from RCSB and
the UniProt P08668 sequence, then writes into gc_project/:
  target_report.md, target_config.json, target_full_5LJY.pdb, target_full_5LJY_1idx.pdb,
  target_457.fasta, ref_scfv.fasta, inspect.pml, ca_displacement_5LJY_5LJZ.csv

Run:  .venv\\Scripts\\python.exe -I gc_project\\prep_target.py        (needs biopython, numpy)
Numbering systems used everywhere: UniProt (649..1105) = construct (1..457) + 648; PDB residue number.
"""
import json
import re
import sys
import urllib.request
from collections import defaultdict, OrderedDict
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser, PDBIO, Select
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain

try:
    from Bio.Data.PDBData import protein_letters_3to1_extended as _T1
except ImportError:
    from Bio.PDB.Polypeptide import protein_letters_3to1_extended as _T1

# ----------------------------------------------------------------------------- parameters
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
IDS = ["5LJY", "5LJZ", "6Z06"]
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/P08668.fasta"
UNI_FIRST, UNI_LAST, UNI_OFF = 649, 1105, 648      # UniProt = construct + 648
CONTACT_CUTOFF = 4.5
GLYCAN_RADIUS = 10.0
SURFACE_RSASA = 0.25
LOCAL_RADIUS = 15.0
RIGID_CUTOFF = 3.0
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167, "GLN": 225, "GLU": 223,
    "GLY": 104, "HIS": 224, "ILE": 197, "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240,
    "PRO": 159, "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174,
}
WATER = {"HOH", "WAT", "DOD"}
AB_NAME = re.compile(r"SCFV|FAB|ANTIBOD|HEAVY|LIGHT|NANOBODY|VHH", re.I)

OUT = []


def P(*a):
    OUT.append(" ".join(str(x) for x in a))


# ----------------------------------------------------------------------------- helpers
def aa1(resname):
    r = resname.strip()
    return _T1.get(r) or _T1.get(r.upper()) or _T1.get(r.title()) or "X"


def fmt_ranges(nums, gap=1, min_run=1):
    nums = sorted(set(int(n) for n in nums))
    if not nums:
        return "-", 0
    runs, s, p = [], nums[0], nums[0]
    for n in nums[1:]:
        if n - p <= gap:
            p = n
        else:
            runs.append((s, p))
            s = p = n
    runs.append((s, p))
    kept, dropped = [], 0
    for a, b in runs:
        cnt = len([x for x in nums if a <= x <= b])
        if cnt < min_run:
            dropped += cnt
            continue
        kept.append(f"{a}" if a == b else f"{a}-{b}")
    return (", ".join(kept) or "-"), dropped


def runs_of(nums):
    nums = sorted(set(nums))
    out = []
    for n in nums:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return [tuple(r) for r in out]


def download(pid):
    DATA.mkdir(exist_ok=True)
    path = DATA / f"{pid}.pdb"
    if not path.exists() or path.stat().st_size < 1000:
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.pdb", path)
    return path


def fetch_ref457():
    """UniProt P08668 residues 649..1105 -> 457 aa, saved to target_457.fasta."""
    cache = ROOT / "target_457.fasta"
    try:
        req = urllib.request.Request(UNIPROT_URL, headers={"User-Agent": "gc-target-prep/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            lines = r.read().decode().strip().splitlines()
        head, full = lines[0], "".join(lines[1:])
        ref = full[UNI_FIRST - 1:UNI_LAST]
        assert len(ref) == UNI_LAST - UNI_FIRST + 1 == 457, f"length {len(ref)} != 457"
        cache.write_text(f">P08668|GP_HANTV residues {UNI_FIRST}-{UNI_LAST} (457 aa) from: {head[1:]}\n{ref}\n")
        return ref, head[1:], len(full), "UniProt REST (live)"
    except Exception as e:  # network failure: fall back to the cached copy, loudly
        if not cache.exists():
            raise
        ref = "".join(cache.read_text().splitlines()[1:])
        return ref, f"cached ({e})", 0, "CACHED COPY - UniProt fetch failed"


def parse_header(path):
    lines = Path(path).read_text().splitlines()
    h = {"seqres": defaultdict(list), "missing": defaultdict(list), "tags": defaultdict(set),
         "mols": [], "hetnam": {}, "links": [], "res": None, "title": "", "altloc": defaultdict(int)}
    cur = None
    txt = " ".join(l[10:].strip() for l in lines if l.startswith("COMPND"))
    for part in txt.split(";"):
        k, _, v = part.strip().partition(":")
        k, v = k.strip(), v.strip()
        if k == "MOL_ID":
            cur = {"id": v}
            h["mols"].append(cur)
        elif cur is not None and k:
            cur[k] = v
    for m in h["mols"]:
        m["chains"] = [c.strip() for c in m.get("CHAIN", "").split(",") if c.strip()]
    h["title"] = " ".join(l[10:].strip() for l in lines if l.startswith("TITLE"))
    for l in lines:
        if l.startswith("SEQRES"):
            h["seqres"][l[11]] += l[19:].split()
        elif l.startswith("REMARK 465"):
            try:
                rn, ch, num = l[15:18], l[19], int(l[21:26])
                if rn.strip().isalpha():
                    h["missing"][ch].append((num, l[26].strip(), rn))
            except ValueError:
                pass
        elif l.startswith("SEQADV") and "EXPRESSION TAG" in l:
            h["tags"][l[16]].add(int(l[18:22]))
        elif l.startswith("HETNAM"):
            c = l[11:14].strip()
            h["hetnam"][c] = h["hetnam"].get(c, "") + l[15:].strip()
        elif l.startswith("LINK"):
            h["links"].append((l[12:16].strip(), l[17:20], l[21], int(l[22:26]),
                               l[42:46].strip(), l[47:50], l[51], int(l[52:56])))
        elif l.startswith("REMARK   2 RESOLUTION"):
            h["res"] = l.split("RESOLUTION.")[1].strip().split()[0]
        elif l.startswith(("ATOM", "HETATM")) and len(l) > 16 and l[16] != " ":
            h["altloc"][l[21]] += 1
    return h


def std_residues(chain):
    return [r for r in chain if r.id[0] == " "]


def heavy(res):
    return [a for a in res if a.element not in ("H", "D")]


def xyz(atoms):
    return np.array([a.coord for a in atoms]) if atoms else np.zeros((0, 3))


class Target:
    """Protein chain: SEQRES sequence, number for every SEQRES position, resolved residues keyed by number."""

    def __init__(self, struct, header, cid):
        self.cid, self.chain = cid, struct[cid]
        self.seq = "".join(aa1(r) for r in header["seqres"][cid])
        rs = std_residues(self.chain)
        if any(r.id[2] != " " for r in rs):
            raise ValueError(f"insertion codes in target chain {cid} are not supported")
        self.res = {r.id[1]: r for r in rs}
        nums = sorted(set(self.res) | {m[0] for m in header["missing"].get(cid, [])})
        if len(nums) == len(self.seq):
            self.numbering = nums
        else:
            self.numbering = list(range(nums[0], nums[0] + len(self.seq)))
            P(f"> WARNING chain {cid}: numbering/SEQRES length mismatch ({len(nums)} vs {len(self.seq)})")
        self.num2idx = {n: i for i, n in enumerate(self.numbering)}
        self.tags = header["tags"].get(cid, set())

    def aa(self, num):
        return self.seq[self.num2idx[num]] if num in self.num2idx else "X"

    def ca(self, num):
        r = self.res.get(num)
        return r["CA"].coord if r is not None and "CA" in r else None

    @property
    def resolved(self):
        return sorted(self.res)


# ----------------------------------------------------------------------------- geometry
def kabsch(P_, Q_):
    pc, qc = P_.mean(0), Q_.mean(0)
    H = (P_ - pc).T @ (Q_ - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, pc, qc


def apply(X, tf):
    R, pc, qc = tf
    return (X - pc) @ R.T + qc


def rmsd(A, B):
    return float(np.sqrt(np.mean(np.sum((A - B) ** 2, axis=1)))) if len(A) else float("nan")


def rot_angle(tf_a, tf_b):
    Rrel = tf_a[0] @ tf_b[0].T
    return float(np.degrees(np.arccos(np.clip((np.trace(Rrel) - 1) / 2, -1, 1))))


def iterative_fit(P_, Q_, stages=(6.0, 4.0, 3.0), min_keep=6):
    mask = np.ones(len(P_), bool)
    tf = kabsch(P_, Q_)
    for cut in stages:
        for _ in range(50):
            tf = kabsch(P_[mask], Q_[mask])
            d = np.linalg.norm(apply(P_, tf) - Q_, axis=1)
            new = d < cut
            if new.sum() < min_keep or (new == mask).all():
                break
            mask = new
    tf = kabsch(P_[mask], Q_[mask])
    return tf, mask


def find_rigid_groups(pre, post, nums, cutoff=RIGID_CUTOFF, win=15, stride=5, min_size=20):
    n = len(nums)
    remaining = np.ones(n, bool)
    groups = []
    while remaining.sum() >= min_size:
        idx = np.where(remaining)[0]
        best = None
        for s in range(0, len(idx) - win + 1, stride):
            seed = idx[s:s + win]
            if nums[seed[-1]] - nums[seed[0]] > win + 6:
                continue
            mask = np.zeros(n, bool)
            mask[seed] = True
            for _ in range(40):
                tf = kabsch(post[mask], pre[mask])
                d = np.linalg.norm(apply(post, tf) - pre, axis=1)
                new = (d < cutoff) & remaining
                if new.sum() < 5 or (new == mask).all():
                    break
                mask = new
            tf = kabsch(post[mask], pre[mask])
            r = rmsd(apply(post[mask], tf), pre[mask])
            key = (int(mask.sum()), -r)
            if best is None or key > best[0]:
                best = (key, mask.copy(), tf, r)
        if best is None or best[0][0] < min_size:
            break
        _, mask, tf, r = best
        groups.append({"mask": mask, "tf": tf, "rmsd": r})
        remaining &= ~mask
    groups.sort(key=lambda g: -g["mask"].sum())
    return groups


def contact_table(res_list, atoms_xyz, cutoff=CONTACT_CUTOFF):
    """residue number -> (min heavy-atom distance, number of atom pairs < cutoff) for residues with min d < cutoff."""
    out = {}
    if len(atoms_xyz) == 0:
        return out
    for r in res_list:
        a = xyz(heavy(r))
        if len(a) == 0:
            continue
        d = np.linalg.norm(a[:, None, :] - atoms_xyz[None, :, :], axis=2)
        if d.min() < cutoff:
            out[r.id[1]] = (float(d.min()), int((d < cutoff).sum()))
    return out


def rsasa_chain(residues):
    s = Structure("t")
    m = Model(0)
    c = Chain("A")
    for r in residues:
        c.add(r.copy())
    m.add(c)
    s.add(m)
    ShrakeRupley(probe_radius=1.4, n_points=200).compute(s, level="R")
    return {r.id[1]: r.sasa / MAX_ASA.get(r.get_resname(), 200.0) for r in c}


def align_seqs(a, b):
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.mode = "global"
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5
    al.end_gap_score = 0.0
    aln = al.align(a, b)[0]
    pairs = []
    for (ts, te), (qs, qe) in zip(*aln.aligned):
        pairs += [(ts + k, qs + k) for k in range(te - ts)]
    return pairs, sum(a[i] == b[j] for i, j in pairs)


def map_to_ref(tg, ref):
    """PDB residue number -> 1-indexed construct position (via alignment of the chain SEQRES to the 457-aa reference)."""
    pairs, ident = align_seqs(tg.seq, ref)
    p2c = {tg.numbering[i]: j + 1 for i, j in pairs}
    mism = [(tg.numbering[i], tg.seq[i], j + 1, ref[j]) for i, j in pairs if tg.seq[i] != ref[j]]
    return p2c, mism, pairs, ident


class WriteSelect(Select):
    """Protein residues of one chain, primary altloc only (altloc reset to ' ')."""

    def __init__(self, cid):
        self.cid = cid

    def accept_chain(self, chain):
        return chain.id == self.cid

    def accept_residue(self, res):
        return res.id[0] == " "

    def accept_atom(self, atom):
        if atom.get_altloc() in (" ", "A"):
            atom.set_altloc(" ")
            return True
        return False


def antibody_flags(seq):
    motifs = OrderedDict()
    for name, pat in (("NG", r"(?=(NG))"), ("NS", r"(?=(NS))"), ("ND", r"(?=(ND))"),
                      ("N-X-S/T (X!=P)", r"(?=(N[^P][ST]))")):
        motifs[name] = [(m.start() + 1, m.group(1)) for m in re.finditer(pat, seq)]
    return motifs


# ============================================================================= main
def main():
    parser = PDBParser(QUIET=True)
    paths = {p: download(p) for p in IDS}
    hdr = {p: parse_header(paths[p]) for p in IDS}
    st = {p: parser.get_structure(p, str(paths[p]))[0] for p in IDS}
    ref, uni_head, uni_len, uni_src = fetch_ref457()
    cfg = {"uniprot": {"accession": "P08668", "range": [UNI_FIRST, UNI_LAST], "length": len(ref),
                       "uniprot_minus_construct": UNI_OFF, "source": uni_src}}

    P("# Gc target preparation report")
    P()
    P("Heavy-atom distances in A. Numbering systems: **UniProt** P08668 649..1105 = **construct** 1..457 + 648; "
      "**PDB** = residue number in the entry (compared to the construct below).")
    P()
    P("| Entry | Content | Resolution |")
    P("|---|---|---|")
    for p in IDS:
        P(f"| {p} | {hdr[p]['title'].title()} | {hdr[p]['res']} A |")
    P()

    # ------------------------------------------------------------------ 1. reference sequence
    P("## 1. Reference sequence (UniProt P08668, 649-1105)")
    P()
    P(f"- Source: {uni_src}; full entry length {uni_len or 'n/a'}; extracted residues {UNI_FIRST}..{UNI_LAST}: "
      f"**length {len(ref)} (== 457: {len(ref) == 457})**, saved to `gc_project/target_457.fasta`.")
    P(f"- Sequence: `{ref}`")
    sequons = [(m.start() + 1, m.group(1)) for m in re.finditer(r"(?=(N[^P][ST]))", ref)]
    P(f"- N-X-S/T (X != P) sequons found in the full 457 aa sequence: **{len(sequons)}** (listed in section 2 with PDB numbers).")
    P()

    # ------------------------------------------------------------------ 2. inspect 5LJY
    H, m5 = hdr["5LJY"], st["5LJY"]
    names = {c: mol.get("MOLECULE", "?") for mol in H["mols"] for c in mol["chains"]}
    prot_chains = [c for c in m5.child_dict if len(std_residues(m5[c])) > 0]
    ab_cids = [c for c in prot_chains if AB_NAME.search(names.get(c, ""))]
    cand = [c for c in prot_chains if c not in ab_cids]
    P("## 2. 5LJY inspection")
    P()
    P("| Chain | Molecule | SEQRES len | Resolved | Range | Internal gaps (missing in range) | Altloc atoms |")
    P("|---|---|---|---|---|---|---|")
    for c in prot_chains:
        rs = std_residues(m5[c])
        nums = [r.id[1] for r in rs]
        have = set(nums)
        gaps = runs_of([n for n in range(min(nums), max(nums) + 1) if n not in have])
        gtxt = ", ".join(f"{a}-{b}" if a != b else f"{a}" for a, b in gaps) or "none"
        ic = ""
        if any(r.id[2] != " " for r in rs):  # Kabat-style numbering: jumps are not missing residues
            seq_res = "".join(aa1(r.get_resname()) for r in rs)
            full_c = "".join(aa1(x) for x in H["seqres"][c])
            contiguous = seq_res in full_c
            ic = " (insertion codes)"
            gtxt = ("none: resolved residues are contiguous in SEQRES; numbering jumps (" + gtxt + ") are Kabat-style"
                    if contiguous else "numbering jumps (" + gtxt + ") AND sequence not contiguous in SEQRES: check")
        P(f"| {c} | {names.get(c, '?')} | {len(H['seqres'][c])} | {len(rs)}{ic} | {min(nums)}..{max(nums)} | {gtxt} | "
          f"{H['altloc'].get(c, 0)} |")
    tot_alt = sum(H["altloc"].values())
    P()
    P(f"- Alternate conformations: **{'NONE in 5LJY' if tot_alt == 0 else str(tot_alt) + ' altloc atoms (primary kept)'}**.")
    het = defaultdict(list)
    for ch in m5:
        for r in ch:
            if r.id[0] != " ":
                het[(ch.id, r.get_resname())].append(r)
    for (c, rn), rl in sorted(het.items()):
        if rn in WATER:
            P(f"- chain {c}: {len(rl)} waters (ignored)")
        else:
            P(f"- chain {c}: {rn} {', '.join(str(r.id[1]) for r in rl)} - {H['hetnam'].get(rn, '').lower()} "
              f"({len(heavy(rl[0]))} heavy atoms)")
    for a1, r1, c1, n1, a2, r2, c2, n2 in H["links"]:
        if r1 == "ASN" and r2 == "NAG":
            P(f"- covalent link ASN {c1}{n1} {a1} - NAG {c2}{n2} {a2}")
    P()

    # chain-chain contacts
    P("**Chain-chain contacts (< 4.5 A)** - residues of row chain touching column chain:")
    P()
    P("| | " + " | ".join(prot_chains) + " |")
    P("|---|" + "---|" * len(prot_chains))
    cmat = {}
    for x in prot_chains:
        row = []
        for y in prot_chains:
            if x == y:
                row.append("-")
                continue
            ya = xyz([a for r in std_residues(m5[y]) for a in heavy(r)])
            n = len(contact_table(std_residues(m5[x]), ya))
            cmat[(x, y)] = n
            row.append(str(n))
        P(f"| {x} | " + " | ".join(row) + " |")
    ab_all = xyz([a for y in ab_cids for r in std_residues(m5[y]) for a in heavy(r)])
    score = {c: len(contact_table(std_residues(m5[c]), ab_all)) for c in cand}
    target_cid = max(score, key=score.get)
    P()
    P(f"- Antibody chains (from COMPND): {', '.join(ab_cids)}; target candidates: {', '.join(cand)}. "
      f"Primary interface chain = **{target_cid}** ({score[target_cid]} residues in contact with the antibody; "
      "asymmetric unit only, crystal-symmetry mates not considered).")
    tg = Target(m5, H, target_cid)

    # alignment to UniProt reference
    p2c, mism, pairs, ident = map_to_ref(tg, ref)
    c2p = {c: p for p, c in p2c.items()}
    same_num = all(p == c for p, c in p2c.items())
    unal_ref = [j + 1 for j in range(len(ref)) if (j + 1) not in c2p]
    P(f"- Alignment of chain {target_cid} SEQRES ({len(tg.seq)} aa) to `target_457` (PairwiseAligner, BLOSUM62, free end gaps): "
      f"{len(pairs)} aligned positions, {ident} identical; **mismatches: "
      + (", ".join(f"{a}{p}->{b} (construct {c})" for p, a, c, b in mism) or "none")
      + f"**; reference positions not covered by the PDB sequence: {fmt_ranges(unal_ref)[0] if unal_ref else 'none'}; "
      f"PDB-only positions (tags): {fmt_ranges([n for n in tg.numbering if n not in p2c])[0]}.")
    P(f"- PDB numbering equals construct numbering for every aligned residue: **{same_num}**; "
      f"UniProt = construct + {UNI_OFF}.")
    cfg["numbering"] = {"pdb_equals_construct": same_num, "pdb_to_construct": {str(k): v for k, v in p2c.items()}}

    def tri(n):  # (pdb, construct, uniprot) for a 5LJY PDB number
        c = p2c.get(n)
        return n, c, (c + UNI_OFF if c else None)

    def lab(n):
        return f"{tg.aa(n)}{n}"

    resolved = tg.resolved
    native = [n for n in tg.numbering if n not in tg.tags]
    miss_in = [n for n in range(resolved[0], resolved[-1] + 1) if n not in tg.res]
    gaps = runs_of(miss_in)
    P(f"- Target chain {target_cid}: resolved **{resolved[0]}-{resolved[-1]}** ({len(resolved)} residues; "
      f"{len(miss_in)} missing inside); unresolved ends: {native[0]}-{resolved[0] - 1} and {resolved[-1] + 1}-{native[-1]}; "
      f"tag {fmt_ranges(tg.tags)[0]} never resolved.")
    P()
    P("| Missing loop (PDB) | Length | Sequence | Flanking resolved residues |")
    P("|---|---|---|---|")
    flanks = []
    for a, b in gaps:
        fl = [a - 1, b + 1]
        flanks += fl
        P(f"| {a}-{b} | {b - a + 1} | {''.join(tg.aa(n) for n in range(a, b + 1))} | {lab(fl[0])}, {lab(fl[1])} |")
    P()

    # sequons
    P("### N-X-S/T sequons (scan of the full 457 aa UniProt sequence)")
    P()
    P("| Motif | UniProt | Construct | PDB | Asn resolved in 5LJY | Glycan seen |")
    P("|---|---|---|---|---|---|")
    linked = {(c1, n1) for a1, r1, c1, n1, a2, r2, c2, n2 in H["links"] if r1 == "ASN" and r2 == "NAG"}
    seq_info = []
    for c, motif in sequons:
        pdbn = c2p.get(c)
        resl = pdbn in tg.res if pdbn else False
        gly = "NAG" if pdbn and (target_cid, pdbn) in linked else "-"
        P(f"| {motif} | N{c + UNI_OFF} | N{c} | {('N' + str(pdbn)) if pdbn else '-'} | {'yes' if resl else 'NO'} | {gly} |")
        seq_info.append({"motif": motif, "uniprot": c + UNI_OFF, "construct": c, "pdb": pdbn, "resolved": resl,
                         "glycan_seen": gly != "-"})
    P()

    # surface + coldspots
    rs_y = rsasa_chain(std_residues(tg.chain))
    nag = [r for rl in het.values() for r in rl if r.get_resname() == "NAG"]
    anchors = []
    for s_ in seq_info:
        if s_["resolved"]:
            anchors.append((f"N{s_['pdb']}", xyz(heavy(tg.res[s_["pdb"]]))))
    for r in nag:
        anchors.append((f"NAG{r.id[1]}", xyz(heavy(r))))
    axyz = np.vstack([a[1] for a in anchors])
    cold = OrderedDict()
    for n in resolved:
        if rs_y[n] < SURFACE_RSASA:
            continue
        d = np.linalg.norm(xyz(heavy(tg.res[n]))[:, None, :] - axyz[None, :, :], axis=2).min()
        if d <= GLYCAN_RADIUS:
            cold[n] = float(d)
    P(f"### Glycan coldspots - surface residues (rSASA >= {SURFACE_RSASA}) within {GLYCAN_RADIUS:.0f} A of a sequon Asn or any NAG atom")
    P()
    P(f"Anchors used: {', '.join(a[0] for a in anchors)}. **{len(cold)} residues** (the anchor Asn itself counts if it is surface-exposed): "
      f"PDB `{fmt_ranges(cold)[0]}`.")
    P()
    P("| PDB | Construct | UniProt | aa | min d (A) | rSASA |")
    P("|---|---|---|---|---|---|")
    for n, d in cold.items():
        t = tri(n)
        P(f"| {t[0]} | {t[1]} | {t[2]} | {tg.aa(n)} | {d:.1f} | {rs_y[n]:.2f} |")
    P()
    P("(rSASA on the isolated protein monomer, Shrake-Rupley 1.4 A; trimer and crystal-contact burial not included.)")
    P()

    # ------------------------------------------------------------------ Epitope 1
    ab_xyz = xyz([a for c in ab_cids for r in std_residues(m5[c]) for a in heavy(r)])
    owner = np.array([c for c in ab_cids for r in std_residues(m5[c]) for a in heavy(r)])
    epi1 = OrderedDict()
    for n in resolved:
        a = xyz(heavy(tg.res[n]))
        d = np.linalg.norm(a[:, None, :] - ab_xyz[None, :, :], axis=2)
        if d.min() < CONTACT_CUTOFF:
            epi1[n] = (float(d.min()), int((d < CONTACT_CUTOFF).sum()),
                       "".join(sorted({owner[j] for j in np.where((d < CONTACT_CUTOFF).any(0))[0]})))
    P("## 3. Epitope 1 (target residues < 4.5 A from scFv A5 heavy atoms)")
    P()
    P(f"**{len(epi1)} residues.** PDB ranges `{fmt_ranges(epi1)[0]}`; construct ranges "
      f"`{fmt_ranges([p2c[n] for n in epi1])[0]}`.")
    P()
    P("| PDB | Construct | UniProt | aa | min d (A) | atom pairs | Ab chain | rSASA |")
    P("|---|---|---|---|---|---|---|---|")
    for n, (d, c, ch) in epi1.items():
        t = tri(n)
        P(f"| {t[0]} | {t[1]} | {t[2]} | {tg.aa(n)} | {d:.2f} | {c} | {ch} | {rs_y[n]:.2f} |")
    P()
    ov = [n for n in epi1 if n in cold]
    P(f"- Overlap Epitope 1 / glycan coldspots: {' '.join(lab(n) for n in ov) or 'none'}. "
      f"Epitope residues adjacent to a missing loop (+-2 of a gap): "
      f"{' '.join(lab(n) for n in epi1 if any(abs(n - f) <= 2 for f in flanks)) or 'none'}.")
    P()

    # ------------------------------------------------------------------ clean PDBs
    io = PDBIO()
    io.set_structure(st["5LJY"])
    out_pdb = ROOT / "target_full_5LJY.pdb"
    io.save(str(out_pdb), WriteSelect(target_cid))
    s2 = Structure("t1")
    m2 = Model(0)
    c2 = Chain(target_cid)
    for n in resolved:
        nr = tg.res[n].copy()
        nr.id = (" ", p2c[n], " ")
        for a in nr:
            if a.is_disordered():
                pass
        c2.add(nr)
    m2.add(c2)
    s2.add(m2)
    io2 = PDBIO()
    io2.set_structure(s2)
    out_1 = ROOT / "target_full_5LJY_1idx.pdb"
    io2.save(str(out_1), WriteSelect(target_cid))
    lines = out_pdb.read_text().splitlines()
    lines1 = out_1.read_text().splitlines()
    atom_l = [l for l in lines if l.startswith("ATOM")]
    het_l = [l for l in lines if l.startswith("HETATM")]
    chk = parser.get_structure("c", str(out_pdb))[0]
    chk1 = parser.get_structure("c1", str(out_1))[0]
    nums1 = [r.id[1] for r in chk1.get_residues()]
    P("### Cleaned files")
    P()
    P(f"- `target_full_5LJY.pdb`: chain {target_cid}, {len(list(chk.get_residues()))} standard residues "
      f"({resolved[0]}-{resolved[-1]}, PDB numbering), {len(atom_l)} atoms, {len(het_l)} HETATM, "
      f"altloc column non-blank: {sum(1 for l in atom_l if l[16] != ' ')}, waters: 0.")
    P(f"- `target_full_5LJY_1idx.pdb`: same atoms, renumbered to construct numbering "
      f"{min(nums1)}-{max(nums1)} ({len(nums1)} residues; identical to PDB numbering: {same_num}).")
    P()

    # ------------------------------------------------------------------ scFv
    ab = {}
    for c in ab_cids:
        rs = std_residues(m5[c])
        ab[c] = {"seq": "".join(aa1(r.get_resname()) for r in rs), "first": rs[0].id[1], "last": rs[-1].id[1], "n": len(rs)}
    full = "".join(aa1(x) for x in H["seqres"][ab_cids[0]])
    identical_ab = all("".join(aa1(x) for x in H["seqres"][c]) == full for c in ab_cids)
    for c in ab_cids:
        ab[c]["pos"] = full.find(ab[c]["seq"][:12])
    order = sorted(ab_cids, key=lambda c: ab[c]["pos"])
    vh, vl = order[0], order[-1]
    start = ab[vh]["pos"]
    mt = re.search(r"F[GA].GT.L.[VI]L", full[start:])
    end = start + mt.end() if mt else start + ab[vl]["pos"] + len(ab[vl]["seq"])
    core = full[start:end]
    vh_end = (re.search(r"VTVSS", core).end() if re.search(r"VTVSS", core) else len(ab[vh]["seq"]))
    vl_start = ab[vl]["pos"] - start
    with open(ROOT / "ref_scfv.fasta", "w") as f:
        f.write(f">5LJY_scFv_A5_core VH-linker-VL {len(core)} aa (leader and tags stripped)\n{core}\n")
        f.write(f">5LJY_scFv_A5_SEQRES_full {len(full)} aa (with leader and C-terminal tags)\n{full}\n")
        f.write(f">5LJY_chain_{vh}_resolved VH residues {ab[vh]['first']}-{ab[vh]['last']}\n{ab[vh]['seq']}\n")
        f.write(f">5LJY_chain_{vl}_resolved VL residues {ab[vl]['first']}-{ab[vl]['last']}\n{ab[vl]['seq']}\n")

    def region(i):  # i is 1-indexed in core
        return "VH" if i <= vh_end else ("linker" if i <= vl_start else "VL")

    P("## 4. Antibody fragment (scFv A5) - `ref_scfv.fasta`")
    P()
    P(f"- Chains {', '.join(ab_cids)} carry the same SEQRES (identical: {identical_ab}, {len(full)} aa with leader/tags). "
      f"Chain **{vh}** models VH ({ab[vh]['n']} aa resolved), chain **{vl}** models VL ({ab[vl]['n']} aa resolved); the linker is not modelled.")
    P(f"- Core scFv (VH-linker-VL), **{len(core)} aa**; VH 1-{vh_end}, linker {vh_end + 1}-{vl_start}, VL {vl_start + 1}-{len(core)}:")
    P()
    P("```")
    P(core)
    P("```")
    P()
    flags = antibody_flags(core)
    P("| Motif | Count | Positions (core numbering, region) |")
    P("|---|---|---|")
    for k, v in flags.items():
        P(f"| {k} | {len(v)} | " + (", ".join(f"{m}{p} ({region(p)})" for p, m in v) or "none") + " |")
    cys = [i + 1 for i, a in enumerate(core) if a == "C"]
    P()
    P(f"- Cysteines ({len(cys)}): " + ", ".join(f"C{p} ({region(p)})" for p in cys) +
      (" - even number, consistent with one intradomain disulfide per V domain." if len(cys) % 2 == 0 else " - ODD number, check for an unpaired Cys."))
    ff = antibody_flags(full)
    P("- Motifs on the full SEQRES including leader and tags: " + ", ".join(f"{k} {len(v)}" for k, v in ff.items()) +
      f" (core: {', '.join(f'{k} {len(v)}' for k, v in flags.items())}), so the leader/tags add "
      + ("none." if all(len(ff[k]) == len(flags[k]) for k in ff) else "extra motifs - check."))
    P("- `NG`/`NS`/`ND` are deamidation/isomerisation liabilities; N-X-S/T is an N-glycosylation sequon if the scFv is expressed in eukaryotic cells.")
    P()

    # ------------------------------------------------------------------ 6Z06 / Epitope 2
    P("## 5. Epitope 2 - mapped from 6Z06 (Puumala Gc + Fab 4G2)")
    P()
    H6, m6 = hdr["6Z06"], st["6Z06"]
    names6 = {c: mol.get("MOLECULE", "?") for mol in H6["mols"] for c in mol["chains"]}
    pc6 = [c for c in m6.child_dict if len(std_residues(m6[c])) > 0]
    ab6 = [c for c in pc6 if AB_NAME.search(names6.get(c, ""))]
    cand6 = [c for c in pc6 if c not in ab6]
    ab6_xyz = xyz([a for c in ab6 for r in std_residues(m6[c]) for a in heavy(r)])
    t6id = max(cand6, key=lambda c: len(contact_table(std_residues(m6[c]), ab6_xyz)))
    t6 = Target(m6, H6, t6id)
    src = OrderedDict((n, v[0]) for n, v in contact_table(std_residues(m6[t6id]), ab6_xyz).items())
    P(f"- Target homolog: chain **{t6id}** ({names6[t6id].title()}; {len(t6.resolved)} resolved, {t6.resolved[0]}-{t6.resolved[-1]}); "
      f"antibody chains: {', '.join(f'{c} ({names6[c].title()})' for c in ab6)}.")
    P(f"- Contact residues on 6Z06 chain {t6id} (< 4.5 A): **{len(src)}**: " + " ".join(f"{t6.aa(n)}{n}" for n in src))
    p6c, mism6, pairs6, ident6 = map_to_ref(t6, ref)
    P(f"- BLOSUM62 alignment of the 6Z06 chain to `target_457`: {len(pairs6)} aligned positions, "
      f"{100 * ident6 / len(pairs6):.0f}% identity (Puumala vs Hantaan).")
    # map: 6Z06 num -> construct -> 5LJY pdb num
    mapped = OrderedDict()
    for n in src:
        c = p6c.get(n)
        mapped[n] = (c, c2p.get(c) if c else None)
    ep2 = [mapped[n][1] for n in src if mapped[n][1] is not None]
    unmapped = [n for n in src if mapped[n][1] is None]
    ep2_res = [x for x in ep2 if x in tg.res and t6 is not None]
    pairs_ok = [(n, mapped[n][1]) for n in src if mapped[n][1] in tg.res and t6.ca(n) is not None]
    # (a) epitope-only superposition
    A6e = np.array([t6.ca(a) for a, b in pairs_ok])
    AYe = np.array([tg.ca(b) for a, b in pairs_ok])
    tf_e = kabsch(A6e, AYe)
    rmsd_e = rmsd(apply(A6e, tf_e), AYe)
    id_e = sum(t6.aa(a) == tg.aa(b) for a, b in pairs_ok)
    # (b) surrounding domain: aligned resolved pairs with 6Z06 CA within LOCAL_RADIUS of any epitope CA
    allp = [(a, p6c[a], c2p.get(p6c[a])) for a in t6.resolved if a in p6c]
    allp = [(a, b) for a, c, b in allp if b is not None and b in tg.res and t6.ca(a) is not None]
    A6 = np.array([t6.ca(a) for a, b in allp])
    AY = np.array([tg.ca(b) for a, b in allp])
    near = np.array([np.linalg.norm(A6e - x, axis=1).min() <= LOCAL_RADIUS for x in A6])
    tf_d, mk = iterative_fit(A6[near], AY[near])
    dom_rm = rmsd(apply(A6[near][mk], tf_d), AY[near][mk])
    dom_rm_all = rmsd(apply(A6[near], kabsch(A6[near], AY[near])), AY[near])
    epi_under_dom = np.linalg.norm(apply(A6e, tf_d) - AYe, axis=1)
    id_dom = sum(t6.aa(a) == tg.aa(b) for (a, b), k in zip([p for p, n_ in zip(allp, near) if n_], mk) if k)
    P(f"- Mapped epitope: {len(ep2)} of {len(src)} contact residues have a counterpart in 5LJY"
      + (f" (no counterpart: {', '.join(t6.aa(n) + str(n) for n in unmapped)})" if unmapped else "")
      + f"; {len(pairs_ok)} are resolved in both structures.")
    P(f"- **Epitope-only CA superposition** ({len(pairs_ok)} CA): RMSD **{rmsd_e:.2f} A**; sequence identity at the epitope "
      f"**{id_e}/{len(pairs_ok)} = {100 * id_e / len(pairs_ok):.0f}%**.")
    P(f"- **Surrounding-domain superposition** (aligned CA within {LOCAL_RADIUS:.0f} A of the epitope; {int(near.sum())} CA, outlier-pruned core "
      f"{int(mk.sum())}): core RMSD {dom_rm:.2f} A (unpruned {dom_rm_all:.2f} A, identity in core {100 * id_dom / mk.sum():.0f}%); "
      f"RMSD of the epitope CA under this fit **{rmsd(apply(A6e, tf_d), AYe):.2f} A** (max {epi_under_dom.max():.1f} A).")
    P()
    P("| 6Z06 res | aa | Construct | 5LJY PDB | aa | UniProt | same aa | CA dist under domain fit (A) |")
    P("|---|---|---|---|---|---|---|---|")
    dmap = {a: float(d) for (a, b), d in zip(pairs_ok, epi_under_dom)}
    for n in src:
        c, y = mapped[n]
        if y is None:
            P(f"| {n} | {t6.aa(n)} | - | - | - | - | - | no counterpart |")
        else:
            P(f"| {n} | {t6.aa(n)} | {c} | {y}{'' if y in tg.res else ' (unresolved)'} | {tg.aa(y)} | {c + UNI_OFF} | "
              f"{'=' if t6.aa(n) == tg.aa(y) else 'x'} | {('%.1f' % dmap[n]) if n in dmap else '-'} |")
    ep2 = sorted(set(ep2))
    P()
    P(f"**Epitope 2 (5LJY PDB numbering): {len(ep2)} residues**, `{fmt_ranges(ep2)[0]}`; construct numbering is "
      f"{'identical' if same_num else '`' + fmt_ranges([p2c[n] for n in ep2])[0] + '`'}; UniProt = +{UNI_OFF}.")
    ep2_set = set(ep2)
    P(f"- Overlap with Epitope 1: {' '.join(lab(n) for n in ep2 if n in epi1) or 'none'}; with glycan coldspots: "
      f"{' '.join(lab(n) for n in ep2 if n in cold) or 'none'}; adjacent (+-2) to a missing loop: "
      f"{' '.join(lab(n) for n in ep2 if any(abs(n - f) <= 2 for f in flanks)) or 'none'}.")
    c1 = np.array([tg.ca(n) for n in epi1])
    c2_ = np.array([tg.ca(n) for n in ep2 if n in tg.res])
    P(f"- Distance between the two epitopes in 5LJY: closest CA-CA {np.linalg.norm(c1[:, None] - c2_[None], axis=2).min():.1f} A; "
      f"centroid-centroid {np.linalg.norm(c1.mean(0) - c2_.mean(0)):.1f} A.")
    P()

    # ------------------------------------------------------------------ 5LJZ vs 5LJY
    P("## 6. Conformational check 5LJY vs 5LJZ (one protomer)")
    P()
    Hz, mz = hdr["5LJZ"], st["5LJZ"]
    zid = max(Hz["seqres"], key=lambda c: len(Hz["seqres"][c]))
    tz = Target(mz, Hz, zid)
    pz, mism_z, _, _ = map_to_ref(tz, ref)
    z2y = {n: c2p.get(c) for n, c in pz.items() if c2p.get(c) is not None}
    common = [(n, z2y[n]) for n in tz.resolved if n in z2y and z2y[n] in tg.res and tz.ca(n) is not None]
    ynum = [y for _, y in common]
    pre = np.array([tg.ca(y) for _, y in common])
    post = np.array([tz.ca(z) for z, _ in common])
    P(f"- 5LJZ chain {zid}: {len(tz.resolved)} resolved ({tz.resolved[0]}-{tz.resolved[-1]}); mismatches vs UniProt: "
      f"{', '.join(f'{a}{p}->{b}' for p, a, c, b in mism_z) or 'none'}; {len(common)} CA common with 5LJY "
      f"(matched through the UniProt construct numbering).")
    P(f"- Local superposition = all common CA within {LOCAL_RADIUS:.0f} A of any epitope CA in 5LJY, plain least-squares (no pruning) "
      "and also outlier-pruned (3 A); RMSDs reported over the neighbourhood and over the epitope CA only.")
    P()
    P("| Region | Neighbourhood CA | RMSD neighbourhood (A) | RMSD epitope CA (A) | max epitope CA dev (A) | pruned core CA | pruned core RMSD (A) | RMSD epitope CA, pruned fit (A) |")
    P("|---|---|---|---|---|---|---|---|")
    local_res = {}
    for name, ep in (("Epitope 1", list(epi1)), ("Epitope 2", ep2)):
        ei = [i for i, y in enumerate(ynum) if y in set(ep)]
        e_xyz = pre[ei]
        nb = np.array([np.linalg.norm(e_xyz - x, axis=1).min() <= LOCAL_RADIUS for x in pre])
        tf = kabsch(post[nb], pre[nb])
        tfp, mkp = iterative_fit(post[nb], pre[nb], stages=(6.0, 4.0, 3.0))
        dep = np.linalg.norm(apply(post[ei], tf) - pre[ei], axis=1)
        local_res[name] = dict(n_nb=int(nb.sum()), rmsd_nb=rmsd(apply(post[nb], tf), pre[nb]), rmsd_epi=rmsd(apply(post[ei], tf), pre[ei]),
                               max_epi=float(dep.max()), n_core=int(mkp.sum()),
                               rmsd_core=rmsd(apply(post[nb][mkp], tfp), pre[nb][mkp]),
                               rmsd_epi_pruned=rmsd(apply(post[ei], tfp), pre[ei]), n_epi=len(ei))
        r_ = local_res[name]
        P(f"| {name} ({r_['n_epi']} CA) | {r_['n_nb']} | {r_['rmsd_nb']:.2f} | {r_['rmsd_epi']:.2f} | {r_['max_epi']:.1f} | "
          f"{r_['n_core']} | {r_['rmsd_core']:.2f} | {r_['rmsd_epi_pruned']:.2f} |")
    P()
    P("Reading: compare the epitope RMSD with the pruned-core RMSD of its own neighbourhood. Similar values mean the epitope "
      "deforms no more than the surrounding domain; the 3.0 A resolution of 5LJY alone implies coordinate noise of several tenths of an A. "
      "No absolute pass/fail threshold is applied.")
    P()
    # supplementary: global rigid-body decomposition
    tf_all = kabsch(post, pre)
    groups = find_rigid_groups(pre, post, np.array(ynum))
    gid = np.full(len(common), -1)
    for k, g in enumerate(groups):
        gid[g["mask"]] = k
    disp = np.linalg.norm(apply(post, groups[0]["tf"]) - pre, axis=1)
    P(f"Supplementary - global view: a single superposition of all {len(common)} CA gives {rmsd(apply(post, tf_all), pre):.1f} A, so the "
      f"molecule moves as **{len(groups)} rigid groups** (CA deviation < {RIGID_CUTOFF} A, >= 20 residues):")
    P()
    P("| Group | N res | PDB ranges | CA RMSD pre/post (A) | Rotation vs RB1 (deg) | Epitope 1 res | Epitope 2 res |")
    P("|---|---|---|---|---|---|---|")
    for k, g in enumerate(groups):
        mem = [ynum[i] for i in np.where(g["mask"])[0]]
        P(f"| RB{k + 1} | {len(mem)} | {fmt_ranges(mem, gap=4, min_run=4)[0]} | {g['rmsd']:.2f} | {rot_angle(g['tf'], groups[0]['tf']):.0f} | "
          f"{sum(n in epi1 for n in mem)}/{len(epi1)} | {sum(n in ep2_set for n in mem)}/{len(ep2)} |")
    un = [ynum[i] for i in np.where(gid < 0)[0]]
    P(f"| none | {len(un)} | {fmt_ranges(un, gap=4, min_run=4)[0]} | - | - | {sum(n in epi1 for n in un)} | {sum(n in ep2_set for n in un)} |")
    P()
    with open(ROOT / "ca_displacement_5LJY_5LJZ.csv", "w") as f:
        f.write("pdb_5LJY,aa_5LJY,pdb_5LJZ,aa_5LJZ,disp_vs_RB1_A,rigid_group,epitope1,epitope2\n")
        for i, (z, y) in enumerate(common):
            f.write(f"{y},{tg.aa(y)},{z},{tz.aa(z)},{disp[i]:.2f},{'RB' + str(gid[i] + 1) if gid[i] >= 0 else 'none'},"
                    f"{int(y in epi1)},{int(y in ep2_set)}\n")

    # ------------------------------------------------------------------ PML
    pml = ROOT / "inspect.pml"

    def sel(name, nums):
        nums = sorted(set(nums))
        return f"select {name}, target and chain {target_cid} and resi {'+'.join(map(str, nums))}" if nums else f"# {name}: empty"

    pml.write_text("\n".join([
        "# inspect.pml - visual check of target / epitopes (generated by prep_target.py)",
        "reinitialize",
        "bg_color white",
        f"load {paths['5LJY'].as_posix()}, cplx",
        f"load {out_pdb.as_posix()}, target",
        "hide everything",
        f"show cartoon, cplx and chain {'+'.join(ab_cids)}",
        f"color marine, cplx and chain {vh}",
        f"color deepsalmon, cplx and chain {vl}",
        "show sticks, cplx and resn NAG",
        "color yellow, cplx and resn NAG",
        "show surface, target",
        "color grey70, target",
        sel("flank_loops", flanks),
        sel("glycan_cold", cold),
        sel("epi2", ep2),
        sel("epi1", epi1),
        "color orange, flank_loops",
        "color red, glycan_cold",
        "color cyan, epi2",
        "color green, epi1",
        sel("sequon_asn", [s_["pdb"] for s_ in seq_info if s_["pdb"]]),
        "show sticks, sequon_asn",
        "util.cnc sequon_asn",
        "set transparency, 0.15, target",
        "orient",
        "# legend: grey target | green Epitope 1 | cyan Epitope 2 | red glycan coldspots | orange residues flanking missing loops",
        "# overlapping selections: epitope 1 wins over epitope 2 over coldspots over flanks",
        ""]))

    # ------------------------------------------------------------------ JSON config
    def triple(nums):
        return {"pdb": sorted(int(n) for n in nums), "construct": sorted(int(p2c[n]) for n in nums),
                "uniprot": sorted(int(p2c[n] + UNI_OFF) for n in nums)}
    cfg.update({
        "target_chain": target_cid,
        "target_pdb_clean": "target_full_5LJY.pdb", "target_pdb_clean_1idx": "target_full_5LJY_1idx.pdb",
        "reference_fasta": "target_457.fasta",
        "resolved_pdb_range": [resolved[0], resolved[-1]], "n_resolved": len(resolved),
        "missing_loops_pdb": [list(g) for g in gaps], "loop_flanks_pdb": sorted(set(flanks)),
        "sequons": seq_info,
        "epitope1": triple(epi1), "epitope2": {**triple(ep2), "source_6Z06_chain": t6id,
                                               "source_6Z06_residues": [int(n) for n in src],
                                               "epitope_only_CA_rmsd": rmsd_e, "identity_at_epitope": id_e / len(pairs_ok)},
        "glycan_coldspots": triple(cold),
        "local_5LJZ_vs_5LJY": local_res,
        "rigid_groups_pdb": [{"name": f"RB{k + 1}", "residues": [int(ynum[i]) for i in np.where(g["mask"])[0]],
                              "rmsd": g["rmsd"]} for k, g in enumerate(groups)],
        "antibody": {"chains": ab_cids, "vh_chain": vh, "vl_chain": vl, "core_sequence": core, "core_length": len(core),
                     "cysteines_core": cys, "motifs": {k: [[p, m] for p, m in v] for k, v in flags.items()}},
        "parameters": {"contact_cutoff": CONTACT_CUTOFF, "glycan_radius": GLYCAN_RADIUS, "surface_rsasa": SURFACE_RSASA,
                       "local_radius": LOCAL_RADIUS},
    })
    (ROOT / "target_config.json").write_text(json.dumps(cfg, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))

    P("## 7. Files")
    P()
    P("`target_report.md`, `target_config.json`, `target_full_5LJY.pdb`, `target_full_5LJY_1idx.pdb`, `target_457.fasta`, "
      "`ref_scfv.fasta`, `inspect.pml`, `ca_displacement_5LJY_5LJZ.csv` (all in `gc_project/`).")
    text = "\n".join(OUT) + "\n"
    (ROOT / "target_report.md").write_text(text, encoding="utf-8")
    sys.stdout.reconfigure(encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
