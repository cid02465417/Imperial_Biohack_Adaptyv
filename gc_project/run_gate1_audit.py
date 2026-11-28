"""Gate 1 audit of all BoltzGen designs (CPU only, sequential hard gates, no composite score).

    .venv\\Scripts\\python.exe -I gc_project\\run_gate1_audit.py

Inputs : boltzgen_master_raw.csv (built here from the batch CSVs + Tamarind tables if missing) and the local refolded complexes (.cif).
Gate A  developability (pass/fail): n_cys == 0, pct_ala <= 20, pct_KE <= 55, no homopolymer >= 5; pI and GRAVY informational.
Gate B  geometry on the refolded complex (pass/fail): heavy-atom distance <= 4.5 A between the binder and target residues (PDB numbering),
        n_hotspots_tight >= 2 OR n_hotspots_full >= 3, AND n_coldspots_touched == 0.
Flags   informational only: flag_ig_like (>35 % of the design identical to scFv A5 VH/VL in the best local alignment, or Ig FR motifs),
        flag_ubiq_like (>40 % identical to ubiquitin).  'identity' = identical aligned positions / design length (BLOSUM62 local alignment).
Tiers   for Boltz-2: Tier 1 = Gate A+B and i_pTM >= 0.50; Tier 2 = Gate A+B and 0.35 <= i_pTM < 0.50 (i_pTM = BoltzGen design_to_target_iptm).
Outputs : gate1_audit_all_930.csv, gate1_tier1_for_boltz2.csv, gate1_tier2_for_boltz2.csv
"""
import csv
import json
import re
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser, PDBParser
from Bio.SeqUtils import ProtParamData
from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
from Bio.SeqUtils.ProtParam import ProteinAnalysis

ROOT = Path(__file__).resolve().parent
CIF_ROOT = ROOT                      # base folder for the relative cif_path column of the master table (--cif-root)
MR = ROOT / "modal_results"
CUT = 4.5
HOT_TIGHT = {"epitope1": [95, 97, 100, 102], "epitope2": [67, 68, 148, 150, 195]}                     # = hotspots_tight.json (used by every batch)
HOT_FULL = {"epitope1": [85, 94, 95, 97, 100, 102, 137, 139], "epitope2": [65, 67, 68, 69, 147, 148, 150, 152, 193, 194, 195]}
COLD = [34, 191, 203, 204, 207, 273, 274, 277, 278, 280, 282, 283, 284, 292, 294, 296, 297, 298, 299]
UBIQ = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG"
IG_MOTIFS = [re.compile(r"FG.GTKL"), re.compile(r"WG.GTLV")]
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L",
       "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
REF = "".join((ROOT / "target_457.fasta").read_text().splitlines()[1:])                              # construct number == PDB number
_core = "".join((ROOT / "ref_scfv.fasta").read_text().split(">")[1].splitlines()[1:])
SCFV = {"VH": _core[:113], "VL": _core[129:]}
CROP = [(r.id[1], AA3.get(r.get_resname(), "X")) for r in PDBParser(QUIET=True).get_structure("c", str(ROOT / "target_crop_15_311.pdb"))[0]["A"]]


# ------------------------------------------------------------------ master table
def find_cif(folder: Path, did: str):
    hits = sorted(folder.glob(f"rank*_{did}.cif"))
    return str(hits[0].relative_to(ROOT)).replace("\\", "/") if hits else ""


def build_master(out: Path):
    rows = []
    for batch, csvname in (("modal_b1", "boltzgen_modal_batch1_raw.csv"), ("modal_b2", "boltzgen_modal_batch2_raw.csv")):
        for r in csv.DictReader(open(ROOT / csvname, newline="", encoding="utf-8")):
            m = json.loads(r["metrics"])
            name = r["name"][3:] if batch == "modal_b2" else r["name"]
            w, did = name.split("_spec_")[0], "spec_" + name.split("_spec_")[1]
            if batch == "modal_b1":
                cif = find_cif(MR / "old_workspace_full_2611281758" / w / "final_ranked_designs" / "final_50_designs", did) or \
                      find_cif(MR / "resume_results" / w / "final_ranked_designs" / "final_50_designs", did)
            else:
                cif = find_cif(MR / "batch2" / w / "final_ranked_designs" / "final_25_designs", did)
            rows.append({"name": r["name"], "sequence": r["sequence"], "epitope": r["epitope"], "length": r["length"], "n_cys": r["n_cys"],
                         "i_pTM": m["design_to_target_iptm"], "min_pae": m["min_design_to_target_pae"], "source": batch, "cif_path": cif, "metrics": r["metrics"]})
    for job, short, n in (("gc-tamarind-boltzgen-epi1", "epi1_15", 15), ("gc-tamarind-boltzgen-epi2", "epi2_15", 15),
                          ("gc-tamarind-boltzgen-epi1-n50", "epi1_50", 50), ("gc-tamarind-boltzgen-epi2-n50", "epi2_50", 50)):
        for r in csv.DictReader(open(MR / "tamarind_metrics" / f"{short}.csv", newline="", encoding="utf-8")):
            s = r["designed_chain_sequence"]
            keep = {k: r[k] for k in ("design_to_target_iptm", "min_design_to_target_pae", "design_ptm", "pass_filters", "final_rank") if k in r}
            cif = str((MR / "tamarind_structures" / job / "final_ranked_designs" / f"final_{n}_designs" / f"rank{int(float(r['final_rank'])):02d}_{r['id']}.cif").relative_to(ROOT)).replace("\\", "/")
            rows.append({"name": f"tam_{short}_{r['id']}", "sequence": s, "epitope": "epitope1" if "epi1" in short else "epitope2", "length": len(s), "n_cys": s.count("C"),
                         "i_pTM": r["design_to_target_iptm"], "min_pae": r["min_design_to_target_pae"], "source": "tamarind", "cif_path": cif, "metrics": json.dumps(keep)})
    with open(out, "w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=["name", "sequence", "epitope", "length", "n_cys", "i_pTM", "min_pae", "source", "cif_path", "metrics"])
        wr.writeheader()
        wr.writerows(rows)
    return rows


# ------------------------------------------------------------------ gates
def developability(seq):
    n = len(seq)
    pct_ala = 100 * seq.count("A") / n
    pct_ke = 100 * (seq.count("K") + seq.count("E")) / n
    homo = max(len(m.group(0)) for m in re.finditer(r"(.)\1*", seq))
    pi = IsoelectricPoint(seq).pi()
    gravy = ProteinAnalysis(seq).gravy()
    ok = seq.count("C") == 0 and pct_ala <= 20.0 and pct_ke <= 55.0 and homo < 5
    return {"n_cys": seq.count("C"), "pct_ala": round(pct_ala, 1), "pct_KE": round(pct_ke, 1), "max_homopolymer": homo,
            "pI": round(pi, 2), "GRAVY": round(gravy, 3), "dev_pass": ok}


def heavy(res):
    return np.array([a.coord for a in res if a.element not in ("H", "D")])


def geometry(cif_path, epitope):
    s = MMCIFParser(QUIET=True).get_structure("d", str(CIF_ROOT / cif_path))[0]
    chains = sorted(s, key=lambda c: -sum(1 for r in c if r.id[0] == " "))
    tgt, bnd = chains[0], chains[1]                                  # target = longest chain (271 resolved residues), binder = the other
    tres = [r for r in tgt if r.id[0] == " "]
    need = sorted(set(HOT_FULL[epitope]) | set(COLD))
    direct = {r.id[1]: r for r in tres}
    ok_direct = sum(n in direct and AA3.get(direct[n].get_resname(), "X") == REF[n - 1] for n in need)
    if ok_direct >= len(need) - 1:
        status, mp = "direct", direct
    elif len(tres) == len(CROP) and all(AA3.get(r.get_resname(), "X") == a for r, (_, a) in zip(tres, CROP)):
        status, mp = "by_order", {n: r for r, (n, _) in zip(tres, CROP)}
    else:
        return {"n_hotspots_tight": -1, "n_hotspots_full": -1, "n_coldspots_touched": -1, "numbering": "UNVERIFIED", "geom_pass": False}
    bxyz = np.array([a.coord for a in bnd.get_atoms() if a.element not in ("H", "D")])

    def touched(ids):
        return [n for n in ids if n in mp and np.linalg.norm(heavy(mp[n])[:, None] - bxyz[None], axis=2).min() <= CUT]
    t, f, c = touched(HOT_TIGHT[epitope]), touched(HOT_FULL[epitope]), touched(COLD)
    return {"n_hotspots_tight": len(t), "n_hotspots_full": len(f), "n_coldspots_touched": len(c), "numbering": status,
            "geom_pass": (len(t) >= 2 or len(f) >= 3) and len(c) == 0}


_al = Align.PairwiseAligner()
_al.substitution_matrix = substitution_matrices.load("BLOSUM62")
_al.mode, _al.open_gap_score, _al.extend_gap_score = "local", -10.0, -0.5


def identity(seq, ref):
    a = _al.align(seq, ref)[0]
    same = sum(1 for (ts, te), (qs, _) in zip(*a.aligned) for i in range(te - ts) if seq[ts + i] == ref[qs + i])
    return same / len(seq)


def flags(seq):
    id_vh, id_vl, id_ub = identity(seq, SCFV["VH"]), identity(seq, SCFV["VL"]), identity(seq, UBIQ)
    motif = any(m.search(seq) for m in IG_MOTIFS)
    return {"id_scfv_max": round(max(id_vh, id_vl), 3), "id_ubiquitin": round(id_ub, 3),
            "flag_ig_like": bool(max(id_vh, id_vl) > 0.35 or motif), "flag_ubiq_like": bool(id_ub > 0.40)}


def main():
    import argparse
    global CIF_ROOT
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--master", default=str(ROOT / "boltzgen_master_raw.csv"),
                    help="candidates table: name,sequence,epitope(epitope1|epitope2),length,n_cys,i_pTM,min_pae,source,cif_path (see make_master_from_boltzgen.py)")
    ap.add_argument("--cif-root", default=str(ROOT), help="folder that the relative cif_path column is resolved against (absolute cif_path also works)")
    ap.add_argument("--tag", default="all_930", help="suffix of the output files; 'all_930' keeps the original file names")
    ap.add_argument("--out-dir", default=str(ROOT))
    a = ap.parse_args()
    CIF_ROOT, out_dir, tag = Path(a.cif_root), Path(a.out_dir), a.tag
    master = Path(a.master)
    rows = build_master(master) if (not master.exists() and master.name == "boltzgen_master_raw.csv") else list(csv.DictReader(open(master, newline="", encoding="utf-8")))
    print(f"master: {len(rows)} designs, {len({r['sequence'] for r in rows})} unique sequences, missing CIF: {sum(1 for r in rows if not r['cif_path'] or not (CIF_ROOT / r['cif_path']).exists())}")
    out = []
    for r in rows:
        seq, epi = r["sequence"], r["epitope"]
        rec = {"name": r["name"], "source": r["source"], "epitope": epi, "length": len(seq), "sequence": seq,
               "i_pTM": round(float(r["i_pTM"]), 3), "min_pae": round(float(r["min_pae"]), 2)}
        rec.update(developability(seq))
        rec.update(geometry(r["cif_path"], epi))
        rec.update(flags(seq))
        rec["gate1_pass"] = bool(rec["dev_pass"] and rec["geom_pass"])
        rec["tier"] = ("1" if rec["i_pTM"] >= 0.50 else "2" if rec["i_pTM"] >= 0.35 else "") if rec["gate1_pass"] else ""
        rec["cif_path"] = r["cif_path"]
        out.append(rec)
    cols = list(out[0].keys())
    sfx = "" if tag == "all_930" else f"_{tag}"
    for fn, sel in ((f"gate1_audit_{tag}.csv", out),
                    (f"gate1_tier1_for_boltz2{sfx}.csv", sorted([x for x in out if x["tier"] == "1"], key=lambda x: -x["i_pTM"])),
                    (f"gate1_tier2_for_boltz2{sfx}.csv", sorted([x for x in out if x["tier"] == "2"], key=lambda x: -x["i_pTM"]))):
        with open(out_dir / fn, "w", newline="", encoding="utf-8") as f:
            wr = csv.DictWriter(f, fieldnames=cols)
            wr.writeheader()
            wr.writerows(sel)
    # ---- funnel
    dev = [x for x in out if x["dev_pass"]]
    geo = [x for x in dev if x["geom_pass"]]
    t1 = [x for x in out if x["tier"] == "1"]
    t2 = [x for x in out if x["tier"] == "2"]
    print("\nFUNNEL (sequential hard gates; informational flags never reject)")
    print(f"  all designs                              : {len(out)}")
    print(f"  Gate A developability                    : {len(dev)}  (fail: Cys {sum(x['n_cys'] > 0 for x in out)}, Ala>20% {sum(x['pct_ala'] > 20 for x in out)}, "
          f"K+E>55% {sum(x['pct_KE'] > 55 for x in out)}, homopolymer>=5 {sum(x['max_homopolymer'] >= 5 for x in out)}; a design can fail several)")
    print(f"  Gate B geometry (on top of Gate A)       : {len(geo)}  (geometry alone, all designs: {sum(x['geom_pass'] for x in out)}; "
          f"numbering UNVERIFIED: {sum(x['numbering'] == 'UNVERIFIED' for x in out)}; touching a coldspot: {sum(x['n_coldspots_touched'] > 0 for x in out)})")
    print(f"  Gate 1 passed                            : {len(geo)}")
    for lab, T in (("Tier 1 (i_pTM >= 0.50)", t1), ("Tier 2 (0.35 <= i_pTM < 0.50)", t2)):
        e1, e2 = sum(x["epitope"] == "epitope1" for x in T), sum(x["epitope"] == "epitope2" for x in T)
        print(f"  {lab:40}: {len(T)}  [Epi1 {e1} / Epi2 {e2}] | Ig-like {sum(x['flag_ig_like'] for x in T)} | ubiquitin-like {sum(x['flag_ubiq_like'] for x in T)}")
    print(f"  (i_pTM >= 0.50 among all 930: {sum(x['i_pTM'] >= 0.5 for x in out)}; of those, pass Gate A {sum(x['i_pTM'] >= 0.5 and x['dev_pass'] for x in out)}, "
          f"pass geometry {sum(x['i_pTM'] >= 0.5 and x['geom_pass'] for x in out)})")
    print("\nTIER 1 TABLE")
    print(f"{'name':30} {'src':8} {'epi':4} {'len':>3} {'iPTM':>5} {'PAE':>5} {'hot_t':>5} {'hot_f':>5} {'cold':>4} {'%A':>5} {'%KE':>5} {'pI':>5} {'GRAVY':>6} Ig Ub")
    for x in sorted(t1, key=lambda x: -x["i_pTM"]):
        print(f"{x['name']:30} {x['source']:8} {x['epitope'][-1]:>4} {x['length']:>3} {x['i_pTM']:>5.2f} {x['min_pae']:>5.1f} {x['n_hotspots_tight']:>5} "
              f"{x['n_hotspots_full']:>5} {x['n_coldspots_touched']:>4} {x['pct_ala']:>5.1f} {x['pct_KE']:>5.1f} {x['pI']:>5.2f} {x['GRAVY']:>6.2f} "
              f"{'Y' if x['flag_ig_like'] else '-':>2} {'Y' if x['flag_ubiq_like'] else '-':>2}")


if __name__ == "__main__":
    main()
