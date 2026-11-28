"""Turn a BoltzGen run (local folder or one downloaded from Modal/Tamarind) into the candidates table that run_gate1_audit.py reads.

    python -I gc_project/make_master_from_boltzgen.py --run-dir <boltzgen output folder> --epitope epitope1 --prefix friendA --out friendA_master.csv

<run-dir> must contain final_ranked_designs/all_designs_metrics.csv and the refolded complexes final_ranked_designs/final_<N>_designs/rank*_<id>.cif
(for Tamarind: the job folder; for Modal: `modal volume get <volume> <run>/<worker> <dir>`). --epitope says which site the batch was designed for
(it only selects the hotspot list used by the geometry gate; the cross-epitope check tests both sites anyway).
Then:  python -I gc_project/run_gate1_audit.py --master friendA_master.csv --cif-root <folder holding the cif_path files> --tag friendA
"""
import argparse
import csv
import json
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--run-dir", required=True)
ap.add_argument("--epitope", required=True, choices=["epitope1", "epitope2"])
ap.add_argument("--prefix", required=True, help="short name of the batch, used in design names")
ap.add_argument("--out", required=True)
ap.add_argument("--absolute-paths", action="store_true", help="write absolute cif_path (default: relative to --run-dir's parent... use with --cif-root)")
a = ap.parse_args()

run = Path(a.run_dir)
metrics = next((p for p in (run / "final_ranked_designs" / "all_designs_metrics.csv", run / "all_designs_metrics.csv") if p.exists()), None)
assert metrics, f"all_designs_metrics.csv not found under {run}"
rows = []
for r in csv.DictReader(open(metrics, newline="", encoding="utf-8")):
    did = r["id"]
    allhits = sorted((run / "final_ranked_designs").glob(f"**/rank*_{did}.cif"))
    # prefer the refolded complex (target + design predicted together); fall back to the pre-refolding backbone
    hits = [h for h in allhits if "before_refolding" not in h.parts] or allhits
    assert hits, f"no complex .cif found for {did} (only the top-N budget designs have a rank*.cif)"
    cif = str(hits[0].resolve()) if a.absolute_paths else str(hits[0].relative_to(run)).replace("\\", "/")
    seq = r["designed_chain_sequence"]
    keep = {k: r[k] for k in ("design_to_target_iptm", "min_design_to_target_pae", "design_ptm", "pass_filters", "final_rank") if k in r}
    rows.append({"name": f"{a.prefix}_{did}", "sequence": seq, "epitope": a.epitope, "length": len(seq), "n_cys": seq.count("C"),
                 "i_pTM": r["design_to_target_iptm"], "min_pae": r["min_design_to_target_pae"], "source": a.prefix, "cif_path": cif, "metrics": json.dumps(keep)})
with open(a.out, "w", newline="", encoding="utf-8") as f:
    wr = csv.DictWriter(f, fieldnames=["name", "sequence", "epitope", "length", "n_cys", "i_pTM", "min_pae", "source", "cif_path", "metrics"])
    wr.writeheader()
    wr.writerows(rows)
print(f"wrote {a.out}: {len(rows)} designs; cif_path is relative to {run if not a.absolute_paths else '(absolute)'}")
