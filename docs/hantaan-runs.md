# Hantaan Gc cross-team BoltzGen runs (5LJY, two epitopes)

Specs: `specs/hantaan_e1_a5.yaml`, `specs/hantaan_e2_p4g2.yaml`
(generated and verified by `scripts/make_hantaan_specs.py`).

| | Run 1 | Run 2 |
|---|---|---|
| Site | scFv A5 | mapped 6Z06 / P-4G2 |
| `binding` (chain A) | 85,94,95,97,100,102,137,139 | 65,67,68,69,147,148,150,152,193,194,195 |
| Shared `not_binding` | 19 residues around glycan N280 (34 … 299), **not** `all`, no 86/90/107/129 | same |

Common: target `5LJY.cif` chain A, `include res_index: 15..311`; binder
`sequence: 80..120`; 100–200 designs per epitope.

## Why numbering is safe here

`5LJY.cif` carries `entity_poly_seq`, so BoltzGen builds chain A from residue 1.
`include` is a mask, not a re-index, so `binding`, `not_binding` and
`res_index` all share one numbering = PDB = auth = label_seq_id. The generator
checks every residue's presence and `label_seq_id == auth_seq_id`, and that
A280 is Asn (the N928 sequon).

## Seeds

BoltzGen 0.3.2 has **no seed option** in its CLI or design config (the only
`seed` uses are in training and the filter step). Runs are unseeded, so
separate runs already differ from ours. We cannot enforce `seed >= 1000`; to
compare against the other team's designs, deduplicate on sequence.

## Cysteine

Filtered post-hoc: `generated.csv` has an `n_cys` column; keep `n_cys == 0`.
BoltzGen 0.3.2 *does* have a per-residue `residue_constraints: disallowed`
key; `make_hantaan_specs.py --no-cys` emits it. It is off by default (agreed
approach) and untested on a GPU.

## Order of operations (GPU required — not run in the authoring session)

```bash
python3 -I scripts/make_hantaan_specs.py
boltzgen check specs/hantaan_e1_a5.yaml

# 4 test designs, Epitope 1
modal run modal_apps/boltzgen_design.py --spec specs/hantaan_e1_a5.yaml \
    --target data/target/5LJY.cif --run-name hantaan_e1_test \
    --num-designs 4 --budget 4 --out-csv designs/hantaan_e1_test.csv
```

Sanity gate, per design — at least one must pass (contact + i_pTM >= 0.5):

```bash
python3 -I scripts/sanity_check_design.py DESIGN.cif --binder B --hotspots e1 \
    --confidence CONFIDENCE.json --min-iptm 0.5
```

`--steps design inverse_folding` (our default) writes no refolding confidence,
so i_pTM comes from scoring the designs with `modal_apps/boltz_score.py`
(Boltz-2), or from running with `--full-pipeline`. Binder chain id and the
target chain's numbering in output CIFs are unverified: the checker refuses to
pass if the target residues' identities disagree with 5LJY.

Then the full batches (100–200 each):

```bash
modal run modal_apps/boltzgen_design.py --spec specs/hantaan_e1_a5.yaml \
    --target data/target/5LJY.cif --run-name hantaan_e1 --num-designs 200 --budget 100
modal run modal_apps/boltzgen_design.py --spec specs/hantaan_e2_p4g2.yaml \
    --target data/target/5LJY.cif --run-name hantaan_e2 --num-designs 200 --budget 100
```
