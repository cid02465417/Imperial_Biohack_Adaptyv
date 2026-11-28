# gc_project - target prep and BindCraft2 on Modal

Added alongside the existing `scripts/` and `modal_apps/` (nothing there was changed). Run from this folder, in order:

1. `python -I prep_target.py` (needs biopython, numpy). Downloads 5LJY / 5LJZ / 6Z06 into `data/` and UniProt P08668, then writes
   `target_report.md`, `target_config.json`, `target_457.fasta`, `ref_scfv.fasta`, `target_full_5LJY.pdb`,
   `target_full_5LJY_1idx.pdb`, `inspect.pml`. Reports: sequons in 3 numberings, Epitope 1 (5LJY, scFv A5),
   Epitope 2 (mapped from 6Z06 / Fab 4G2), glycan coldspots, local 5LJY-vs-5LJZ CA RMSD, scFv motif/Cys flags.
2. `python -I crop_target.py` -> `target_crop_15_311.pdb` (chain A 15-311, 271 residues) and checks that every hotspot/coldspot exists.
3. `modal run run_bindcraft_modal.py --smoke-test` (1 worker, 2 designs, epitope 1), then `--full` (10 workers) only after the smoke test is checked,
   then `--download --run-id <id>` to write `bindcraft_raw.csv`.

## Status (honest)
* `prep_target.py` and `crop_target.py`: run and cross-checked (epitope 1 recomputed with NeighborSearch; sequence vs UniProt).
* `run_bindcraft_modal.py`: written and syntax-checked; the smoke test had started on an A100-80GB but **had not finished when this was committed**,
  so the pipeline is not yet verified end to end. `--full` has never been run.
* BindCraft2 (github.com/PacesaLab/BindCraft2, pinned to commit b972681) has no `omit_AAs` key (Cys excluded via `aa_bias {"C": 0}`)
  and no SolubleMPNN (only `mpnn_variant` neutral/negative/positive). Its license is source-available and restricts hosting it as a service to third parties.
* Numbering: this folder's hotspots/coldspots are PDB numbering of 5LJY chain A, equal to the construct numbering; UniProt = PDB + 648.

## Input files included in this folder (so the prompts can be run without regenerating anything)
* `target_457.fasta` - UniProt P08668 residues 649-1105 (457 aa). Residues 15-311 of it (297 aa) are the Tamarind Mosaic target (`mosaic_inputs.json`).
* `target_crop_15_311.pdb` - 5LJY chain A residues 15-311 (271 resolved residues), read by `run_bindcraft_modal.py`.
* `target_full_5LJY.pdb` - cleaned 5LJY chain A, read by `crop_target.py`.
* `ref_scfv.fasta`, `target_report.md`, `target_config.json` - scFv A5 sequences and the full analysis (numbering, Epitope 1/2, coldspots).
* `tamarind_jobs.json` / `tamarind_jobs.md` - what was submitted to Tamarind and what the tools could not do.

These live on the branch `gc-project-code` (not on `main`): `git fetch && git checkout gc-project-code`.

**Full pipeline, scripts in order, how to re-run the audit on your own candidates, and the two candidate lists (39 clean + 200 flagged): see `README_PIPELINE.md` and `candidates/README.md`.**
