# BoltzGen batch 1 (Modal, 8 x H100, run `full_2611281758`, 17:58-18:35 on 2026-11-28)

Spec: `5LJY.cif` chain A, `include res_index 15..311`, tight hotspots (epitope 1: 95,97,100,102; epitope 2: 67,68,148,150,195),
`not_binding` = 19 glycan coldspots, binder 80-120 aa, `protocol protein-anything`, `--inverse_fold_avoid C`, 50 designs per worker.

* 5 of 8 workers finished (epitope1_w1, w3, w4, epitope2_w3, w4): 250 designs with full metrics -> `../../boltzgen_modal_batch1_raw.csv`.
* 3 workers (epitope1_w2, epitope2_w1, epitope2_w2) stopped before the analysis/filtering step (backbones 50/50 and refolded complexes 49-50/50 exist on the
  Modal volume and were downloaded locally; no metrics were computed for them).
* Epitope 1: 150 designs, i_pTM >= 0.5 for 7 (max 0.814); epitope 2: 100 designs, i_pTM >= 0.5 for 4 (max 0.620). All 250: 0 Cys, 80-120 aa, unique.
* `top_i_pTM_ge_0.5_cif/`: the refolded complexes of those 11 designs (i_pTM = BoltzGen `design_to_target_iptm`). The other ~258 MB of structures are not in git.

## Update 19:08 - batch 1 completed
The 3 workers that stopped before the analysis step (epitope1_w2, epitope2_w1, epitope2_w2) were resumed in the second Modal workspace with
`boltzgen run --reuse` (their folders were re-uploaded; backbones and refolds were reused, only analysis and filtering ran, about 7.5 min on 1 H100 each).
`../../boltzgen_modal_batch1_raw.csv` now holds all 8 workers = 400 designs with metrics.
