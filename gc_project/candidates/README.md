# Candidate lists (Hantaan Gc binders)

Both lists come from the 930 BoltzGen designs (see `../README_PIPELINE.md`). A design is listed only if it passes all of:

1. Gate A developability: 0 Cys, Ala <= 20 %, K+E <= 55 %, no homopolymer of 5 or more.
2. It binds Epitope 1 and/or Epitope 2 in its refolded BoltzGen complex (>= 2 tight or >= 3 full hotspots within 4.5 A).
3. It touches 0 of the 19 glycan coldspots.

| File | Designs | Content |
|---|---|---|
| `candidates_clean.csv` / `.fasta` | **39** | the above AND not Ig-like AND not ubiquitin-like |
| `candidates_flagged_ig_ubiquitin.csv` / `.fasta` | **200** | the above but flagged Ig-like (198) and/or ubiquitin-like (2): kept in case a good one hides in there |
| `cif/clean/`, `cif/flagged/` | 39 + 200 | refolded complexes (chain A = target 15-311, second chain = binder), file name = design name |

Clean list: 16 bind the epitope they were designed for, 23 bind the other one (`relation` = `intended` / `CROSS`); 14 were aimed at Epitope 1 and 25 at Epitope 2; 6 have i_pTM >= 0.50.
Flagged list: 102 intended, 98 CROSS; none has i_pTM >= 0.50.

Columns: `name, sequence, length, aimed_epitope, bound_site (E1/E2), relation, i_pTM, min_pae, n_coldspots (0 here), hot1/2_tight/full (hotspots touched), epi1/2_res_touched (residues of the 24 / 17 residue epitope touched), pI, GRAVY, pct_ala, pct_KE, id_scfv_max, id_ubiquitin, flag_ig_like, flag_ubiq_like, source, cif`.
Rows are ordered by i_pTM only to be stable; i_pTM is noisy and is **not** a ranking.

Caveats: structures are BoltzGen's own refolding, nothing is validated by another predictor or by experiment; Ig-like means > 35 % identity to scFv A5 VH/VL or framework motifs (a flag, not proof of a problem).

## Run pipelines on these lists

```powershell
git fetch; git checkout gc-project-code
pip install -r gc_project/requirements.txt
# e.g. rank by something else, or re-run the geometry on a subset:
python -I gc_project/run_cross_epitope_check.py --audit gc_project/gate1_audit_all_930.csv --out my_cross.csv
```

To send a list to Boltz-2 / ipSAE use the `sequence` column of the CSV (or the FASTA) as the binder and `../target_457.fasta` residues 15-311 as the target; the PDB numbering of the hotspots is in `../README_PIPELINE.md`.
Regenerate the lists: `python -I gc_project/make_candidate_lists.py` (needs `gate1_cross_epitope_check.csv`, `gate1_audit_all_930.csv` and `gate1_pass_cif`/the original CIFs).
