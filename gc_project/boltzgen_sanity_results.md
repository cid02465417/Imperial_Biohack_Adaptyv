# BoltzGen sanity check (epitope 1, 4 designs, H100, run `sanity_2611281730`)

Setup: 5LJY.cif chain A `include res_index 15..311`, hotspots 85,94,95,97,100,102,137,139, `not_binding` = the 19 glycan coldspots,
binder 80..120 aa, `protocol protein-anything`, `--inverse_fold_avoid C`. Total wall time 310 s (4 designs), return code 0, 0 failed predictions.
Numbering check: hotspot residue letters match at the PDB numbers in the output (PDB numbers kept, no shift).

| design | len | Cys | hotspots touched (<4.5 A) | coldspots touched | design_to_target_iptm | min_design_to_target_pae |
|---|---|---|---|---|---|---|
| spec_1 | 81 | 0 | 0/8 | 3/19 | 0.167 | 17.8 |
| spec_3 | 111 | 0 | 7/8 | 0/19 | 0.133 | 21.2 |
| spec_0 | 87 | 0 | 0/8 | 2/19 | 0.125 | 21.2 |
| spec_2 | 89 | 0 | 0/8 | 0/19 | 0.119 | 23.7 |

**Result: FAIL of the agreed criterion (80-120 aa, hotspot contact, i_pTM >= 0.5): 0 of 4 designs reach i_pTM 0.5 (max 0.167).**
Sequence check: spec_1 is 72/73 aligned identical to ubiquitin (89% of the design); spec_3 is 49% identical to the VL of scFv A5 (an Ig-like fold).
The 8-worker run was NOT launched.
