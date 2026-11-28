# Boltz-2 positive-control calibration (L40S, 5 diffusion samples, seed 42, run `control_2611281742`)

Target = Gc residues 15-311 (297 aa, chain A); binder = chain B. "touched" = heavy atom within 4.5 A of the binder.
Best sample = highest i_pTM of 5; mean over the 5 samples in brackets. target pLDDT = mean CA B-factor of chain A.

| Run | Binder | MSA | i_pTM best (mean) | PAE min A (mean) | target pLDDT | Epitope-1 residues touched (best) | Hotspots touched (best) |
|---|---|---|---|---|---|---|---|
| A | scFv A5 core (real binder) | none | 0.908 (0.699) | 0.9 (5.8) | 86.6 | 22/24 | 8/8 |
| B | scFv A5 core | server, both chains | 0.861 (0.824) | 2.1 (2.9) | 94.7 | 21/24 | 8/8 |
| C | BoltzGen spec_3 (111 aa) | none | 0.657 (0.356) | 4.9 (12.6) | 76.7 | 5/24 (best i_pTM sample; sample 0: 15/24) | 1/8 (sample 0: 6/8) |
| D | spec_3 | server, target only (binder msa: empty) | 0.628 (0.510) | 4.9 (7.4) | 91.1 | **0/24 in all 5 samples** | **0/8 in all 5 samples** |

Findings
* The real scFv A5 docks on Epitope 1 in both modes with i_pTM 0.86-0.91, so the cropped target / no-MSA setup can score a true binder high
  (caveat: 5LJY is public since 2016 and may be in Boltz-2's training data).
* MSA raises target pLDDT (87 -> 95) and makes the 5 samples consistent for the real binder.
* For spec_3, MSA raises mean i_pTM (0.36 -> 0.51) but moves the binder OFF the epitope (0/8 hotspots): i_pTM alone is not a proof of binding at the site.
* i_pTM varies strongly between diffusion samples of the same sequence (spec_3: 0.15-0.66), whereas BoltzGen reported 0.133 for it.
* BoltzGen's refolding step (config/folding.yaml): no MSA, target_templates: true, 5 diffusion samples, 200 sampling steps, 3 recycles.
  Runs A and C are NOT identical to it (no template).
* Wall time per run: A 92 s, B 180 s, C 69 s, D 120 s.
