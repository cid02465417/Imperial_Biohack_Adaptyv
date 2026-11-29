# Boltz-2 + ipSAE on the Gc candidates (adapted from adaptyvbio/nipah_ipsae_pipeline)

Adaptyv scores each submission with Boltz-2 and ipSAE ([repo](https://github.com/adaptyvbio/nipah_ipsae_pipeline), MIT, commit 80e0d56). `ipsae.py` here is that file, unchanged.
This folder re-runs the same recipe for **Hantaan Gc** on Modal, for any list of binders (`name,sequence` CSV or FASTA).

## What is the same / what changed

| | Adaptyv notebook (Nipah) | Here (Gc) |
|---|---|---|
| Predictor | `boltz predict --write_full_pae` (Boltz-2) | same, Boltz 2.2.1 on an L40S, seed 42 |
| Chain A (target) | Nipah G + precomputed `nipah.a3m` | Gc residues 15-311 (297 aa, `../mosaic_inputs.json`) + `gc_target.a3m` |
| Chain B (binder) | your sequence, `msa: empty` | same (binder sequences never leave Modal) |
| Score | `ipsae.py ... 15 15` (PAE cutoff 15, distance cutoff 15) | same |
| Samples | 1 (model_0) | **5** per design (i_pTM is very noisy between samples); model_0 is reported too |
| Extra | | site check on every model (hotspots / 19 glycan coldspots), controls in every run |

`gc_target.a3m` was built once with Boltz's public MSA server (`--make-msa-only`): only the public Gc sequence was sent. 295 sequences (UniRef only; the small environmental part was not merged), NUL bytes removed (Boltz crashes on them).

## Run it

```powershell
pip install modal==1.6.4 biopython numpy ; modal setup          # once; choose the workspace with MODAL_PROFILE or --profile
# (gc_target.a3m is in the repo; rebuild it only if needed)
#   modal run gc_project/ipsae_pipeline/run_boltz_ipsae_modal.py --make-msa-only
modal run --detach gc_project/ipsae_pipeline/run_boltz_ipsae_modal.py --designs gc_project/candidates/candidates_clean.csv --mode both --run-id clean39
modal volume get gc-boltz-ipsae clean39 <local dir>
python -I gc_project/ipsae_pipeline/analyze_ipsae.py <local dir>/clean39 --list gc_project/candidates/candidates_clean.csv --out ipsae_clean39.csv
```

* `--mode msa` = Adaptyv-like (target MSA); `nomsa` = target single sequence; `both` runs both (2 jobs per design, about 70 s each on an L40S, all in parallel).
* Two shuffled copies of the first designs and the real scFv A5 are added as controls unless `--no-controls`. A scFv A5 control is a known real binder; shuffled controls show the floor.
* The Modal app needs `../../boltz_simple.py` (image + weights volume `boltz-models`, downloaded automatically on first use) next to the repo root.

## Reading the output (`analyze_ipsae.py`)

`ipsae_m0` = what the Adaptyv notebook would report; `ipsae_mean/best/min` over the 5 samples; `iptm_mean`; `on_site` = number of samples (of 5) that touch >= 2 tight or >= 3 full hotspots of epitope 1 or 2 and none of the coldspots; `site`; `coldspot_models`.
A good candidate has a high `ipsae_mean` **and** a high `on_site`: in our earlier calibration a design reached i_pTM 0.51 with the MSA while sitting on none of the hotspots.
Which exact ipSAE variant Adaptyv averages is not stated in their README; we report the `max` row of `ipsae.py` (best direction, `ipSAE`) and the binder-to-target direction (`ipsae_BtoA`).

## Caveats
* Nothing here is an experiment; Boltz-2 agreeing with BoltzGen (same family of model) is weaker evidence than an independent predictor.
* 5LJY has been public since 2016 and may be in Boltz-2's training data, which makes the scFv control optimistic.

## Validate any list in two steps (complex + monomer)

```powershell
modal run gc_project/ipsae_pipeline/run_boltz_ipsae_modal.py --designs list.csv --mode msa --no-controls --run-id myrun
modal run gc_project/ipsae_pipeline/run_boltz_monomer_modal.py --designs list.csv --run-id myrun_mono
modal volume get gc-boltz-ipsae myrun <dir1> ; modal volume get gc-boltz-ipsae-mono myrun_mono <dir2>
python -I gc_project/ipsae_pipeline/validate_candidates.py --candidates list.csv --complex-dir <dir1>/myrun --mono-dir <dir2>/myrun_mono --out validated.csv
```
`validate_candidates.py` merges both tests (ipSAE mean/std/max, models on epitope, coldspots, monomer pLDDT, free-vs-bound RMSD) and flags `pass_all`
(models_on_epitope >= 3, 0 coldspots in the best model, monomer pLDDT >= 0.80, RMSD < 4 A). The gates do not look at ipSAE: read both.
Paths with `|` or `:` mangled by Git Bash were the cause of an earlier bug: pass paths as separate arguments.
