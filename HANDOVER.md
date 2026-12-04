# Handover: BoltzGen runs, Boltz-2/ipSAE scoring, and audit of both design sets

Branch: `boltzgen-pipeline` (PR #1 into `main`). Everything below is reproducible from it.
Your `gc-project-code` work is untouched; I only read from it.

This is the Boltz-2 / ipSAE validation your `README_PIPELINE.md` lists as
"next step, handled by a teammate", plus an independent BoltzGen run against
both epitopes.

---

## 1. Read this first: the target construct changes your conclusions

**Scoring against the full 457-residue ectodomain is wrong, and your 15-311 crop
is right.** I found this the hard way, by running scFv A5 through my pipeline as
a positive control:

| scFv A5 core (real, crystallographic binder) | i_pTM | ipSAE |
|---|---|---|
| vs full 457-aa ectodomain | **0.13** | **0.000** |
| vs 15-311 crop | **0.64** | 0.098 |
| your control, crop, no MSA, best of 5 | 0.908 | - |

A known binder scores "no interface" against the full-length construct. The
likely mechanism is physical rather than numerical: epitope 1 is in domain II,
and domain III (~320-414) rotates ~140 degrees between the pre- and post-fusion
conformations (measured in `scripts/verify_conformation.py` on this branch).
On a full-length monomer, Boltz-2 can fold domain III back over the A5 site and
bury it.

Consequences:

* My first 302 scores were computed full-length and are discarded. Re-scored on
  the crop, only **6 of the top 10 survived, in a different order**.
* Anything either of us scores from here uses the crop. `modal_apps/boltz_score.py`
  now takes `--target-crop 15-311`.
* Your control run was the thing that made this detectable. Keep doing positive
  controls; mine would have shipped a silently broken ranking without it.

---

## 2. Your clean/flagged split is inverted on interface quality

I scored all 239 of your candidates (`candidates_clean.csv` +
`candidates_flagged_ig_ubiquitin.csv`) with Boltz-2 + ipSAE. 236 completed;
3 containers were preempted.

| list | n | best ipSAE | > 0.3 | nonzero |
|---|---|---|---|---|
| clean | 39 | 0.334 | 1 | 38 % |
| flagged (Ig/ubiquitin-like) | 197 | **0.541** | 11 | 35 % |

**All eight of your top-scoring designs come from the flagged list.** This is
mechanistically unsurprising - the immunoglobulin fold is nature's binding
scaffold, so "looks like an antibody" correlates with "forms a good interface".

So the flag is meaningful for novelty and IP, but it is **not** a quality filter,
and `candidates_clean.csv` is the weaker of the two lists to submit from. I would
not drop the flagged designs.

(Scored full-length, so treat the absolute values as indicative. The
clean-vs-flagged comparison is internally consistent: identical setup both sides.)

---

## 3. The VHH gate you flagged as missing

Your `README_PIPELINE.md` notes the VHH run is "not audited; Gate A (0 Cys)
would reject them: use a VHH-specific gate". I needed one, so:

> **VHH gate** = Gate A with the 0-Cys rule replaced by **exactly 2 cysteines**
> (the canonical C22-C96 framework disulfide, and nothing extra).
> `pct_ala <= 20`, `pct_KE <= 55`, `max_homopolymer < 5` all unchanged.

It admitted 178 of my 178 nanobodies, and **59 of my final 82 candidates are
nanobodies** - so without it I would have thrown away most of my usable output.
Your `boltzgen_vhh_raw.csv` (100 VHH) can be audited the same way.

One caveat: **every VHH is flagged Ig-like by definition.** The flag was
calibrated against de novo miniproteins and carries no information for VHHs.
It stays informative for miniproteins - 43 of my 124 were flagged.

---

## 4. What I ran

BoltzGen on Modal, both epitopes, both formats, using your epitope definitions
(identical residue lists; I re-verified them independently against 5LJZ -
all resolved, `label_seq_id == auth_seq_id`, identities matching).

| track | spec | n generated |
|---|---|---|
| ep1_mini | epitope 1, best 22 A sub-patch (centred Y744) | 100 |
| ep2_mini | epitope 2, best 22 A sub-patch (centred D715) | 85 |
| ep1_nb | epitope 1, full site, `nanobody-anything` | 100 |
| ep2_nb | epitope 2, full site, `nanobody-anything` | 100 |

Differences from your setup worth knowing:

* **Target 5LJZ** (1.6 A, 410 residues resolved) rather than 5LJY (3.0 A, 374).
  Numbering is identical between them, so the two design sets are directly
  comparable.
* **Nanobodies via scaffold files**, which is the only way BoltzGen builds a VHH:
  `nanobody-anything` alone just changes cysteine handling and metrics, it does
  not produce an Ig fold from a length range. I vendored BoltzGen's four
  clinical-stage scaffolds (7eow caplacizumab, 7xl0 vobarilizumab, 8coh
  gefurulimab, 8z8v ozoralizumab) into `data/scaffolds/nanobody/` and verified
  each CDR `res_index` window lands on real CDRs in its own CIF.
* **`--inverse_fold_avoid C`** on the miniproteins: 0 of 85 carry a cysteine,
  against 8 of 20 before I added it. Your Gate A pass rate was 717/930 (77 %);
  mine was 119/124 miniproteins (96 %) because cysteines are removed at
  generation rather than filtered afterwards. Cheap win for your next batch.

**Zero sequences are shared between your 239 and my 82.** The two sets are fully
independent, so combining them is additive.

---

## 5. Results

### Funnel (my 302 scored designs, through your audit scripts unmodified)

```
all designs                                302
Gate A developability                      119   (178 fail on Cys = all nanobodies)
Gate B geometry (alone, all designs)        38
touching a glycan coldspot                  49
cross-epitope "good" (binds E1/E2, 0 cold)  82   <- the candidate set
```

### Where the designs actually bind (your `run_cross_epitope_check.py`)

```
binds neither      210
binds E1 intended   29      binds E1 CROSS   34
binds E2 intended   10      binds E2 CROSS   14
```

**71 % bind neither epitope** despite the `binding:` restraint, and **48 of 87
binders land on the epitope they were not aimed at** - close to your own
118/121 split, so this is a property of the method, not of either run. The
restraint biases generation; it does not pin the site.

This is the single most useful thing your scripts gave me, because **ipSAE
cannot see it**: ipSAE scores interface confidence, not location. My
pre-audit top two were aimed at epitope 1 and actually bind epitope 2.

### Final candidate set: 82 designs

62 bind E1, 20 bind E2; 59 nanobodies, 23 miniproteins. Ranked in
`designs/ranked_final.csv` and exported to `submission/designs.csv`:

* **tier 1 (17)** - crop-validated interface (ipSAE > 0 on 15-311), ranked by ipSAE
* **tier 2 (9)** - crop score lost to preempted containers, ranked by geometry
* **tier 3 (56)** - geometry-validated only

Top candidates:

| rank | name | site | ipSAE (crop) | geometry | note |
|---|---|---|---|---|---|
| 1 | ep1_nb_run_0075 | E1 | 0.564 | 0.847 | **both signals agree** |
| 2 | ep1_nb_run_0016 | E2 | 0.534 | 0.831 | cross-epitope |
| 3 | ep2_mini_run_0077 | E1 | 0.402 | 0.611 | cross-epitope |
| 9 | ep1_mini_run_0017 | E1 | 0.130 | **0.903** | best geometry of all 82 |

`ep1_mini_run_0017` is worth a look: 20/24 epitope-1 residues, 4/4 tight
hotspots, 0 coldspots - it reproduces scFv A5's binding mode closely - but its
ipSAE is weak. The two signals genuinely disagree and the data does not settle
it. It is also an Ig V-domain by sequence (`EVQLTQSPSSLTAKVGDTVTLTA...`), i.e.
a "miniprotein" that converged on an antibody fold.

### Your candidates vs mine, same pipeline

| set | n | best ipSAE | > 0.3 | nonzero | median (nonzero) |
|---|---|---|---|---|---|
| yours (geometry-filtered) | 236 | 0.541 | 12 | 36 % | 0.092 |
| mine (geometry-filtered) | 82 | 0.589 | 7 | 23 % | 0.087 |

Near-identical medians: neither method is better per design. Your pool is ~3x
larger so it yields more top-end hits. **Combined, 19 designs exceed ipSAE 0.3**
from independent runs.

---

## 6. BoltzGen gotchas that may affect your specs

Found by unpacking the 0.3.2 wheel. Full detail in `CLAUDE.md` on this branch.

**The one to check today:** `binding` and `not_binding` must **not** share a
`binding_types` list entry. BoltzGen fills one per-residue array and applies
`binding` before `not_binding` within an entry, so

```yaml
- chain: {id: A, binding: 82..86, not_binding: "all"}    # WRONG
```

sets the epitope and then overwrites the whole chain with NOT_BINDING. The
restraint vanishes, **`boltzgen check` still exits 0, and the run completes
normally** - you simply get designs aimed at an unrestrained target. Correct form:

```yaml
- chain: {id: A, not_binding: "all"}
- chain: {id: A, binding: 82..86,93..100,135}            # RIGHT
```

`scripts/verify_binding_site.py` on my branch verifies this in seconds: it reads
the restraint back out of BoltzGen's annotated mmCIF (B-factor =
`100*designed + 80*binding_type`) and checks residue number **and identity**
against the epitope. If your specs came from the same template shape, run it
before trusting any batch.

Others:

* `numpy==2.0.2` is a hard pin in boltzgen 0.3.2; boltz 2.2.1 wants `numpy<2`.
  They cannot share an image.
* All checkpoints live in **one** HF repo, `boltzgen/boltzgen-1`. Use
  `boltzgen download all --cache <dir>`, and pass the **same** `--cache` to the
  run - BoltzGen passes it straight to `hf_hub_download(cache_dir=...)` and
  ignores `HF_HOME`.
* `--budget` is inert under `--steps design inverse_folding` (it belongs to the
  `filtering` step, which that skips).
* Batch size: 100 designs cost 8.7 s/design against 18.8 s/design for 20,
  because BoltzGen switches `diffusion_batch_size` 1 -> 10 at >= 100.
  **Never run batches below 100.**
* Modal rate-limits app creation. Launching four runs at once returns
  RESOURCE_EXHAUSTED and silently drops one - three tracks, no loud error.

---

## 7. Limits - please do not over-read the numbers

* **ipSAE has no published binding threshold.** It ranks; it does not predict.
* **Everything is single-diffusion-sample.** Your own calibration measured the
  same sequence spanning i_pTM 0.15-0.66 across 5 samples. Fine ordering within
  my top group is probably noise. Re-scoring the top ~20 with 5 samples (and
  taking the best, which my scorer does not yet do - it reads `model_0` only) is
  the highest-value cheap improvement available.
* **Nothing here is independent validation.** BoltzGen ships
  `boltz2_conf_final.ckpt`, so Boltz-2 is a second opinion from a relative. Your
  geometry audit reads BoltzGen's own refolded complexes. A genuinely
  independent predictor (ColabFold/AF2) is still missing, and until it exists
  we should not tell judges these are independently validated.
* **A real binder scores 0.098 ipSAE on the crop, below several of my designs.**
  Take that seriously: the metric appears to reward idealised, designable
  interfaces more than true ones, and BoltzGen output is exactly that kind of
  input. It argues for weighting *geometry* over ipSAE.
* Your caveat stands: epitope 2 is mapped from Puumala via 6Z06, so it is less
  certain than epitope 1. My data agrees it is the harder site - polar
  (hydrophobic fraction 0.18), flat, and electrostatically unfavourable, and it
  scored worse on every measure.
* `min_pae` is `-1` in my tables. That is a sentinel for "not computed" (PAE is
  never negative), because it comes from BoltzGen refolding and my path uses
  Boltz-2. Do not read that column.

---

## 8. Reproducing this

```bash
git fetch && git checkout boltzgen-pipeline
python3 -m venv .venv-modal && .venv-modal/bin/pip install modal biopython
.venv-modal/bin/modal token new          # needs a payment method for any GPU

scripts/run_boltzgen_modal.sh warm       # CPU, caches ~25 GB on a Volume
scripts/run_boltzgen_modal.sh check      # CPU, boltzgen check on all 4 specs
python3 -I scripts/verify_binding_site.py   # <- never skip this
scripts/run_boltzgen_modal.sh probe      # 20/spec
scripts/run_boltzgen_modal.sh full       # 400/spec (stagger: see the rate limit note)

python3 -I scripts/filter_designs.py designs/run_*.csv -o designs/filtered.csv
.venv-modal/bin/modal run modal_apps/boltz_score.py::main \
    --csv designs/filtered.csv --out-csv designs/ranked.csv --target-crop 15-311
```

Then your audit, which accepts my Boltz-2 CIFs directly - the target is the
longest chain and uses construct numbering, so no cropping is needed for the
scripts themselves:

```bash
python -I gc_project/run_gate1_audit.py --master <master>.csv --cif-root <cifs> --tag ours --out-dir ours_out
python -I gc_project/run_cross_epitope_check.py --audit ours_out/gate1_audit_ours.csv --cif-root <cifs> --out ours_out/cross_ours.csv
```

Two small things that tripped me up in your scripts: `run_gate1_audit.py` does
not `mkdir` its `--out-dir`, and it needs `target_crop_15_311.pdb` beside it
(not obvious from `--help`).

Raw outputs (`designs/run_*.csv`, `filtered.csv`, CIFs) are gitignored as
regenerable; `designs/ranked*.csv` and `submission/designs.csv` are committed.

---

## 9. If there is time, in priority order

1. **Re-score the combined top ~40 (yours + mine) on the crop, 5 samples, best-of-5.**
   Cheap, and it fixes the two biggest weaknesses at once - wrong construct and
   sampling noise.
2. **Add ColabFold/AF2 as a third filter.** This is the only item that would let
   us claim independent validation, and it is a stronger pitch point than more
   designs.
3. **More designs at epitope 1 than epitope 2** - say 70/30. Both of our datasets
   agree E1 is the better site, and E1 is the more certain epitope anyway.
4. **Audit `boltzgen_vhh_raw.csv` and `boltzgen_epi1_subpatchB_raw.csv`** with the
   VHH gate above; both are currently unaudited.
5. Overnight generation is ~10 s/design/A100, so ~14,000 designs across 4 parallel
   tracks in 10 h. But **scoring costs roughly 3x generating**, so generate large,
   rank with BoltzGen's own `--full-pipeline`, and only send the top few hundred
   to Boltz-2. (Note: `CLAUDE.md` says the full pipeline's ESMFold2 path needs a
   CUDA 13 host driver "not guaranteed on Modal" - the A100 hosts I got were
   running CUDA 13.5, so that objection may be stale. Smoke-test it on ~50 designs
   before trusting an unattended run to it.)
