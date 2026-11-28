# CLAUDE.md

Context for Claude Code sessions in this repo. Written up from the setup
session; it records decisions and findings that are **not** derivable from
reading the code.

## What this repo is

A submission for the Adaptyv × Imperial Biohack **biosecurity track**: design
protein binders against Hantaan virus glycoprotein Gc. Defensive work — the
output is a CSV of candidate binder sequences that Adaptyv expresses and
measures in a binding assay. Top three teams get 50/30/20 designs tested.

**The deliverable is two files:** `submission/designs.csv` (columns `name` and
`sequence`, ranked best first) and `submission/TOOLS.md` (a short note on the
tools used). Per sequence: one chain, ≤ 250 aa, the 20 standard residues only.

## Numbering — three conventions, verified not assumed

This is the single easiest way to waste a day on this project.

```
UniProt P08668 number  =  PDB/auth number + 648
```

- UniProt numbers the Gc ectodomain **649–1105** (457 aa).
- The PDB files (5LJY, 5LJZ) number it **from 1**. 5LJY chain A is modelled 15–414.
- BoltzGen uses 1-based **`label_seq_id`**. We checked both CIFs: `label_seq_id
  == auth_seq_id` (offset 0, constant, no gaps), so the epitope is `78..235` in
  PDB, auth and label numbering alike.

**The trap:** `data/target/Gc_crop.pdb` has **no `SEQRES` records**. BoltzGen's
PDB parser renumbers such files consecutively from 1, which shifts every
hotspot by 37 with no error message. **Always give BoltzGen `5LJZ.cif`, never
the crop.** 5LJZ is the better target regardless — 1.6 Å vs 3.0 Å, 410 residues
resolved vs 374.

`scripts/epitope_contacts.py` *derives* the offset by matching the chain against
`P08668.fasta` rather than assuming it, and returns `None` on an ambiguous
match. Keep that behaviour if you refactor.

## Measured facts about the target

All computed in this repo, saved in `data/target/epitope_A5.txt` and
`interface_A5.txt`. Full discussion in `docs/target-notes.md`.

- **scFv A5 epitope** (4.5 Å heavy-atom cutoff, from 5LJY): 24 residues in 5
  segments — UniProt 726, 730–734, 741–750, 783–789, 880–883.
- **Buried surface area: 1080 Å²** on the Gc side. Working de novo binders bury
  700–1000 Å², so the site is genuinely bindable — that, not "an antibody was
  seen here once", is the real reason it is the safe choice.
- **Hotspots ranked by buried area, not by closest contact.** Top six (UniProt):
  E743, K750, P745, T748, D785, F733 → PDB `A85,A95,A97,A100,A102,A137`.
  P745 and K750 are top-3 by area but were *not* in the distance top four, so
  do not revert to distance ranking.
- **The site is 43 Å across**, wider than a ~22 Å miniprotein face. Best
  sub-patch by size: peptide (16 Å) 392 Å² / 36%; miniprotein (22 Å) 651 Å² /
  60%, centred **Y744**; VHH-scFv (28 Å) 886 Å² / 82%, centred W746. **Format is
  a quantitative call here, not a preference.**
- **Composition:** hydrophobic fraction 0.36, net charge **+3** (6 basic, 3
  acidic) → a complementary binder face should run net acidic. Cheap filter.
- **Glycans: exactly one `N-X-S/T` sequon in all 457 residues** (N928), 37 Å
  from the epitope centre. Unusually clean for a viral glycoprotein; glycan
  occlusion is a minor risk here. Worth stating in the pitch before anyone asks.

## Decisions taken, and why

**Two-file split for submissions.** `designs/ranked.csv` holds every score;
`scripts/make_submission.py` exports only `name,sequence`. Scores must never
enter the file Adaptyv parses.

**Skip BoltzGen's ESMFold2 scoring** (`--steps design inverse_folding`). Its
weights are ~33 GB on top of BoltzGen's 6 GB, and its runtime needs a CUDA
13-compatible host driver that cannot be guaranteed on Modal. Score separately
with Boltz-2 + ipSAE. `--full-pipeline` opts back in.

**Rank by ipSAE** (`d0res` variant, the `max` row of the ipSAE summary). Note
there is **no published threshold** for "this will bind" — it is a relative
ranking, not a verdict.

**Correction to an earlier overclaim.** Scoring BoltzGen output with Boltz-2 was
described as giving "architecturally decorrelated" errors. That is too strong:
BoltzGen's own weight set includes `boltz2_conf_final.ckpt`, so it uses a
Boltz-2 confidence model internally. They share lineage. The decorrelation
argument is strong for *BindCraft* (explicit gradient ascent on AlphaFold2
confidence, so its output is close to an adversarial example of AF2) scored by
Boltz-2; it is weak for BoltzGen → Boltz-2. **Do not claim independent
validation to the judges** unless a genuinely different predictor (ColabFold/AF2)
is added as a third filter.

## BoltzGen 0.3.2 facts, read off the wheel

Checked by unpacking the wheel, not from the docs. Four of these were live bugs
in `modal_apps/boltzgen_design.py`.

- **`binding` and `not_binding` must NOT share one `binding_types` entry.**
  This is the worst trap found so far, worse than the SEQRES one, because
  `boltzgen check` exits 0 and the run proceeds normally. BoltzGen fills one
  per-residue array, walking entries in order and, within an entry, applying
  `binding` before `not_binding`. So the obvious spelling

  ```yaml
  - chain: {id: A, binding: 82..86, not_binding: "all"}   # WRONG
  ```

  sets the epitope and then overwrites the entire chain with NOT_BINDING. The
  restraint vanishes silently and every design is generated against an
  unrestrained target — you would get 400 plausible-looking binders aimed
  nowhere in particular. Paint the chain first, then stamp the epitope:

  ```yaml
  - chain: {id: A, not_binding: "all"}
  - chain: {id: A, binding: 82..86,93..100,135}           # RIGHT
  ```

  `scripts/verify_binding_site.py` is the guard: `boltzgen check --output`
  writes an mmCIF whose B-factor is `100*is_designed + 80*binding_type`
  (UNSPECIFIED 0, BINDING 1, NOT_BINDING 2), so a restrained target residue has
  B == 80. The script reads those residues and compares both number **and
  amino-acid identity** against the epitope. **Always run it after `check` and
  before any GPU spend** — "check passed" is not evidence the site is right.
- **Residue indices are NOT shifted by unresolved residues.** BoltzGen resolves
  `binding: N` to `chain_start + N - 1` over the chain's *full* residue array,
  unresolved residues included — which is why it can print "Removing leading
  unresolved: SER,GLU,THR,PRO,LEU" for 5LJZ's unmodelled 1–5. Trimming sets an
  include mask; it does not renumber. Verified empirically: the restrained
  residues come back as K82, F85, E95 … exactly matching 5LJZ.
- **`numpy==2.0.2` is a hard pin** in BoltzGen's metadata. The image used to
  force `numpy<2`, which is unsatisfiable. Do not pin numpy here at all.
- **The image needs `setuptools` installed before `boltzgen`.** Some
  dependencies (`pdbeccdutils`, `hydride`) are sdists built through
  `setuptools.build_meta`, and the CUDA base image ships pip without it. The
  symptom is `BackendUnavailable: Cannot import 'setuptools.build_meta'` during
  the image build.
- **All checkpoints live in ONE HuggingFace repo, `boltzgen/boltzgen-1`**, as
  filenames: `boltzgen1_diverse.ckpt`, `boltzgen1_adherence.ckpt`,
  `boltzgen1_ifold.ckpt`, `boltz2_conf_final.ckpt`, `boltz2_aff.ckpt`, plus
  `boltzgen/inference-data:mols.zip`. Treating each filename as its own repo id
  downloads nothing. Just run `boltzgen download all --cache <dir>`.
- **`--cache` is the only cache that matters.** BoltzGen passes it straight to
  `hf_hub_download(cache_dir=...)`; `HF_HOME` is irrelevant to it. If `warm`
  and the GPU run pass different paths, the GPU run silently re-downloads
  ~25 GB at GPU rates.
- **`--budget` is inert under `--steps design inverse_folding`**, because that
  drops the `filtering` step that applies it. `final_ranked_designs/` is then
  never written and you get all `num_designs` sequences from
  `intermediate_designs_inverse_folded/`. That is what we want — we rank
  externally — but budget is not doing anything.
- Output directory names are confirmed: `intermediate_designs`,
  `intermediate_designs_inverse_folded`, `final_ranked_designs`.
- A `sequence:` may mix fixed one-letter residues with designed ranges
  (`AAAA,5..8,GGG`). Useful, but see the nanobody note above — not for VHHs.
- Paths inside a spec resolve **relative to that spec's own directory**,
  including the `path:` inside each scaffold YAML. The Modal app therefore
  stages every file flat in one directory and rewrites paths to basenames.

## Modal account state

The Modal account (profile `cid02465417`) is authenticated but **has no payment
method, so every GPU class is refused** — A100, L4, A10G and T4 alike, with
`InvalidError: Please add a payment method`. Modal validates the GPU request
for *every* function in the app even when you invoke a CPU-only one, which is
why `GC_GPU=none` exists: it drops the GPU request so `warm` and `check_all`
can run. Weights are already cached (25.2 GB on the `gc-model-cache` Volume),
so the first GPU run starts immediately once billing is added.

## BoltzGen does not optimise charge complementarity — measured

Measured on the 20-design probes, and worth knowing before anyone reads a
charge argument into the output:

| site | epitope net charge (22 Å patch) | mean design net charge |
|---|---|---|
| Epitope 1 | **+1** (basic) | **−3.0** |
| Epitope 2 | **−1** (acidic) | **−2.4** |

Epitope 1's designs look beautifully complementary. Epitope 2's are acidic
against an already-acidic site, which is the *opposite* of complementary. The
two means are within noise of each other, so the honest reading is that
BoltzGen has a **global acidic prior** — de novo designs skew acidic for
solubility — and is not optimising electrostatic complementarity per site at
all.

**Do not cite design net charge as evidence that the epitope restraint worked.**
It is a property of the generator, not of the target. An earlier version of
this analysis made exactly that mistake. The real evidence that the restraint
reached the target is `scripts/verify_binding_site.py`, which reads the
restraint out of BoltzGen's own annotated structure.

Practical consequence: for **epitope 2 specifically**, electrostatics are
working against us and nothing in the generation step corrects for it. Treat an
acidic design at epitope 2 with more suspicion than the same ipSAE at epitope 1,
and consider charge as a tiebreak when selecting the final set.

## Known external gotchas

- **`ipsae.py` path bug.** It finds sibling files via
  `path.replace("pae", "plddt")` applied to the *whole path*, so any directory
  containing "pae" breaks it. `modal_apps/boltz_score.py` keeps working paths
  free of that substring and sanitises design names. Do not rename `/work/scored`.
- **ipSAE needs four files together**: `pae_*.npz`, `plddt_*.npz`,
  `confidence_*.json` and the structure. Missing ones are silently zeroed, not
  errored. Boltz-2 writes all four (plus `pde_*.npz`) with the flags in
  `boltz_score.py` — verified on the volume, so this failure mode is not
  currently live.
- **Telling a real ipSAE 0 from a broken one.** Both look like `0.000000`. Read
  the `nres1`/`nres2` columns of the `*_10_10.txt` summary:
  - `nres1=0, nres2=0` → genuine. No residue pair passed the PAE/distance
    cutoffs; the model simply does not believe in the interface.
  - `nres1`/`nres2` non-zero while ipSAE is 0 → suspect a missing input file.
  Measured example: a design with ipTM 0.324 gave `nres1=nres2=0` and ipSAE 0
  (real), while one with ipTM 0.684 gave `nres1=73, nres2=155` and ipSAE 0.217.

## Expected hit rate — calibration from the probes

The full stack was validated end to end on 80 designs (20 per track) and 8
scored complexes. Best ipSAE was **0.217**, and **6 of 8 scored exactly 0** with
no residues passing the interface cutoffs.

This is normal and should not be read as a broken pipeline. BoltzGen's own
README says production runs use **10,000–60,000 designs**; 20 per spec is a
smoke test, not a campaign. ipSAE ranks relative to other designs and has **no
published threshold** for "this will bind", so the only meaningful use is
sorting a large pool. Expect most designs to score 0 and plan the design count
accordingly.

Measured timings, A100-40GB, 20 designs: design step 376–557 s (miniprotein
faster than nanobody, epitope 2 faster than epitope 1), inverse folding
~23–30 s. Scoring is the dominant cost at scale, not generation: each design is
a ~590-residue complex prediction, so scoring N designs costs roughly 3× what
generating them does. Filter before scoring.
- **Boltz output path**: `<out_dir>/boltz_results_<stem>/predictions/<stem>/`,
  not the `<out_dir>/predictions/` the docs show.
- **`--write_full_pae` must be passed explicitly** despite help text claiming
  it defaults to True.
- **Modal's default function timeout is 300 s.** All functions here set hours.
- **Modal rate-limits app creation.** Launching four `modal run` invocations at
  once returns `Status.RESOURCE_EXHAUSTED` / "App create rate limit exceeded"
  and one of them dies immediately while the others proceed — so you get three
  tracks instead of four and the CSV for the fourth never appears. Stagger
  parallel launches, and always check that every expected output CSV exists.
- **`msa: empty`** is the documented way to run a de novo binder without an MSA.
  The target MSA is computed once by `prepare_msa()` and reused — do not let
  every design re-query `api.colabfold.com`.

## Status

Run and verified: everything in `scripts/`. Outputs are in `data/target/` and
`specs/`.

**Never executed:** both files in `modal_apps/`. They are written from
documentation and will need debugging on first contact — most likely
`_seq_from_cif()` and the BoltzGen output directory names. Always run `warm`,
`smoke`, then 20 designs before 200, and `--limit 5` before scoring hundreds.
`.map()` is how you get speed and also how you spend money quickly.

## Decisions that *were* open, now settled

**Second epitope: the Fab 4G2 site, mapped from 6Z06 (Puumala Gc).** This
sidesteps the problem that `epitope_contacts.py` needs a bound partner — 6Z06
supplies one, so the site is measured, not predicted. Epitope 2 in 5LJY/5LJZ
numbering (UniProt = +648):

```
65, 67..69, 147..150, 152, 173, 193..195, 217, 287..289      (17 residues)
```

Verified in this repo against `5LJZ.cif`, not assumed: all 17 are resolved,
`label_seq_id == auth_seq_id` (offset 0), and all 17 residue identities match
the prep report. Epitope 2 does not overlap epitope 1 (closest heavy-atom
approach 11.8 Å, centroids 35.5 Å apart) and does not touch the N928 glycan
coldspot.

**Epitope 2 is the more compact site**, which is why it is worth having: 13 of
its 17 residues fall inside a 22 Å patch (76%), against 12 of 24 (50%) for
epitope 1. The catch is composition — epitope 2 is net −1 with a hydrophobic
fraction of only 0.18, so it is a polar, flat site with few hydrophobic
anchors. Expect a *lower* hit rate per design than epitope 1 and read ipSAE
across the two sites separately; they are not on the same scale.

**Binder format: run both, split the budget.** Miniproteins on the 22 Å
sub-patch of each epitope, nanobodies on the full site of each.

The deciding fact is mechanical, not a preference: **BoltzGen does not design a
nanobody from a length range.** `nanobody-anything` only avoids cysteine in
inverse folding, disables `design_folding`, and changes filtering metrics — the
design step is the same diffusion model. A real VHH comes from *scaffold
files*, as in BoltzGen's own `example/nanobody/penguinpox.yaml`: a `.cif` plus
a `.yaml` giving the CDR `res_index` windows and `design_insertions` for
variable CDR length. Ours are vendored in `data/scaffolds/nanobody/` — 7eow
caplacizumab, 7xl0 vobarilizumab, 8coh gefurulimab, 8z8v ozoralizumab, taken
from BoltzGen's example set so the CDR indices are the authors'. Each was
checked against its own CIF: the windows land on CDR1/2/3 of a genuine VHH
sequence. **Never write a VHH as a literal framework string with designed
ranges** — that framework would be invented and BoltzGen would not use it that
way anyway.

## Conventions

- Run repo scripts with `python3 -I`. `scripts/interface_analysis.py` imports a
  sibling module and inserts its own directory on `sys.path` to make that work
  under `-I`.
- Downloaded structures are untrusted input: parse them, do not execute
  anything from `data/`.
- `designs/logs/` and `designs/generated.csv` are gitignored — raw tool output
  stays local.
- Do not commit anything to `submission/designs.csv` except real, validated
  designs. It currently holds a header only, and failing validation is the
  correct state until designs exist.
