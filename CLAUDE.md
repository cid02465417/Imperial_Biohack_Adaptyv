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

## Known external gotchas

- **`ipsae.py` path bug.** It finds sibling files via
  `path.replace("pae", "plddt")` applied to the *whole path*, so any directory
  containing "pae" breaks it. `modal_apps/boltz_score.py` keeps working paths
  free of that substring and sanitises design names. Do not rename `/work/scored`.
- **ipSAE needs four files together**: `pae_*.npz`, `plddt_*.npz`,
  `confidence_*.json` and the structure. Missing ones are silently zeroed, not
  errored.
- **Boltz output path**: `<out_dir>/boltz_results_<stem>/predictions/<stem>/`,
  not the `<out_dir>/predictions/` the docs show.
- **`--write_full_pae` must be passed explicitly** despite help text claiming
  it defaults to True.
- **Modal's default function timeout is 300 s.** All functions here set hours.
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

## Open decisions

- **Second epitope.** The plan is to target two sites: the proven A5 epitope and
  a novel one, still to be chosen. `epitope_contacts.py` and
  `interface_analysis.py` both need a *bound partner* to measure against, so
  they do not apply to a novel site — that needs pocket/surface-patch detection
  on the apo structure 5LJZ, which has not been written.
- **Binder format.** Geometry favours VHH/scFv (886 Å² coverage) over
  miniprotein (651 Å²), but miniproteins express far more reliably in cell-free
  systems, which is the first gate in Adaptyv's assay. Unresolved.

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
