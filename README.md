# Imperial Biohack × Adaptyv — binders against Hantaan virus Gc

Design a small protein that binds Hantaan virus glycoprotein Gc, submit a
ranked CSV, and the top three teams get their designs made and measured in
Adaptyv's lab.

**Target:** Gc ectodomain, UniProt [P08668](https://www.uniprot.org/uniprotkb/P08668)
residues 649–1105 (457 aa) · **Structures:** PDB 5LJY (Gc + scFv A5, 3.0 Å),
5LJZ (Gc alone, 1.6 Å)

---

### 📋 Handover — read this before running or scoring anything

**[HANDOVER.md](HANDOVER.md)** — the BoltzGen runs against both epitopes, the
Boltz-2 / ipSAE scoring of *both* design sets, and the audit of our designs
through the `gc-project-code` gates.

Three things in it change how you should run this:

1. **Score against the 15–311 crop, never the full 457-residue construct.** A
   real crystallographic binder (scFv A5) scores i_pTM 0.13 / ipSAE 0.000
   full-length, against 0.64 on the crop — the positive control fails on the
   full construct.
2. **`binding` and `not_binding` must not share one `binding_types` entry**, or
   the epitope restraint is silently discarded while `boltzgen check` still
   passes. Verify with `python3 -I scripts/verify_binding_site.py`.
3. **ipSAE cannot tell you *where* a design binds.** 71% of our designs bound
   neither epitope, and 48 of 87 binders landed on the site they were not aimed
   at. Use the geometry / cross-epitope audit for that.

Related: [PR #1](https://github.com/cid02465417/Imperial_Biohack_Adaptyv/pull/1) ·
branch `boltzgen-pipeline` · design tables in [`designs/`](designs/) ·
project notes and measured gotchas in [CLAUDE.md](CLAUDE.md)

---

## Quick start

```bash
pip install -r requirements.txt

python3 scripts/fetch_target.py        # structures + sequence -> data/target/
python3 scripts/epitope_contacts.py    # which residues the antibody touches
python3 scripts/interface_analysis.py  # which of them matter, and the site's shape
python3 scripts/crop_target.py         # 212-residue crop for a small GPU
python3 scripts/make_boltzgen_spec.py  # the BoltzGen design spec
```

Then read, in order:

1. **[docs/submission-requirements.md](docs/submission-requirements.md)** — what we hand in and in what format
2. **[docs/target-notes.md](docs/target-notes.md)** — the target, the epitope, the numbering traps, the two conformations
3. **[docs/physics.md](docs/physics.md)** — why this pipeline, what the scores mean, where it breaks
4. **[modal_apps/README.md](modal_apps/README.md)** — the GPU half on Modal: runbook, costs, traps
5. **[docs/site-rationale.md](docs/site-rationale.md)** — fill this in *as you go*; it is the pitch

## What we submit

| File | Format |
|------|--------|
| `submission/designs.csv` | CSV, columns `name,sequence`, **ranked best first** |
| `submission/TOOLS.md` | short note on the tools used |

Every sequence: **one chain, ≤ 250 aa, the 20 standard residues only.** Any
format — miniprotein, peptide, nanobody, or scFv written as a single chain
including its linker.

## The workflow

```
fetch_target.py
     │
     ├─> epitope_contacts.py ──┐
     ├─> interface_analysis.py ─┴─> hotspots, buried area, sub-patch choice
     ├─> crop_target.py ──────────> Gc_crop.pdb   (prediction only, NOT BoltzGen)
     └─> make_boltzgen_spec.py ───> specs/*.yaml
                                        │
            [MODAL GPU]  boltzgen_design.py ──> designs/generated.csv
            [MODAL GPU]  boltz_score.py ──────> designs/ranked.csv
                                        │
                      make_submission.py ────> submission/designs.csv
                      validate_submission.py ─> rules check
```

Everything left of the Modal steps has been run; the Modal steps have not.

---

# What every file does

## `scripts/` — runs on a laptop, no GPU

### `fetch_target.py`
Downloads the target, reproducibly, so nobody hand-places files in the repo.

- Pulls `5LJZ` and `5LJY` from RCSB in **both** `.pdb` and `.cif`. Both formats, because they carry different information: `.pdb` is simple fixed-column parsing, `.cif` carries `label_seq_id`/`label_asym_id`, which BoltzGen needs.
- Pulls `P08668.fasta` from UniProt (the full 1135-residue M polyprotein).
- Slices residues 649–1105 and writes `Gc_ectodomain_649_1105.fasta` — exactly the construct Adaptyv expresses (Acro PRN-V52H4).
- **Asserts the slice is 457 aa.** If UniProt revises the entry, this fails loudly instead of silently producing a wrong target.
- Skips files already present, so re-running is free. Sends a generic User-Agent.

### `epitope_contacts.py`
Answers *which residues of Gc does the antibody touch?* Pure geometry.

- Hand-rolled PDB parser (no BioPython). Stops at the first `ENDMDL`; keeps only the 20 standard residues plus `MSE`, which drops water, sugars and ions; drops hydrogens; keeps only altloc `' '` or `'A'`.
- Prints every chain with its length, so you can see what you have (5LJY: A = Gc, H and L = the antibody).
- For each target residue, computes all pairwise distances to every binder atom and takes the minimum. Contact if ≤ `--cutoff` (default **4.5 Å** — a hydrogen bond spans ~2.8–3.2 Å between heavy atoms, carbon–carbon van der Waals contact ~3.4–4.0 Å).
- **`uniprot_offset()`** derives the PDB↔UniProt offset by finding the chain's first 30 residues inside `P08668.fasta`, rather than assuming it. Returns `None` on a missing or ambiguous match so a wrong answer can't pass silently.

Result: **24 contact residues in 5 segments**, offset **+648**.
Output saved to `data/target/epitope_A5.txt`.

### `interface_analysis.py`
Answers *which of those residues actually matter, and what shape is the site?*
The previous script gives binary touching; this gives magnitudes.

- **Shrake–Rupley SASA.** Each heavy atom gets a 1.70 Å radius plus a 1.4 Å probe (a water molecule). 200 points are scattered on the resulting sphere by golden-spiral construction (φ = arccos(1−2i/n), θ = π(1+√5)i) — near-uniform, no polar clustering, no random seed. A point is accessible if it lies inside no neighbouring atom's sphere.
- **Run twice**: target alone, then target with the binder's atoms as occluders. The per-residue difference is ΔSASA — the surface that residue loses on binding.
- **Hotspot ranking by ΔSASA**, with a bar chart. This *disagrees* with distance ranking: P745 and K750 are top-3 by area but were not in the distance top four. A residue can sit 3 Å away and bury almost nothing.
- **Sub-patch sphere scan.** For each epitope residue as a candidate centre, sums the ΔSASA within `face/2`. Reports the best patch for a peptide (~16 Å), miniprotein (~22 Å), VHH/scFv (~28 Å) and the whole site. This answers the design question directly; an earlier clustering approach chained across the continuous surface and was useless.
- **Glycan sequons.** Scans for `N-X-S/T` (X ≠ P) across the **whole 457-residue construct**, not just the crystallised part — the unresolved regions are exactly the ones a structure-only scan would miss.

Results: **1080 Å² buried**, 43 Å span, net charge **+3**, **one** glycan sequon (N928, 37 Å away).
Output saved to `data/target/interface_A5.txt`.

*Caveat stated in the file:* the uniform 1.70 Å radius makes absolute areas good to ~5–10%; the relative ranking is robust to it.

### `crop_target.py`
Cuts Gc down so design and prediction fit in GPU memory.

- Keeps **one contiguous residue range** of one chain — contiguous deliberately, because a fragmented chain gives folding tools free ends that don't exist in the real protein.
- Default: epitope ± 40 residues → PDB 38–275 = **UniProt 686–923**, 212 of 457 residues.
- Writes a `REMARK` recording the range in both numberings, and **prints the exact sentence for the pitch**, because the brief requires disclosure of cropping.
- Warns you to check the crop against the full chain for a newly exposed hydrophobic patch that designs might bind instead of the real site.

**Do not feed this file to BoltzGen** — see the numbering section below.

### `make_boltzgen_spec.py`
Writes the BoltzGen design YAML with correct residue numbering.

Three built-in sites, all in PDB/label numbering:

| Mode | Residues | What it is |
|------|----------|-----------|
| `full` | `78,82..86,93..102,135..141,232..235` | the whole A5 epitope, 1080 Å² |
| `subpatch` | `82..86,93..100,135` | best 22 Å patch, centred Y744, 651 Å² (60%) |
| `hotspots` | `85,95,97,100,102,137` | top six by buried area |

Plus `--mode custom --binding "..."`.

Emits a `protein` entity (`id: B`, length range `55..110` by default, which BoltzGen samples within) and a `file` entity pointing at the CIF with `include: chain A` and `binding_types`. Defaults to **5LJZ.cif** — 1.6 Å and 410 residues resolved, versus 3.0 Å and 374 for 5LJY, and no antibody chains to strip.

Prints the PDB→UniProt mapping for every selected range and tells you to run `boltzgen check` plus a visual inspection in [Mol*](https://molstar.org) before spending GPU time.

### `make_submission.py`
Turns `designs/ranked.csv` (the messy working table) into `submission/designs.csv` (exactly two columns).

1. Requires `name` and `sequence`; errors with the actual column list if absent.
2. Normalises — strip, uppercase, remove internal whitespace.
3. Drops in order, **printing each casualty with a reason**: empty → over 250 aa → non-standard residue → duplicate sequence → duplicate name.
4. Sorts by `--score-column` (default `ipsae`) descending; `--ascending` flips it for metrics where lower is better. Uses `kind="mergesort"` — a **stable** sort, so ties keep their incoming order.
5. `--limit N` truncates. `--keep-order` skips sorting entirely, for when the top rows are ordered by judgement rather than one number.
6. Writes only `name,sequence`.

The two-file split exists so your scores never enter the file Adaptyv parses.

### `validate_submission.py`
The last gate before submission.

**8 errors** (exit 1) — the brief's rules: header has `name`+`sequence`; file non-empty; no empty name; no empty sequence; only `ACDEFGHIKLMNPQRSTVWY`; ≤ 250 aa; no duplicate sequence (naming the clashing row); no duplicate name.

**5 warnings** — not in the brief, added from lab practicality: extra columns; sequence under `--min-len` (default 20); name with characters outside `[A-Za-z0-9._-]`; a homopolymer run ≥ 5 (synthesis and expression hazard); an **odd cysteine count** (an unpaired Cys tends to misfold or aggregate in cell-free expression, which is Adaptyv's first gate).

Row numbers are file row numbers, so an error points at the line you would open in a spreadsheet. It does **not** check whether designs are any good — it is a format gate.

## `modal_apps/` — runs on Modal GPUs

> **Neither file has been executed.** Both are written from current documentation. Run the `warm` and `smoke` steps first.

### `boltzgen_design.py`
Generates binder sequences.

- Two `modal.Volume`s: `gc-model-cache` at `/cache` (weights, ~6 GB) and `gc-work` at `/work` (run outputs). Env vars redirect `HF_HOME`, `HF_HUB_CACHE` and `UV_CACHE_DIR` onto the Volume so nothing re-downloads on cold start.
- **`warm()`** — CPU only, pulls the four checkpoints from HuggingFace. No GPU charge for a multi-gigabyte download.
- **`smoke()`** — GPU, prints torch version, CUDA availability, device name, `boltzgen --help`, `nvidia-smi`. Cheap failure detection before a long queue.
- **`design()`** — writes the spec and target CIF into one directory and **rewrites the `path:` line to a bare filename**, because BoltzGen resolves YAML paths relative to the YAML's own directory. Runs `boltzgen check`, then `boltzgen run`.
- **`_seq_from_cif()`** — BoltzGen's docs never name a file listing designed sequences in tabular form, so this parses the `_atom_site` loop out of output CIFs and reconstructs the one-letter sequence, trying three output subdirectories in preference order and deduping. **This is the most likely thing to break**; if it extracts nothing it dumps the output tree so you can see the real layout. Tested against real 5LJZ data (correctly read 410 residues).

**`--steps design inverse_folding` is the default**, skipping BoltzGen's ESMFold2 scoring: ~33 GB of extra weights, and a CUDA 13-compatible host driver we cannot guarantee on Modal. `--full-pipeline` opts back in.

### `boltz_score.py`
Predicts each design in complex with Gc and ranks by ipSAE.

- **`prepare_msa()`** — runs Boltz once on the target alone with `--use_msa_server`, then parks the resulting `.a3m` on the Volume. Without this, every design re-queries `api.colabfold.com` for the same 457-residue target: slow, and abusive toward a free service.
- **`score_one(job)`** — the unit of parallelism. Writes a two-chain YAML (binder as chain A with `msa: empty`, since it is de novo and an MSA is meaningless; target as chain B pointing at the cached `.a3m`), runs `boltz predict --write_full_pae`, reads the confidence JSON, then runs `ipsae.py` and parses the summary for rows where the type column is `max`.
- **`_safe()`** — sanitises design names and replaces `"pae"` with `"p_ae"`, because `ipsae.py` locates sibling files with `path.replace("pae", "plddt")` applied to the *whole path*. The working root is `/work/scored` for the same reason.
- **`main()`** — fans out with `score_one.map(..., order_outputs=False, return_exceptions=True)` so one bad container does not kill the batch, prints per-design progress, sorts by ipSAE with `None` last, writes `designs/ranked.csv`.

## Data and documents

| Path | What |
|------|------|
| `data/target/5LJY.*`, `5LJZ.*` | raw structures, `.pdb` and `.cif` |
| `data/target/P08668.fasta` | full M polyprotein, 1135 aa |
| `data/target/Gc_ectodomain_649_1105.fasta` | the 457-aa construct — what the assay protein actually is |
| `data/target/Gc_crop.pdb` | 212-residue crop, UniProt 686–923 |
| `data/target/epitope_A5.txt` | saved contact report |
| `data/target/interface_A5.txt` | saved buried-area / shape / glycan report |
| `specs/*.yaml` | generated BoltzGen design specs |
| `designs/ranked.csv` | working table with all scores (produced by `boltz_score.py`) |
| `submission/designs.csv` | the deliverable — currently a header only, so it correctly fails validation |
| `submission/TOOLS.md` | template for submission file #2 |
| `docs/site-rationale.md` | **fill-in-the-blanks pitch template**, structured as the four judging criteria |

---

## Three things that will bite

**Numbering, three conventions.** UniProt numbers the ectodomain from 649; the
PDB files number it from 1. `UniProt = PDB + 648`. BoltzGen uses a third,
`label_seq_id` — which we verified equals `auth_seq_id` for both 5LJY and 5LJZ,
so the epitope is `78..235` in all three. **But `Gc_crop.pdb` has no `SEQRES`
records, and BoltzGen's PDB parser renumbers such files from 1**, which would
shift every hotspot by 37 with no error. Feed BoltzGen `5LJZ.cif`, never the crop.

**Conformation — the brief is wrong about this, in our favour.** The brief says
both structures show Gc after fusion. They don't: superposing the 374 common CA
atoms of 5LJY and 5LJZ gives **24.80 Å** RMSD, and the motion decomposes into
**three rigid bodies** with domain III (RB2, residues 320–414) rotating **140°**.
The two structures bracket the fusion transition.

Both epitopes sit almost entirely in RB1 (23/24 and 16/17 residues), which holds
its internal structure to ~1.5 Å. Epitope 1 under an RB1 fit: **1.89 Å, max
3.7 Å**. So the transition moves the site without reshaping it — which answers
the question the brief asks with a measurement rather than an argument. Details
in [docs/target-notes.md](docs/target-notes.md) and
[docs/physics.md](docs/physics.md) §7.

**Correlated designs.** Only the top 20–50 rows are ever made. Fifty variants of
one backbone fail together — effective independent trials
`N_eff ≈ N / (1 + (N−1)ρ)`. Diversity here is variance reduction, not taste.

## Before submitting

```bash
python3 scripts/make_submission.py --score-column ipsae
python3 scripts/validate_submission.py
```

Row order is the ranking.
