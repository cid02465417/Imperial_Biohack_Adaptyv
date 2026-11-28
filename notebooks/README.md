# The GPU half

Nothing in `scripts/` needs a GPU — that is all target prep and submission
hygiene, and it runs on a laptop. Generation and complex prediction need a GPU
(Colab, Lightning, a lab box, whatever you have). This file is the handover
between the two.

## What to upload to the GPU machine

```
data/target/Gc_crop.pdb                   # 212-residue crop, UniProt 686-923
data/target/5LJY.pdb                      # full complex, if you want the full target
data/target/Gc_ectodomain_649_1105.fasta  # the 457 aa construct sequence
data/target/epitope_A5.txt                # hotspot strings, both numberings
```

Hotspots, **PDB numbering** (what tools reading `5LJY.pdb` or `Gc_crop.pdb` expect):

```
A78,A82,A83,A84,A85,A86,A93,A94,A95,A96,A97,A98,A100,A101,A102,A135,A136,A137,A138,A139,A141,A232,A234,A235
```

A tighter set — the **six residues that bury the most surface area**, which is a
better hotspot criterion than closest contact and what you should actually pass
to BindCraft or RFdiffusion:

```
A85,A95,A97,A100,A102,A137
```

(UniProt: E743, K750, P745, T748, D785, F733. Centre a miniprotein on **Y744**
to capture the best ~22 Å sub-patch — see `docs/target-notes.md`.)

If a tool wants UniProt numbering instead, add 648. Getting this backwards is
the easiest way to waste a day — see `docs/target-notes.md`.

## Step 1 — generate (a few hundred candidates)

Pick per the brief:

| Want | Tool |
|------|------|
| miniproteins, fastest path to something that works | **BindCraft** |
| miniproteins or nanobodies, newer model | **BoltzGen** |
| more control over the backbone | **RFdiffusion** → **ProteinMPNN** |

Install the [Adaptyv Protein Design Skills](https://github.com/adaptyvbio)
(24 skills that let Claude Code drive these tools), or run the tools directly —
the brief says to be ready to do the latter, because models with biosafety
filters may stop mid-run on anything involving a virus. Keep prompts on the
protein-design task, and check what actually ran.

Anthropic's published EGFR prompt (`prompts/single_target/EGFR.md`) is the
template to adapt — swap target, hotspots and length range.

Aim for **a few hundred** candidates. More matters less than filtering well.

## Step 2 — predict each design in complex with Gc

**Boltz-2**, design + target, one complex per design. Use `Gc_crop.pdb` if
memory is tight (and record that you did — the pitch has a slot for it).

## Step 3 — score and rank

**ipSAE** — Adaptyv's pipeline from the Nipah competition does exactly this.
Pull the per-design scores into `designs/ranked.csv` with the columns in
`designs/README.md`.

ipSAE is the brief's suggested metric; if you use something else, the judging
criteria explicitly ask you to say *why*.

## Step 4 — filter and diversify

In this order, recording how many designs each step removes (the pitch asks):

1. Drop anything unlikely to express or fold.
2. Cluster by sequence/structure identity; keep the set diverse rather than 50 near-copies.
3. Rank what is left.

Remember only the top 20–50 rows are ever made in the lab, and every tested
design is scored on **expression first, then binding**. A beautiful design that
does not express scores zero.

## Step 5 — back on the laptop

```bash
python3 scripts/make_submission.py --score-column ipsae      # ranked.csv -> designs.csv
python3 scripts/validate_submission.py                       # enforce the brief's rules
```

## Reading worth doing first

- Nipah results on Proteinbase, and what the submissions did — the closest earlier challenge
- "Has binder design been solved?" — which methods won the EGFR competition
- "Protein Optimization 101 / 102" — how to choose designs when you can only test a few
- `docs.adaptyvbio.com` — how the cell-free expression + binding assay actually works
