# The Modal half

Two apps. `boltzgen_design.py` generates binder sequences; `boltz_score.py`
predicts each one in complex with Gc and ranks by ipSAE. They are separate
steps, so the ranking is not simply the generator's own confidence read back.

**They are not, however, independent models.** BoltzGen's weight set includes
`boltz2_conf_final.ckpt` — it uses a Boltz-2 confidence model internally. Treat
the Boltz-2 ranking as a second opinion from a relative, not a stranger, and do
not describe it as independent validation. See
[../docs/physics.md](../docs/physics.md) §3.

> **None of this has been run.** It is written from the current BoltzGen, Boltz
> and ipSAE docs, but no part has touched a GPU. Run the `warm` and `smoke`
> steps first — they are cheap and exist to catch image problems before you
> queue a long job.

## One-time setup

```bash
pip install modal
modal setup                       # browser auth
```

## Order of operations

```bash
# 0. Build the design spec locally, and LOOK AT IT.
python3 scripts/make_boltzgen_spec.py --mode subpatch
python3 scripts/make_boltzgen_spec.py --mode full

# 1. Cache model weights on a Modal Volume (CPU, no GPU charge)
modal run modal_apps/boltzgen_design.py::warm
modal run modal_apps/boltz_score.py::warm

# 2. Confirm the GPU image actually works before a long run
modal run modal_apps/boltzgen_design.py::smoke

# 3. Build the target MSA once and park it on the Volume
modal run modal_apps/boltz_score.py::prepare_msa

# 4. SMALL generation run first — 20 designs, not 200
modal run modal_apps/boltzgen_design.py \
    --spec specs/5ljz_subpatch.yaml --run-name a5_subpatch \
    --num-designs 20 --budget 10

# 5. Score a handful, confirm ipSAE comes out as a number
modal run modal_apps/boltz_score.py --csv designs/generated.csv --limit 5

# 6. Scale up once both ends work
modal run modal_apps/boltzgen_design.py --spec specs/5ljz_subpatch.yaml \
    --run-name a5_subpatch --num-designs 500 --budget 200
modal run modal_apps/boltz_score.py --csv designs/generated.csv

# 7. Back on the laptop
python3 scripts/make_submission.py --score-column ipsae
python3 scripts/validate_submission.py
```

## Things that will bite

**Numbering, a third time.** BoltzGen indexes residues by **1-based
`label_seq_id`**, not `auth_seq_id`. We checked: for `5LJZ.cif` and `5LJY.cif`
these are identical (offset 0), so our epitope is `78..235` in all three
conventions — PDB, auth, and label. UniProt is still `+648`.

**But not for our crop.** `Gc_crop.pdb` has no `SEQRES` records, and BoltzGen's
PDB parser renumbers such files consecutively from 1 — which would shift every
hotspot by 37 with no error. **Feed BoltzGen `5LJZ.cif`, never the crop.**
`5LJZ` is the better target anyway: 1.6 Å vs 3.0 Å, and 410 residues resolved
vs 374.

**Always run `boltzgen check` first**, and open the result in [Mol*](https://molstar.org).
The binding site must be highlighted where you expect. This is a two-minute
check that prevents a wasted GPU day.

**ESMFold2 is skipped by default.** BoltzGen's built-in scoring needs ~33 GB of
extra weights and a CUDA 13-compatible host driver we cannot guarantee on Modal.
We run `--steps design inverse_folding` and score separately. Pass
`--full-pipeline` to opt back in, and expect to debug the driver.

**`ipsae.py` has a path bug.** It finds its sibling files via
`path.replace("pae", "plddt")`, which replaces *every* occurrence in the whole
path — so any directory with "pae" in its name breaks it. All working paths here
avoid that substring and design names are sanitised. Don't rename the output
directory to something containing "pae".

**Boltz weights are ~6 GB, BoltzGen's ~6 GB more.** Without the Volume you pay
GPU rates to re-download them on every cold start.

**Raise timeouts.** Modal's default function timeout is 300 s. These are set to
hours. If you edit them, don't drop below the real runtime or you lose the run.

## Cost control

`score_one` fans out with `.map()`, one container per design — fast, but it is
also how you spend a lot of money quickly. Always `--limit 5` first. Start with
`--diffusion_samples 1 --recycling_steps 3`; only raise them for the final
shortlist, where accuracy actually changes the ranking.

## What comes back

`designs/generated.csv` — name, sequence, length, source, site, method.

`designs/ranked.csv` — the above plus `ipsae`, `iptm`, `pair_iptm_AB`, `ptm`,
`complex_plddt`, `complex_iplddt`, `confidence_score`, and `error` for anything
that failed. Sorted by ipSAE descending. This is the file
`scripts/make_submission.py` reads.

Rank by the `ipsae` column (the `d0res` variant, from the `max` row of the ipSAE
summary). Note there is **no published threshold** for "this will bind" — ipSAE
is a relative ranking here, not an absolute verdict.
