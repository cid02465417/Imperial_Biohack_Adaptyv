# What we have to hand in

Taken from the challenge brief, page 2 ("What teams submit" and "Judging").

## Files

| # | File | Format | Rule |
|---|------|--------|------|
| 1 | Design table | **CSV**, one per team | Columns exactly `name` and `sequence`. Rows **ranked best first** — row order *is* our ranking. |
| 2 | Note on tools | Short free text | "A short note on the tools used". Lives in `submission/TOOLS.md`. |
| 3 | Pitch | Presented, not a file we send | Judged on rationale, in-silico evidence, novelty, honesty about failure modes. Draft in `docs/site-rationale.md`. |

The brief names only the CSV and the tools note as things to submit. Everything
else is the pitch.

## Rules on every sequence

- **One chain per design.** An scFv counts as one chain — fuse VH and VL with their linker into a single string.
- **≤ 250 amino acids.**
- **The 20 standard residues only** (`ACDEFGHIKLMNPQRSTVWY`). No X, no U, no non-canonical, no gaps or spaces.
- **Any binder format**: miniprotein, peptide, nanobody (VHH) or scFv.

Run `python3 scripts/validate_submission.py submission/designs.csv` before
handing anything over — it checks every rule above, plus duplicate names,
duplicate sequences and a few expression hazards.

## CSV shape

```csv
name,sequence
gc_a5site_mini_001,SEEELKKLAEEAKKRGNEELAKEALELAKRSG...
gc_a5site_mini_002,TPEEIKKLAEEAARRGDEELARKAVEIAKKLG...
```

Keep per-design scores (ipSAE, pAE, pLDDT, method) in a **separate** file —
`designs/ranked.csv` — and export the two required columns from it. The brief
asks for `name` and `sequence`; extra columns are an unnecessary risk in the
file they parse.

## What the judges score

| Criterion | What they want to see | Where ours lives |
|-----------|----------------------|------------------|
| Rationale | Why this site, why this format | `docs/site-rationale.md` |
| Evidence in silico | Predicted complexes, ipSAE (or other scores, and why), how we filtered, how diverse the set is | `designs/ranked.csv`, `docs/site-rationale.md` |
| Novelty | How new the method is | `docs/site-rationale.md` |
| Pitch | Clear, honest about what could fail | `docs/site-rationale.md` |

Note the brief's own warning about the target: it says both available structures
are **post-fusion** Gc and the soluble assay protein may not hold that shape,
and asks us to say how our choice of site deals with that.

**We checked, and the brief is wrong.** 5LJY and 5LJZ differ by 24.80 Å CA RMSD
and bracket the fusion transition; both epitopes sit in the rigid body that
survives it. This is our answer to that judged point, and it is a measurement
rather than a hedge — see [target-notes.md](target-notes.md) and
[physics.md](physics.md) §7.

## Prizes (what the ranking is worth)

1st: 50 designs tested + $1,000 · 2nd: 30 tested · 3rd: 20 tested.

Only the top ~20–50 rows ever reach the lab, so the ordering of the first 50
rows matters as much as the contents of the file. Results are published on
Proteinbase about 3 weeks after the hackathon.
