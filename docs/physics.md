# Why this pipeline, physically

The measured numbers for our target are in [target-notes.md](target-notes.md).
This file is the *reasoning* — what the tools are actually doing, what the
scores mean, and where the method is weakest. It exists because the judging
criteria reward rationale and honesty about failure, and because a pipeline you
can't justify is a pipeline you can't debug.

Each section ends with **→** what it implies for what we run.

---

## 1. The quantity we want, and why nobody computes it

The observable is a dissociation constant:

    ΔG° = RT ln K_d        (standard state c° = 1 M)

At 298 K, RT = 0.59 kcal/mol, so

| K_d | ΔG° | in k_B T |
|-----|-----|----------|
| 1 mM | −4.1 kcal/mol | 6.9 |
| 1 µM | −8.2 kcal/mol | 13.8 |
| 1 nM | −12.3 kcal/mol | 20.7 |

The whole useful range is about **7 kcal/mol**. The terms you would sum to get
there are far larger and oppose each other: burying our 1080 Å² interface
contributes roughly 30 kcal/mol of hydrophobic driving force; desolvating the
nine charged residues across it costs tens of kcal/mol; the binder pays
~10–15 kcal/mol in translational and rotational entropy on association.

So ΔG is a quantity of order 10 obtained as a difference of terms of order
10²–10³ — about 1% relative accuracy required on the bookkeeping. Free-energy
perturbation can approach ~1 kcal/mol, but only given a *known binding pose*,
at hours of GPU time per candidate. We have hundreds of candidates and no poses.

**→ We do not attempt to compute binding energies, and we should not claim to.**

## 2. What we compute instead: a self-consistency condition

Structure predictors give a learned map from sequence to structure, trained on
~200k PDB entries. The design loop does not minimise an energy; it searches for
a sequence `s` such that the predictor, given `s` and the target `T`,
confidently reproduces the complex we intended. That is a **fixed-point
condition**, not a minimisation.

The claim being exploited is empirical, not derived:

    P(binds | high self-consistency)  >>  P(binds)

It works because the PDB is a biased sample of sequences that *do* fold and
*do* bind. The model has learned the manifold of realisable protein structures,
so "confident" means "resembles something that exists" — a prior over
realisability, not an energy.

The factorisation we run:

| Stage | Map | What it is |
|-------|-----|------------|
| RFdiffusion | sample backbone `b` | denoising diffusion on SE(3)^N — each residue a rigid frame, Brownian motion on SO(3) × R³, learned reverse score conditioned on target and hotspots |
| ProteinMPNN | p(s\|b) = Π p(s_i \| s_<i, b) | autoregressive graph network; sampling temperature controls diversity; ~ms per sequence |
| Boltz-2 | p(b\|s) | the independent referee |

**→ Our ranking is a statement about model confidence, and every claim we make
about it should be phrased that way.**

## 3. The trap: optimising against the surrogate

**BindCraft backpropagates through AlphaFold2 itself** — gradient ascent on
AF2's own confidence with respect to a continuously relaxed sequence. By
construction its output is close to an **adversarial example of AF2**: a
sequence AF2 is confident about, which is not the same as a sequence that binds.

It follows that generating with BindCraft and scoring with AF2 produces a number
with almost no information content — you have measured the surrogate against
itself. Re-scoring with Boltz-2 matters because its errors are architecturally
decorrelated from AF2's.

**→ Generate and score with different models. Never rank BindCraft output by
the AF2 confidence BindCraft was maximising. This is the entire epistemic
content of step 3 in the brief's workflow, and the brief does not say it.**

**Caveat on our own pipeline — do not overclaim this to judges.** We generate
with BoltzGen and score with Boltz-2, and those two are *not* independent:
BoltzGen's weight set includes `boltz2_conf_final.ckpt`, so it already uses a
Boltz-2 confidence model internally for its folding step. They share lineage and
probably training data. Scoring BoltzGen output with Boltz-2 is a second opinion
from a relative, not from a stranger. The decorrelation argument above holds
strongly for BindCraft→Boltz-2 and weakly for BoltzGen→Boltz-2.

If decorrelation matters to us, the honest options are (a) add a genuinely
different predictor — ColabFold/AF2 — as a third filter on the shortlist, or
(b) accept the correlation and say so plainly in the pitch. What we must not do
is describe our ranking as independent validation.

## 4. What the confidence metrics are, and are not

`PAE_ij` is the predictor's own estimate of the positional error of residue `i`
when the structure is superposed on residue `j`'s frame. Self-reported
uncertainty — nothing more.

**ipSAE** sums a TM-score-like kernel over *inter-chain* residue pairs below a
PAE cutoff, normalised by the number of interface residues rather than by total
chain length. That normalisation is why it is the right metric *here
specifically*: our target is 457 residues and a miniprotein is ~60, and ipTM is
badly diluted at that size ratio.

ipSAE is a calibrated self-assessment. Its relation to binding probability is
monotone but noisy, and established empirically — look at Adaptyv's published
Nipah and EGFR results for the actual discrimination, rather than assuming it.

The characteristic failure is **confidently wrong**: a sharp prediction of a
complex that does not exist. No confidence metric can detect this, because the
metric *is* the confidence.

**→ Report ipSAE as a filter with a favourable likelihood ratio, not as an
affinity estimate. If we use anything else, the brief asks us to say why.**

## 5. Why diversity is variance reduction, not taste

Only the top 20–50 rows are ever made. The naive move is a greedy sort by
ipSAE. That is wrong, because the trials are **correlated**.

Fifty designs that are variants of one backbone against one sub-patch succeed or
fail on the same three assumptions: right conformer, right pose, calibrated
score. With pairwise correlation ρ between outcomes, the effective number of
independent trials is

    N_eff ≈ N / (1 + (N−1)ρ)

As ρ → 1, N_eff → 1: fifty designs become one experiment repeated fifty times.
What wins the competition is P(at least one binder), and that is governed by
N_eff, not N.

**→ Deliberately spend some of the 50 slots on designs we rank *lower* but whose
failure modes are *different*: different backbone family, different sub-patch,
different format. This is portfolio allocation under model misspecification, and
we should say so in the pitch rather than pretending the list is a pure ranking.**

## 6. What the geometry already forbids

Measured in `scripts/interface_analysis.py`, full numbers in
[target-notes.md](target-notes.md):

- **1080 Å² buried.** Working de novo binders bury 700–1000 Å². The site is big
  enough — this, not "an antibody was seen here once", is why it is the safe choice.
- **43 Å span vs a ~22 Å miniprotein face.** A miniprotein captures at most
  651 Å² (60%), a VHH/scFv-sized paratope 886 Å² (82%). **Format is a
  quantitative call here, not a preference.**
- **Net charge +3**, hydrophobic fraction 0.36. A complementary binder face
  should run net acidic — a free filter over any generated set.
- **One glycan sequon in 457 residues** (N928), 37 Å from the epitope centre.
  Glycan occlusion is a minor risk for this target, which is unusual for a viral
  glycoprotein and worth stating before anyone raises it.

## 7. Where this genuinely breaks

Listed roughly in order of how much they should worry us.

**The conformational ensemble — this is now largely answered, not feared.**

Gc is a class II fusion protein: pre- and post-fusion are not perturbations of
each other but a large rearrangement in which domain III folds back, triggered
irreversibly by endosomal pH. The challenge brief states that both available
structures are post-fusion, which would leave us designing against one basin
while the assay samples another, with the Boltzmann weight connecting them
unknown.

**The brief is wrong, and that is good news.** Superposing the 374 CA atoms
common to 5LJY and 5LJZ chain A gives a global RMSD of **24.80 Å** (median
per-residue deviation 17.2 Å, max 70.7 Å), with zero residue-identity
mismatches across the pairing, so the correspondence is sound. The motion is
not diffuse: it decomposes into **three rigid bodies**, with RB2 (residues
320–414, i.e. domain III) rotating **140°** while preserving its own internal
structure to 0.78 Å. 5LJY sits before the fold-back, 5LJZ after.

So we do not have one basin and a guess — we have **two conformations, and the
epitope's behaviour across them is measurable**. Both epitopes lie almost
entirely in RB1 (23/24 and 16/17 residues), which holds its own structure to
~1.4–1.5 Å. Epitope 1 under an RB1-only fit: **1.89 Å RMSD, max 3.7 Å**,
comparable to the domain's own 1.50 Å and partly coordinate noise at 3.0 Å
resolution.

**→ The transition moves the site through space without reshaping it.** In the
framing of §1, we are no longer extrapolating a response from one point in
configuration space to another: we have evaluated it at two well-separated
points and found the local geometry invariant. That is a measurement, and it is
the strongest single result in this project.

*What remains unresolved.* The assay protein is a soluble His-tagged ectodomain
at neutral pH, quoted at 52.5 kDa — consistent with a 457-residue monomer, so
not the post-fusion trimer. We have shown the site survives this particular
transition; we have not shown it survives every state an isolated monomer might
adopt. Say that plainly rather than overclaiming.

*(An earlier draft argued this from sequence span — that the best sub-patch
covers only 53 residues of sequence and so probably sits in one domain. That
was a proxy for the rigid-body measurement above, which supersedes it. The
conclusions agree.)*

**Resolution.** 5LJY is 3.0 Å. Side-chain rotamers carry real uncertainty at
that resolution, and hotspot identity depends on side chains. Our ΔSASA ranking
inherits that uncertainty. (5LJZ is 1.6 Å but has no binder bound.)

**Our own SASA approximation.** Uniform 1.70 Å heavy-atom radius, 200-point
sphere, 1.4 Å probe. Absolute areas are good to ~5–10%; the per-residue
*ranking* we actually use is robust to it. Stated so nobody quotes 1080 Å² as
if it were measured.

**Expression is a prior gate.** Adaptyv measures expression before binding, and
a design that does not express scores zero whatever its ΔG. This is a selection
effect on the measurement, and it favours short, soluble, charged designs — in
mild tension with burying maximal area.

**Scoring at the tail.** We rank hundreds of designs and submit the extreme
tail. Extremes of a noisy score are enriched in designs whose score is high
*because* of the noise — the usual regression-to-the-mean problem on a selected
sample. Expect the measured hit rate to fall below what the score distribution
naively suggests.
