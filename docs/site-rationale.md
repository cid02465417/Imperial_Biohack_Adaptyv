# Pitch and rationale — FILL THIS IN AS YOU GO

This doubles as the pitch script. The four judging criteria are the four
sections. Write each one *while* you run the step, not at 3am on submission day.

Anything in **[brackets]** is a slot to fill.

---

## 1. Rationale — why this site, why this format

**Site chosen:** [the scFv A5 epitope / a new site at …]

**Why:**
- [e.g. A5 is the only site on Gc with experimental proof that a protein binder can engage it (PDB 5LJY, 3.0 Å).]
- [Epitope: UniProt 726, 730–734, 741–750, 783–789, 880–883 — 24 residues, see docs/target-notes.md]
- [Hotspots targeted: …, chosen because …]

**How we handle the post-fusion problem** (the brief asks for this explicitly):
- Both 5LJZ and 5LJY are post-fusion Gc. The soluble Acro protein in the assay may not hold that shape.
- [Our answer: e.g. we targeted a site contiguous within one domain, so it survives a domain rearrangement; / we checked the epitope residues' relative positions in a predicted pre-fusion model; / we accept the risk and say so.]

**Format chosen:** [miniprotein / peptide / VHH / scFv]

**Why that format:**
- [e.g. miniproteins express reliably in cell-free systems, which is how Adaptyv measures us; VHH gives a longer CDR3 that can reach into a concave site; scFv is closest to the known binder.]

---

## 2. Evidence in silico

**Generation**
| Stage | Tool | Settings | N out |
|-------|------|----------|-------|
| Backbone / design | [BindCraft / RFdiffusion / BoltzGen] | [hotspots, length range, seeds] | [ ] |
| Sequence design | [ProteinMPNN] | [temperature, N seqs per backbone] | [ ] |
| Complex prediction | [Boltz-2 / ColabFold] | [recycles, seeds, cropped target?] | [ ] |

**Ranking metric:** [ipSAE, and why — plus whatever else we used]

**Filters applied, in order, with how many designs each one removed:**
1. [ ]
2. [ ]
3. [ ]

**Diversity of the final set:** [how many distinct backbones / sequence clusters at X% identity / length spread / how many formats]

**Headline numbers:** [best ipSAE, median ipSAE of top 50, etc.]

Keep the full table in `designs/ranked.csv`.

---

## 3. Novelty

**What is new here:** [a new site, an unusual filter, a combination of tools nobody ran, a negative-design step against off-target binding, something about how the agent ran the pipeline…]

**What is standard:** [say it plainly — judges can tell]

---

## 4. Pitch — what could fail

Be specific. "It might not bind" scores nothing; naming the mechanism scores.

- **Conformation.** [Post-fusion vs the assay's soluble protein — our exposure.]
- **Glycans.** [Gc is a glycoprotein; the crystal may not show glycans that exist on the Acro protein. Did we check for N-X-S/T sequons near the epitope? Result: …]
- **Expression.** [Cell-free expression is the first gate — designs that never express score zero regardless of affinity. What did we do about it?]
- **Scoring.** [ipSAE correlates with success but is not truth; our best-scoring design may be a confident model of nothing.]
- **Cropping.** [If we cropped the target: what we cut, and what that could have broken.]
- **Set construction.** [If every design is a variation on one backbone, one flawed assumption sinks all of them.]

---

## Numbers to have ready

- Target: Hantaan Gc ectodomain, UniProt P08668 649–1105, 457 aa, 52.5 kDa as supplied (Acro PRN-V52H4)
- PDB numbering = UniProt − 648
- Designs submitted: [N]
- Designs tested if we place: 50 (1st) / 30 (2nd) / 20 (3rd)
