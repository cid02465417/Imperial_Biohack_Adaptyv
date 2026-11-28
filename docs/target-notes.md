# Target notes — Hantaan virus Gc

Facts established by running `scripts/fetch_target.py` and
`scripts/epitope_contacts.py`. Numbers here are measured from the structures,
not copied from the brief.

## The construct

| | |
|---|---|
| UniProt | P08668 (M polyprotein precursor, 1135 aa) |
| Gc ectodomain | residues **649–1105**, 457 aa |
| Sequence file | `data/target/Gc_ectodomain_649_1105.fasta` |
| Starts / ends | `SETPLTPVWNDN…` / `…SGEWISGIFSGN` |
| Lab protein | Acro PRN-V52H4, same 649–1105 stretch, His-tagged, 52.5 kDa |

## Numbering — read this before passing hotspots to anything

The PDB entries **do not use UniProt numbering**. 5LJY chain A is numbered
15–414; the ectodomain is numbered from 1.

```
UniProt P08668 number  =  PDB residue number + 648
```

So PDB 1–457 ≡ UniProt 649–1105, and the modelled part of 5LJY chain A
(15–414) ≡ UniProt 663–1062. The C-terminal ~43 residues of the construct are
not resolved in the crystal.

Get this backwards and every hotspot moves by 648 residues. `epitope_contacts.py`
re-derives the offset by matching the chain against the UniProt sequence rather
than assuming it.

## Structures

| PDB | What | Resolution | Chains |
|-----|------|-----------|--------|
| 5LJZ | Gc alone, **post-fusion** (PDB title says so) | 1.6 Å | A = Gc (410 res modelled, 6–415) |
| 5LJY | Gc + antibody fragment scFv A5 | 3.0 Å | A = Gc (374 res modelled, 15–414), H = VH (113), L = VL (107) |

## The two structures are NOT the same conformation

The challenge brief says "Both structures show Gc after fusion." **That is
wrong**, and the correction is the strongest result we have.

Superposing all 374 CA atoms common to 5LJY and 5LJZ chain A gives a global
RMSD of **24.80 Å** — median per-residue deviation 17.2 Å, maximum 70.7 Å. That
is not crystal packing; it is a different molecular shape.

It is not a bookkeeping error either: the 374 residues pair by number with
**zero residue-identity mismatches**, so the correspondence is correct.
(Verified twice — once in `gc_project/prep_target.py`, once independently with
a separate parser and Kabsch superposition.)

The motion decomposes into **three rigid bodies**:

| Body | Residues (PDB) | Internal CA RMSD | Rotation vs RB1 | Epitope 1 | Epitope 2 |
|------|----------------|------------------|-----------------|-----------|-----------|
| **RB1** | 63–85, 93–107, 130–154, 190–250, 255–296 | 1.41 Å | 0° (reference) | **23/24** | **16/17** |
| RB2 | 320–414 | 0.78 Å | **140°** | 0/24 | 0/17 |
| RB3 | 24–62, 155–187, 297–311 | 0.93 Å | 27° | 0/24 | 0/17 |

RB2 is domain III, and a 140° fold-back of domain III is the hallmark of the
class II fusion transition. So 5LJY captures Gc **before** that fold-back and
5LJZ **after**: the two structures bracket the transition rather than both
sitting after it.

**Why this matters.** Both epitopes live almost entirely inside RB1, and RB1
keeps its own internal structure to ~1.4–1.5 Å across the rearrangement.
Epitope 1 checked under an RB1-only fit: **RMSD 1.89 Å, max 3.7 Å** —
comparable to the domain's own 1.50 Å, and at 3.0 Å resolution a few tenths of
that is coordinate noise.

The rearrangement therefore *moves* the epitope through space but does not
*reshape* it. A binder designed against the local geometry of this site should
still fit whichever conformation the soluble assay protein adopts. That is the
answer to the question the brief asks, measured on two crystal structures
rather than argued from a model.

Residual risk: the assay protein is a soluble His-tagged ectodomain at neutral
pH, quoted at 52.5 kDa — consistent with a 457-residue *monomer*, so not the
post-fusion trimer. We have shown the site survives this particular transition,
not that it survives every state a monomer might adopt.

## The scFv A5 epitope (the known-bindable site)

Gc residues with a heavy atom within 4.5 Å of scFv A5 in 5LJY — 24 residues,
five sequence segments:

| Segment | PDB numbering | UniProt numbering |
|---------|--------------|-------------------|
| 1 | 78 | 726 |
| 2 | 82–86 | 730–734 |
| 3 | 93–102 | 741–750 |
| 4 | 135–141 | 783–789 |
| 5 | 232–235 | 880–883 |

Full per-residue report with distances: `data/target/epitope_A5.txt`.

## Interface physics

From `scripts/interface_analysis.py` (Shrake–Rupley SASA, 1.4 Å probe) —
full report in `data/target/interface_A5.txt`.

**Buried surface area: 1080 Å² on the Gc side.** For reference, antibody–antigen
interfaces typically bury 600–900 Å² per side and de novo miniprotein binders
that actually work bury 700–1000 Å². This is a large, genuinely bindable site —
which is the real reason it is the safe choice, beyond "an antibody was seen
there once".

**Hotspots by buried area, not by closest contact.** These differ, and buried
area is the better criterion — a residue can sit 3 Å away and bury almost
nothing:

| Rank | Residue (UniProt) | ΔSASA |
|------|-------------------|-------|
| 1 | E743 | 130 Å² |
| 2 | K750 | 124 Å² |
| 3 | P745 | 107 Å² |
| 4 | T748 | 99 Å² |
| 5 | D785 | 62 Å² |
| 6 | F733 | 59 Å² |

Hotspot string, PDB numbering: `A85,A95,A97,A100,A102,A137`
Hotspot string, UniProt: `A733,A743,A745,A748,A750,A785`

Note P745 and K750 are top-3 by area but were *not* in the closest-contact
top four. Using minimum distance would have missed them.

**The site is 43 Å across — wider than one miniprotein face.** A design must
pick a sub-patch. Scanning a sphere over the epitope for the best-covered
sub-patch of each size:

| Binder face | Captures | Centred on |
|---|---|---|
| peptide, ~16 Å | 392 Å² (36%) | H747 |
| miniprotein, ~22 Å | 651 Å² (60%) | Y744 |
| VHH / scFv, ~28 Å | 886 Å² (82%) | W746 |

**This is an argument about format, not taste.** A miniprotein tops out near
651 Å², at the low end of what works. A nanobody-sized paratope reaches 886 Å².
If we go miniprotein, we should centre it on Y744 and accept ~60% coverage;
if we want the whole site, we need a VHH or scFv.

**Composition:** hydrophobic fraction 0.36 (typical surface ≈ 0.30), 6 basic vs
3 acidic, **net +3**. A complementary binder should run net acidic across its
interface face — a cheap, checkable constraint on any design set.

**Glycans: only one sequon in the entire 457-residue construct** (N928, `NTS`),
37 Å from the epitope centre. Unusually clean for a viral glycoprotein, and it
means glycan occlusion is a *minor* risk here — worth saying in the pitch,
since it is the first objection anyone will raise.

## Cropping

`scripts/crop_target.py` writes `data/target/Gc_crop.pdb`: one contiguous chain,
PDB 38–275 = **UniProt 686–923**, 212 of 457 residues, carrying the whole A5
epitope with ~40 residues of margin either side.

Use the crop for design and for complex prediction if GPU memory is tight;
**say so in the pitch** (the brief asks). Before trusting it, look at it next to
the full chain: confirm the epitope face is intact and the cut has not exposed a
large hydrophobic patch that designs will bind instead of the real site.

## Choosing a site

The brief is explicit: the A5 site is the safe choice (it is the one site on
this protein *known* to be bindable), a new site is riskier and more
interesting. Judging rewards novelty, but the lab only rewards binding. A
sensible split is to spend most of the ranked list on the A5 site and reserve a
clearly-labelled block of lower-ranked rows for a second site — our ranking
tells Adaptyv which designs we actually believe in.
