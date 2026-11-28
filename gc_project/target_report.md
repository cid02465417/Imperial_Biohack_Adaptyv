# Gc target preparation report

Heavy-atom distances in A. Numbering systems: **UniProt** P08668 649..1105 = **construct** 1..457 + 648; **PDB** = residue number in the entry (compared to the construct below).

| Entry | Content | Resolution |
|---|---|---|
| 5LJY | Structure Of Hantavirus Envelope Glycoprotein Gc In Complex With Scfv A5 | 3.00 A |
| 5LJZ | Structure Of Hantavirus Envelope Glycoprotein Gc In Postfusion Conformation | 1.60 A |
| 6Z06 | Crystal Structure Of Puumala Virus Gc In Complex With Fab 4G2 | 3.50 A |

## 1. Reference sequence (UniProt P08668, 649-1105)

- Source: UniProt REST (live); full entry length 1135; extracted residues 649..1105: **length 457 (== 457: True)**, saved to `gc_project/target_457.fasta`.
- Sequence: `SETPLTPVWNDNAHGVGSVPMHTDLELDFSLTSSSKYTYRRKLTNPLEEAQSIDLHIEIEEQTIGVDVHALGHWFDGRLNLKTSFHCYGACTKYEYPWHTAKCHYERDYQYETSWGCNPSDCPGVGTGCTACGLYLDQLKPVGSAYKIITIRYSRRVCVQFGEENLCKIIDMNDCFVSRHVKVCIIGTVSKFSQGDTLLFFGPLEGGGLIFKHWCTSTCQFGDPGDIMSPRDKGFLCPEFPGSFRKKCNFATTPICEYDGNMVSGYKKVMATIDSFQSFNTSTMHFTDERIEWKDPDGMLRDHINILVTKDIDFDNLGENPCKIGLQTSSIEGAWGSGVGFTLTCLVSLTECPTFLTSIKACDKAICYGAESVTLTRGQNTVKVSGKGGHSGSTFRCCHGEDCSQIGLHAAAPHLDKVNGISEIENSKVYDDGAPQCGIKCWFVKSGEWISGIFSGN`
- N-X-S/T (X != P) sequons found in the full 457 aa sequence: **1** (listed in section 2 with PDB numbers).

## 2. 5LJY inspection

| Chain | Molecule | SEQRES len | Resolved | Range | Internal gaps (missing in range) | Altloc atoms |
|---|---|---|---|---|---|---|
| A | ENVELOPMENT POLYPROTEIN | 495 | 374 | 15..414 | 87-89, 108-128, 205-206 | 0 |
| H | SCFVA5 | 281 | 113 (insertion codes) | 1..113 | none: resolved residues are contiguous in SEQRES; numbering jumps (97-100) are Kabat-style | 0 |
| L | SCFVA5 | 281 | 107 (insertion codes) | 2..106 | none: resolved residues are contiguous in SEQRES; numbering jumps (10) are Kabat-style | 0 |

- Alternate conformations: **NONE in 5LJY**.
- chain A: 2 waters (ignored)
- chain A: NAG 501 - 2-acetamido-2-deoxy-beta-d-glucopyranose (14 heavy atoms)
- chain A: NCO 502 - cobalt hexammine(iii) (7 heavy atoms)
- covalent link ASN A280 ND2 - NAG A501 C1

**Chain-chain contacts (< 4.5 A)** - residues of row chain touching column chain:

| | A | H | L |
|---|---|---|---|
| A | - | 11 | 15 |
| H | 11 | - | 17 |
| L | 14 | 12 | - |

- Antibody chains (from COMPND): H, L; target candidates: A. Primary interface chain = **A** (24 residues in contact with the antibody; asymmetric unit only, crystal-symmetry mates not considered).
- Alignment of chain A SEQRES (495 aa) to `target_457` (PairwiseAligner, BLOSUM62, free end gaps): 457 aligned positions, 457 identical; **mismatches: none**; reference positions not covered by the PDB sequence: none; PDB-only positions (tags): 458-495.
- PDB numbering equals construct numbering for every aligned residue: **True**; UniProt = construct + 648.
- Target chain A: resolved **15-414** (374 residues; 26 missing inside); unresolved ends: 1-14 and 415-457; tag 458-495 never resolved.

| Missing loop (PDB) | Length | Sequence | Flanking resolved residues |
|---|---|---|---|
| 87-89 | 3 | CYG | H86, A90 |
| 108-128 | 21 | DYQYETSWGCNPSDCPGVGTG | R107, C129 |
| 205-206 | 2 | EG | L204, G207 |

### N-X-S/T sequons (scan of the full 457 aa UniProt sequence)

| Motif | UniProt | Construct | PDB | Asn resolved in 5LJY | Glycan seen |
|---|---|---|---|---|---|
| NTS | N928 | N280 | N280 | yes | NAG |

### Glycan coldspots - surface residues (rSASA >= 0.25) within 10 A of a sequon Asn or any NAG atom

Anchors used: N280, NAG501. **19 residues** (the anchor Asn itself counts if it is surface-exposed): PDB `34, 191, 203-204, 207, 273-274, 277-278, 280, 282-284, 292, 294, 296-299`.

| PDB | Construct | UniProt | aa | min d (A) | rSASA |
|---|---|---|---|---|---|
| 34 | 34 | 682 | S | 9.3 | 0.27 |
| 191 | 191 | 839 | K | 9.5 | 0.45 |
| 203 | 203 | 851 | P | 9.0 | 0.75 |
| 204 | 204 | 852 | L | 6.2 | 0.49 |
| 207 | 207 | 855 | G | 5.2 | 0.40 |
| 273 | 273 | 921 | I | 9.8 | 0.33 |
| 274 | 274 | 922 | D | 9.9 | 0.76 |
| 277 | 277 | 925 | Q | 5.3 | 0.25 |
| 278 | 278 | 926 | S | 3.8 | 0.37 |
| 280 | 280 | 928 | N | 0.0 | 0.40 |
| 282 | 282 | 930 | S | 4.5 | 0.30 |
| 283 | 283 | 931 | T | 8.1 | 0.61 |
| 284 | 284 | 932 | M | 7.0 | 0.36 |
| 292 | 292 | 940 | E | 9.7 | 0.27 |
| 294 | 294 | 942 | K | 5.0 | 0.26 |
| 296 | 296 | 944 | P | 3.4 | 0.38 |
| 297 | 297 | 945 | D | 3.3 | 0.33 |
| 298 | 298 | 946 | G | 8.0 | 0.33 |
| 299 | 299 | 947 | M | 5.5 | 0.41 |

(rSASA on the isolated protein monomer, Shrake-Rupley 1.4 A; trimer and crystal-contact burial not included.)

## 3. Epitope 1 (target residues < 4.5 A from scFv A5 heavy atoms)

**24 residues.** PDB ranges `78, 82-86, 93-98, 100-102, 135-139, 141, 232, 234-235`; construct ranges `78, 82-86, 93-98, 100-102, 135-139, 141, 232, 234-235`.

| PDB | Construct | UniProt | aa | min d (A) | atom pairs | Ab chain | rSASA |
|---|---|---|---|---|---|---|---|
| 78 | 78 | 726 | R | 3.90 | 2 | L | 0.35 |
| 82 | 82 | 730 | K | 3.48 | 6 | HL | 0.41 |
| 83 | 83 | 731 | T | 3.33 | 6 | H | 0.34 |
| 84 | 84 | 732 | S | 3.36 | 13 | H | 0.15 |
| 85 | 85 | 733 | F | 2.55 | 27 | H | 0.45 |
| 86 | 86 | 734 | H | 3.46 | 10 | H | 0.51 |
| 93 | 93 | 741 | K | 4.42 | 1 | H | 0.53 |
| 94 | 94 | 742 | Y | 3.51 | 19 | H | 0.37 |
| 95 | 95 | 743 | E | 2.52 | 44 | H | 0.67 |
| 96 | 96 | 744 | Y | 4.12 | 9 | H | 0.09 |
| 97 | 97 | 745 | P | 3.21 | 30 | HL | 0.73 |
| 98 | 98 | 746 | W | 3.73 | 6 | H | 0.12 |
| 100 | 100 | 748 | T | 2.53 | 28 | L | 0.74 |
| 101 | 101 | 749 | A | 3.64 | 13 | L | 0.18 |
| 102 | 102 | 750 | K | 3.23 | 52 | L | 0.62 |
| 135 | 135 | 783 | Y | 3.45 | 5 | L | 0.11 |
| 136 | 136 | 784 | L | 4.09 | 1 | L | 0.05 |
| 137 | 137 | 785 | D | 2.44 | 24 | L | 0.31 |
| 138 | 138 | 786 | Q | 3.55 | 5 | L | 0.52 |
| 139 | 139 | 787 | L | 3.05 | 23 | L | 0.28 |
| 141 | 141 | 789 | P | 4.19 | 1 | L | 0.46 |
| 232 | 232 | 880 | D | 3.96 | 1 | L | 0.62 |
| 234 | 234 | 882 | G | 3.87 | 1 | L | 0.36 |
| 235 | 235 | 883 | F | 4.27 | 3 | L | 0.27 |

- Overlap Epitope 1 / glycan coldspots: none. Epitope residues adjacent to a missing loop (+-2 of a gap): S84 F85 H86.

### Cleaned files

- `target_full_5LJY.pdb`: chain A, 374 standard residues (15-414, PDB numbering), 2908 atoms, 0 HETATM, altloc column non-blank: 0, waters: 0.
- `target_full_5LJY_1idx.pdb`: same atoms, renumbered to construct numbering 15-414 (374 residues; identical to PDB numbering: True).

## 4. Antibody fragment (scFv A5) - `ref_scfv.fasta`

- Chains H, L carry the same SEQRES (identical: True, 281 aa with leader/tags). Chain **H** models VH (113 aa resolved), chain **L** models VL (107 aa resolved); the linker is not modelled.
- Core scFv (VH-linker-VL), **236 aa**; VH 1-113, linker 114-129, VL 130-236:

```
QVQLQESGPGLVKPSETLSLTCVVSGGSISSSNWWSWVRQPPGKGLEWIGEIYHSGSPNYNPSLKSRVTISVDKSKNQFSLKLSSVTAADTAVYYCARQMRQWGQGTLVTVSSGGGGSGGGGSGGSALSSELTQDPAVSVALGQTVRITCQGDSLRSYYASWYQQKPGQAPVLVIYGKNNRPSGIPDRFSGSSSGNTASLTITGAQAEDEADYYCNSRDSSGNHNVFGGGTKLTVL
```

| Motif | Count | Positions (core numbering, region) |
|---|---|---|
| NG | 0 | none |
| NS | 1 | NS216 (VL) |
| ND | 0 | none |
| N-X-S/T (X!=P) | 0 | none |

- Cysteines (4): C22 (VH), C96 (VH), C150 (VL), C215 (VL) - even number, consistent with one intradomain disulfide per V domain.
- Motifs on the full SEQRES including leader and tags: NG 0, NS 1, ND 0, N-X-S/T (X!=P) 0 (core: NG 0, NS 1, ND 0, N-X-S/T (X!=P) 0), so the leader/tags add none.
- `NG`/`NS`/`ND` are deamidation/isomerisation liabilities; N-X-S/T is an N-glycosylation sequon if the scFv is expressed in eukaryotic cells.

## 5. Epitope 2 - mapped from 6Z06 (Puumala Gc + Fab 4G2)

- Target homolog: chain **A** (Envelope Polyprotein; 422 resolved, 668-1101); antibody chains: H (Fab 4G2 Heavy Chain), L (Fab 4G2 Light Chain).
- Contact residues on 6Z06 chain A (< 4.5 A): **17**: H723 E725 I726 Q727 K805 I806 V807 S808 R810 N831 Q851 P852 S853 T875 S944 A945 S946
- BLOSUM62 alignment of the 6Z06 chain to `target_457`: 449 aligned positions, 63% identity (Puumala vs Hantaan).
- Mapped epitope: 17 of 17 contact residues have a counterpart in 5LJY; 17 are resolved in both structures.
- **Epitope-only CA superposition** (17 CA): RMSD **0.87 A**; sequence identity at the epitope **4/17 = 24%**.
- **Surrounding-domain superposition** (aligned CA within 15 A of the epitope; 122 CA, outlier-pruned core 118): core RMSD 1.22 A (unpruned 1.38 A, identity in core 64%); RMSD of the epitope CA under this fit **1.20 A** (max 2.2 A).

| 6Z06 res | aa | Construct | 5LJY PDB | aa | UniProt | same aa | CA dist under domain fit (A) |
|---|---|---|---|---|---|---|---|
| 723 | H | 65 | 65 | G | 713 | x | 0.6 |
| 725 | E | 67 | 67 | D | 715 | x | 0.7 |
| 726 | I | 68 | 68 | V | 716 | x | 1.1 |
| 727 | Q | 69 | 69 | H | 717 | x | 1.1 |
| 805 | K | 147 | 147 | K | 795 | = | 1.0 |
| 806 | I | 148 | 148 | I | 796 | = | 0.9 |
| 807 | V | 149 | 149 | I | 797 | x | 1.0 |
| 808 | S | 150 | 150 | T | 798 | x | 0.9 |
| 810 | R | 152 | 152 | R | 800 | = | 0.3 |
| 831 | N | 173 | 173 | N | 821 | = | 1.3 |
| 851 | Q | 193 | 193 | S | 841 | x | 0.8 |
| 852 | P | 194 | 194 | Q | 842 | x | 1.1 |
| 853 | S | 195 | 195 | G | 843 | x | 1.3 |
| 875 | T | 217 | 217 | S | 865 | x | 1.9 |
| 944 | S | 287 | 287 | T | 935 | x | 1.1 |
| 945 | A | 288 | 288 | D | 936 | x | 2.2 |
| 946 | S | 289 | 289 | E | 937 | x | 1.7 |

**Epitope 2 (5LJY PDB numbering): 17 residues**, `65, 67-69, 147-150, 152, 173, 193-195, 217, 287-289`; construct numbering is identical; UniProt = +648.
- Overlap with Epitope 1: none; with glycan coldspots: none; adjacent (+-2) to a missing loop: none.
- Distance between the two epitopes in 5LJY: closest CA-CA 13.6 A; centroid-centroid 35.9 A.

## 6. Conformational check 5LJY vs 5LJZ (one protomer)

- 5LJZ chain A: 410 resolved (6-415); mismatches vs UniProt: H115->W; 374 CA common with 5LJY (matched through the UniProt construct numbering).
- Local superposition = all common CA within 15 A of any epitope CA in 5LJY, plain least-squares (no pruning) and also outlier-pruned (3 A); RMSDs reported over the neighbourhood and over the epitope CA only.

| Region | Neighbourhood CA | RMSD neighbourhood (A) | RMSD epitope CA (A) | max epitope CA dev (A) | pruned core CA | pruned core RMSD (A) | RMSD epitope CA, pruned fit (A) |
|---|---|---|---|---|---|---|---|
| Epitope 1 (24 CA) | 118 | 1.57 | 1.47 | 3.3 | 110 | 1.19 | 1.49 |
| Epitope 2 (17 CA) | 121 | 1.68 | 1.65 | 5.0 | 114 | 1.39 | 1.68 |

Reading: compare the epitope RMSD with the pruned-core RMSD of its own neighbourhood. Similar values mean the epitope deforms no more than the surrounding domain; the 3.0 A resolution of 5LJY alone implies coordinate noise of several tenths of an A. No absolute pass/fail threshold is applied.

Supplementary - global view: a single superposition of all 374 CA gives 24.8 A, so the molecule moves as **3 rigid groups** (CA deviation < 3.0 A, >= 20 residues):

| Group | N res | PDB ranges | CA RMSD pre/post (A) | Rotation vs RB1 (deg) | Epitope 1 res | Epitope 2 res |
|---|---|---|---|---|---|---|
| RB1 | 163 | 63-85, 93-107, 130-154, 190-250, 255-296 | 1.41 | 0 | 23/24 | 16/17 |
| RB2 | 95 | 320-414 | 0.78 | 140 | 0/24 | 0/17 |
| RB3 | 81 | 24-62, 155-187, 297-311 | 0.93 | 27 | 0/24 | 0/17 |
| none | 35 | 15-23, 86-92, 251-254, 310-319 | - | - | 1 | 1 |

## 7. Files

`target_report.md`, `target_config.json`, `target_full_5LJY.pdb`, `target_full_5LJY_1idx.pdb`, `target_457.fasta`, `ref_scfv.fasta`, `inspect.pml`, `ca_displacement_5LJY_5LJZ.csv` (all in `gc_project/`).
