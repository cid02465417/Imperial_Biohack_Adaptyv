# Note on the tools used (Hantaan virus Gc binders, 18 designs, ranked best first)

**Generation.** BoltzGen (Modal GPUs, de novo, target = 5LJY chain A, residues 15-311, hotspots on epitope 1 / epitope 2, glycan region around N280 excluded): miniproteins 80-120 aa,
short scaffolds, VHH (`nanobody-anything`) and an epitope-1 sub-patch run; also BoltzGen on Tamarind. About 1,400 designs.
**Filters.** Developability (0 Cys for miniproteins, Ala <= 20 %, K+E <= 55 %, no homopolymer >= 5), geometry on the BoltzGen complex (hotspot contacts <= 4.5 A, no contact with the 19 residues around
N280), cross-epitope check (designs are tested against both epitopes), Ig-like / ubiquitin-like flags.
**Validation.** Boltz-2 complex (target MSA, binder `msa: empty`, 5 samples, 3 recycling steps) scored with ipSAE (pae/dist cutoff 15/15, Adaptyv's script), site required in >= 3/5 models and 0 coldspot in the
best model; Boltz-2 monomer (binder alone, 3 samples): pLDDT >= 0.80 and RMSD vs the bound form <= 2.5 A. Controls: scFv A5 (ipSAE 0.24 with MSA), shuffled sequences (can reach 0.2-0.6 off-site, hence the site check).
**Extra checks (inconclusive).** AlphaFold 3 (AlphaFold Server, N-acetylglucosamine on N280) and ColabFold AF2-multimer did not reproduce Boltz-2 interfaces and did not recover the scFv A5 control at the right site,
so they were not used to remove designs; AlphaFold 3 ranking score is listed for information. The rank-1 design (teammate) was additionally checked with Chai-1 (0 coldspot contacts).
**Ranking.** Rank 1 = highest Boltz-2 ipSAE with an independent Chai-1 confirmation; then our shortlist by Boltz-2 ipSAE (mean of 5 samples). Nothing here is experimentally validated.
