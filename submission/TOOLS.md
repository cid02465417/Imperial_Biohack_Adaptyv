# Tools used — [TEAM NAME]

*This is submission file #2: the brief asks for "a short note on the tools
used" alongside the CSV. Keep it to one page. Fill in and delete these italics.*

**Target:** Hantaan virus Gc ectodomain, UniProt P08668 residues 649–1105
(the Acro PRN-V52H4 construct). Structures: PDB 5LJY (Gc + scFv A5, 3.0 Å),
5LJZ (Gc alone, 1.6 Å).

**Site targeted:** [the scFv A5 epitope, UniProt 726 / 730–734 / 741–750 /
783–789 / 880–883, derived from 5LJY at a 4.5 Å heavy-atom cutoff]

**Target preparation:** [cropped to UniProt 686–923 (212 of 457 residues) to fit
on one GPU / used the full ectodomain]

## Pipeline

| Step | Tool + version | What it did |
|------|---------------|-------------|
| 1 | [BindCraft vX] | [N backbones against hotspots …] |
| 2 | [ProteinMPNN vX] | [N sequences per backbone, temperature …] |
| 3 | [Boltz-2 vX] | [complex prediction, N recycles, N seeds] |
| 4 | [ipSAE] | [scoring and ranking] |
| 5 | [filters] | [expression/fold filters, diversity clustering] |

**Hardware:** [e.g. one A100 40GB on Colab, ~N GPU-hours]

**Ranking metric:** [ipSAE on the predicted complex, plus …]

**Designs generated:** [N] → **submitted:** [N]

**Orchestration:** [e.g. Claude Code with the Adaptyv Protein Design Skills /
scripts run directly — say which, honestly]

**Code:** [repo URL if public]
