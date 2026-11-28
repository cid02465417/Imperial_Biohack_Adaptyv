# Tamarind jobs (2026-11-28)

Tamarind identifies jobs by **job name** (no separate numeric ID is returned by the API).

| Job name | Tool | Status when written | Notes |
|---|---|---|---|
| `gc-stratA-biophi-baseline` | `biophi` | In Queue (submitted 15:58:10) | **Baseline scoring only** (see below), VH 113 aa + VL 107 aa, Kabat, OASis threshold `relaxed` |
| `gc-mosaic-epi1-len100` | `mosaic-hallucinate` | **NOT SUBMITTED** - HTTP 400 | estimated ~30 h, over the 4 h free-tier limit |
| `gc-mosaic-epi2-len100` | `mosaic-hallucinate` | **NOT SUBMITTED** - HTTP 400 | same reason |

## Strategy A: what the Tamarind BioPhi tool can and cannot do
`biophi` is a *scoring* tool (OASis identity / percentile for VH and VL, variable domains only). It does not generate variants and has no option
to freeze CDRs, so "20 framework-optimised variants with frozen CDRs (not NS216)" is **not** possible with it. Only a baseline humanness score of the wild-type
scFv A5 was submitted. Variant generation would need the `sapiens` package run locally with a CDR mask (CDR-L3 contains `NS216`, core numbering).

## Strategy B: Mosaic on Tamarind differs from the request
* Input is a **sequence**, not a PDB: the 271-residue PDB crop cannot be uploaded. The sequence submitted is construct residues 15-311 of UniProt P08668
  (297 aa, includes the 3 loops unresolved in 5LJY); Boltz-2 predicts the target itself.
* **Hotspot numbering = position in that sequence**: position = PDB number - 14 (verified residue by residue, see `mosaic_inputs.json`).
  Epitope 1: `A71,A80,A81,A83,A86,A88,A123,A125`; Epitope 2: `A51,A53,A54,A55,A133,A134,A136,A138,A179,A180,A181`.
* `binderLength` is a **single fixed integer**, so 80-120 is not possible in one job; 100 (midpoint) was used.
* There is **no coldspot parameter**; the 23 coldspots could not be passed.
* Loss weights as requested (names mapped: Binder-target contact 1.0, Within-binder contact 1.0, Within-binder PAE 0.4, pLDDT 0.1,
  Target-to-binder PAE 0.05, Binder-to-target PAE 0.05, ipTM 0.025, pTM energy 0.025) plus `ProteinMPNN recovery`.
  **The weight of ProteinMPNN recovery (0.5) was my assumption** - it was not specified. No SolubleMPNN term exists in this tool.
* Cysteine excluded (`noCysteine: true`), 100 designs, model Boltz-2.
* Tamarind refused both jobs: "estimated to run ~30.0h, over the 4h free-tier limit. Reduce the requested count or email info@tamarind.bio to upgrade."
