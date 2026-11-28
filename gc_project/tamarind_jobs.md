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

## Third submission of the same two jobs (this session, 2026-11-28 17:21)

The 10-design jobs were resubmitted on a **third** Tamarind account — the key this Claude Code session holds.
`getJobs` returned an empty job list beforehand, so this is neither the `colleague` nor the `martin` account and the two job
names were free. The API does not identify the key's owner; `tamarind_jobs.json` records it as `session-c`.

| Job name | Tool | Status | Hotspots (1-indexed on the 297 aa target) | Estimated runtime |
|---|---|---|---|---|
| `gc-mosaic-epi1-n10` | `mosaic-hallucinate` | In Queue (17:21:27) | `A71,A80,A81,A83,A86,A88,A123,A125` | 3.0 h (1 job) |
| `gc-mosaic-epi2-n10` | `mosaic-hallucinate` | In Queue (17:21:37) | `A51,A53,A54,A55,A133,A134,A136,A138,A179,A180,A181` | 3.0 h (1 job) |

Settings, identical for both: model Boltz-2 (schema default), `binderLength` 100, `numDesigns` 10, `noCysteine` true,
`designPreset` Default, `optimizer` Simplex APGM, and the nine requested loss terms. No `designSeed` was set, so each run
draws a fresh seed and these are independent draws rather than repeats of the other accounts' runs.

**Cysteine exclusion is supported.** `mosaic-hallucinate` has a boolean `noCysteine` (*Exclude Cysteine*, default `true`,
"Keep cysteine out of the designed binder."). It was passed explicitly as `true` and is present in the settings read back
from `getJobs`, so it was not silently dropped. Coldspots remain unsupported and were not passed.

Checks run before submitting:
* The 297 aa `targetSequence` in `mosaic_inputs.json` is byte-identical to residues 15–311 of
  `data/target/Gc_ectodomain_649_1105.fasta` (the 457 aa ectodomain `prep_target.py` writes as `target_457.fasta`,
  which is not committed). Confirmed in this session, not taken on trust.
* All 19 hotspots resolve to real residues on that 297 aa sequence: epitope 1 = F,Y,E,P,T,K,D,L; epitope 2 = G,D,V,H,K,I,T,R,S,Q,G.
  Epitope 1 reproduces the six buried-area hotspots in `CLAUDE.md` (PDB A85,A95,A97,A100,A102,A137) plus A94 and A139.
* `validateJob` returned `valid: true` for both with **no** `mutatedFields` warning, so nothing was altered or dropped.
* `estimateTime`: 1 job, 10800 s = 3.0 h each, tier Free — under the 4 h per-job free-tier cap that refused the earlier
  100-design jobs. That figure is a constant 18 min/design estimate, not a measurement.
