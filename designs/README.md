# Working design tables

`ranked.csv` is our table — any columns we find useful, one row per design.
`scripts/make_submission.py` reads it and exports the two columns Adaptyv wants.

Suggested columns:

| column | meaning |
|--------|---------|
| `name` | unique, `[A-Za-z0-9._-]` only, e.g. `gc_a5_mini_0042` |
| `sequence` | one chain, <= 250 aa, 20 standard residues |
| `method` | bindcraft / rfdiffusion+mpnn / boltzgen / … |
| `format` | miniprotein / peptide / vhh / scfv |
| `site` | a5 / novel-… |
| `length` | aa |
| `ipsae` | interface pAE-derived score from the predicted complex |
| `iptm`, `plddt`, `pae_interface` | the usual prediction scores |
| `cluster` | sequence/structure cluster id, for diversity |
| `notes` | anything a human needs to know |

`logs/` is for raw tool output — gitignored, keep it local.
