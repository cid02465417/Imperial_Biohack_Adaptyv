# Hantaan Gc binder design: pipeline reproductible

Everything we ran for the target (Hantaan virus Gc, UniProt P08668 construct 649-1105; PDB 5LJY = Gc + scFv A5, 5LJZ = post-fusion Gc, 6Z06 = Puumala Gc + Fab 4G2).
Branch: `gc-project-code` (`git fetch && git checkout gc-project-code`, then work in `gc_project/`).

## 0. Setup

* Python 3.12, `pip install -r gc_project/requirements.txt` (biopython, numpy; enough for steps 1, 4, 5 and 6).
* Modal (steps 2-3): `pip install modal==1.6.4`, `modal setup`. Every GPU command bills the workspace that is active: use `--profile <name>` to choose.
* Tamarind: only through its MCP tools / web UI (no script).
* Strategy A (`stratA_sapiens_variants.py`) needs `sapiens` in its **own** venv (it conflicts with the rest).
* Run scripts with `python -I` and from the repo root (they resolve their own folder, so the working directory does not matter).

## 1. Numbering (the one thing that bites)

* UniProt = construct + 648. 5LJY chain A **PDB numbering = construct numbering**. All hotspots/coldspots/epitopes below are in PDB numbering.
* BoltzGen target = `5LJY.cif` chain A, `include res_index 15..311`; Mosaic target = construct residues 15-311 as a 297-aa sequence, 1-indexed position = PDB - 14, 0-indexed = PDB - 15.
* Epitope 1 (24 res, scFv A5): `78,82,83,84,85,86,93,94,95,96,97,98,100,101,102,135,136,137,138,139,141,232,234,235`
  hotspots full `85,94,95,97,100,102,137,139`, tight `95,97,100,102`.
* Epitope 2 (17 res, mapped from 6Z06): `65,67,68,69,147,148,149,150,152,173,193,194,195,217,287,288,289`
  hotspots full `65,67,68,69,147,148,150,152,193,194,195`, tight `67,68,148,150,195`.
* Coldspots (19, glycan around N280, must stay untouched): `34,191,203,204,207,273,274,277,278,280,282,283,284,292,294,296,297,298,299`.

## 2. Scripts, in the order they were used

| Step | Script | What it does | Status |
|---|---|---|---|
| Target | `prep_target.py` | downloads 5LJY/5LJZ/6Z06 + UniProt, writes `target_report.md`, `target_config.json`, `target_457.fasta`, `ref_scfv.fasta`, `inspect.pml` | run, cross-checked |
| Target | `crop_target.py` | `target_crop_15_311.pdb`, verifies all hot/coldspots exist | run |
| Target | `select_hotspots.py` | tight sub-patches (max CA span 16 A) -> `hotspots_tight.json` | run |
| Design | `run_boltzgen_modal.py` | BoltzGen miniproteins (80-120 aa) on Modal, `--sanity` / `--full --confirm` / `--download`, `--only` resumes workers | run: batches 1 and 2 (800 designs) |
| Design | `run_boltzgen_epi1b_modal.py` | same, epitope-1 sub-patch B (hotspots 100,102,137,139), 100 designs -> `boltzgen_epi1_subpatchB_raw.csv` | run, **not audited** |
| Design | `run_boltzgen_vhh_modal.py` | BoltzGen `nanobody-anything` (VHH, CDR design) -> `boltzgen_vhh_raw.csv` (100 VHH) | run, **not audited**; VHH framework has Cys by design, so Gate A (0 Cys) would reject them: use a VHH-specific gate |
| Design | `gc_tamarind_boltzgen_epi1.yaml`, `..._epi2.yaml`, `tamarind_jobs.json/.md` | BoltzGen via Tamarind (130 designs in `modal_results/tamarind_metrics/`) | run |
| Design | `run_bindcraft_modal.py` | BindCraft2 on Modal | smoke test only, never a full run |
| Design | `run_mosaic_modal.py`, `mosaic_worker.py`, `mosaic_inputs.json` | Mosaic (Boltz-2) on Modal | sanity run only (poor: i_pTM 0.25, 1/4 hotspots); the 2 Tamarind Mosaic jobs `gc-mosaic-epi1-n10` / `epi2-n10` were still running when this was written |
| Design | `stratA_sapiens_variants.py` | Sapiens humanisation variants of scFv A5 | **written, never run** |
| Calibration | `run_boltz_control_modal.py`, `analyze_boltz_control.py`, `boltz_control_results.md` | Boltz-2 on the known scFv A5 / Gc complex (with and without MSA); i_pTM is noisy | run |
| Triage | `run_gate1_audit.py` | Gate A (developability) + Gate B (geometry) + informational Ig-like / ubiquitin-like flags + tiers | run on the 930 designs |
| Triage | `run_cross_epitope_check.py` | which epitope each Gate-A design really binds (E1, E2, both, neither) and coldspot contact | run |
| Triage | `make_candidate_lists.py` | the two shareable lists in `candidates/` | run |
| Glue | `make_master_from_boltzgen.py` | BoltzGen output folder -> candidates table for the audit | tested on one worker folder |

`boltzgen_master_raw.csv` is the table of the 930 audited designs (batch 1 + batch 2 on Modal + Tamarind). Inputs of the audit: this table and the refolded CIFs it points to.

## 3. Audit rules (what "passes" means)

* **Gate A** developability: 0 Cys, Ala <= 20 %, K+E <= 55 %, no homopolymer of 5 or more.
* **Gate B** geometry: heavy atoms within 4.5 A of the binder; >= 2 tight or >= 3 full hotspots of the intended epitope; 0 coldspots touched; target = longest chain, numbering verified against the reference sequence.
* **Flags (informational, nothing is rejected by them in the audit)**: Ig-like = identity > 35 % to scFv A5 VH/VL or framework motifs; ubiquitin-like = identity > 40 % to ubiquitin (identical aligned positions / design length, local BLOSUM62 alignment). The Ig-like threshold was calibrated against shuffled sequences.
* **Tiers** (by i_pTM, for sending to Boltz-2 / ipSAE): Tier 1 >= 0.50, Tier 2 0.35-0.50.
* i_pTM of BoltzGen refolding is noisy between diffusion samples: do not use it as the only ranking criterion.

Numbers on our data: 930 designs -> 717 pass Gate A -> 118 pass Gate B for their intended epitope (Tier 1: 3, Tier 2: 3). The cross-epitope check keeps **239** designs that bind E1 and/or E2 with 0 coldspots (118 on the intended epitope, 121 on the other one): **39 clean + 200 flagged** (`candidates/`).

## 4. Run the same analysis on your own candidates (BoltzGen output)

You need a BoltzGen output folder with `final_ranked_designs/all_designs_metrics.csv` and the complexes `rank*_<id>.cif` (Tamarind job folder, or `modal volume get <volume> <run>/<worker> <dir>`).

```powershell
# 1. candidates table (repeat per folder, then concatenate the CSVs if you want one table)
python -I gc_project/make_master_from_boltzgen.py --run-dir <folder> --epitope epitope1 --prefix friendA --out friendA_master.csv --absolute-paths
# 2. gates + flags + tiers
python -I gc_project/run_gate1_audit.py --master friendA_master.csv --tag friendA --out-dir friendA_out
# 3. which epitope does each design bind
python -I gc_project/run_cross_epitope_check.py --audit friendA_out/gate1_audit_friendA.csv --out friendA_out/cross_friendA.csv
# 4. clean / flagged lists
python -I gc_project/make_candidate_lists.py --cross friendA_out/cross_friendA.csv --audit friendA_out/gate1_audit_friendA.csv --out-dir friendA_candidates
```

* `--epitope` is the site the batch was designed for; it only picks the hotspot list of Gate B. The cross-epitope check tests both sites anyway.
* A master table from another tool needs these columns: `name,sequence,epitope(epitope1|epitope2),length,n_cys,i_pTM,min_pae,source,cif_path`. The structure must contain the 5LJY chain A residues 15-311 (PDB numbering) as the longest chain and the binder as the second chain; a numbering mismatch stops the script.
* With relative `cif_path`, pass `--cif-root <folder>` to steps 2 to 4.
* Sequences for the Adaptyv submission: one chain <= 250 aa, 20 standard residues, `submission/designs.csv` (`name,sequence`, best first).
* Default runs on our data must still print 930 / 717 / 118 / 3 / 3 and 239 good.

## 5. Not in git (too big or regenerable)

`data/` (downloaded by `prep_target.py`), `modal_results/old_workspace_full_*`, `resume_results/`, `batch2/` (all CIFs of the 930 designs, about hundreds of MB), `tamarind_structures/`, logs. In git: the 118 Gate-passing CIFs (`gate1_pass_cif/`), the 239 CIFs of the two lists (`candidates/cif/`), and all CSV tables. Ask the owner of the Modal workspaces for the raw volumes (`gc-boltzgen-out`, `gc-boltzgen-epi1b-out`, `gc-boltzgen-vhh-out`) if you need the other structures.

## 6. Known limits

* Gate B and the cross-epitope check look at the **refolded BoltzGen complex only**; nothing was validated by an independent predictor yet (Boltz-2 / ipSAE on the lists is the next step, handled by a teammate).
* No design was tested experimentally. "Clean" means: passes our developability and geometry rules and is not similar to an antibody or ubiquitin, not that it binds.
* Epitope 2 comes from the Puumala Gc / Fab 4G2 structure mapped onto Hantaan Gc, so it is less certain than Epitope 1.

## 7. Score the candidate lists on Modal (Boltz-2 + ipSAE)

```bash
pip install modal==1.6.4 && modal setup          # once; --profile picks the billed workspace
modal run modal_apps/boltz_score.py::warm        # once per workspace: cache weights
modal run modal_apps/boltz_score.py::prepare_msa # once per workspace: target MSA
modal run modal_apps/boltz_score.py::candidates --limit 5            # smoke test, clean list
modal run modal_apps/boltz_score.py::candidates --which clean        # 39 designs -> designs/ranked_clean.csv
modal run modal_apps/boltz_score.py::candidates --which flagged      # 200 designs -> designs/ranked_flagged.csv
```

`--which both` runs clean first, then flagged. Output is ranked by ipSAE and carries `nres1`/`nres2`
(an ipSAE of 0 with `nres1=nres2=0` means no interface was predicted, a real zero) plus the audit columns
(`aimed_epitope`, `i_pTM`, flags). The entrypoint is `::main` for a generic CSV and `::candidates` for these lists.
Target is the full 457-aa ectodomain, not the 15-311 crop the designs were made against. ipSAE is a relative
ranking with no pass threshold, and Boltz-2 is related to BoltzGen, so this is not independent validation.
