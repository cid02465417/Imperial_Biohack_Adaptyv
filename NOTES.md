# Aide-mémoire des outils (état au 2026-11-27)

## Avant de lancer (PowerShell, depuis `C:\Hackathon Adaptyv`)

```powershell
$env:PYTHONUTF8="1"
```

Python : toujours `.venv\Scripts\python.exe` (3.12). Modal 1.6.4 : ne pas mettre à jour avant la fin du hackathon.

Forme générale :

```powershell
.venv\Scripts\python.exe -m modal run biomodals/modal_<outil>.py <options>
```

Les résultats vont dans `.\out\<outil>\` sauf si `--out-dir` est donné.

## État

| Outil | État |
|---|---|
| GPU Modal (`test_gpu.py`) | OK |
| BoltzGen | OK, un design d'essai |
| ProteinMPNN / SolubleMPNN (`modal_ligandmpnn.py`) | OK, GPU vérifié |
| ESM2 | OK en Python 3.11, sur `cuda` |
| UniProt, PDB (accès web) | OK, répondent |
| BindCraft | OK : 1 trajectoire en environ 5 min, aucun design accepté (normal avec une seule) |
| IgGM | installation OK en 3.11 (GPU visible), aucun vrai calcul |
| AlphaFold | OK, GPU vérifié ; envoie toujours les séquences au serveur MSA public |
| Protenix | OK avec `--no-use-msa` (par défaut il utilise un MSA) |
| Boltz via biomodals (`modal_boltz.py`) | **NE MARCHE PAS** (conflit protobuf dans l'image) : utiliser `boltz_simple.py` |
| Tamarind (MCP) | un job Boltz réussi ; réauthentifier via `/mcp` si les outils manquent |
| `pipeline.py` (BoltzGen, SolubleMPNN, Chai) | OK de bout en bout : `.venv\Scripts\python.exe pipeline.py --target-seq SEQ --name essai1` |
| `boltz_simple.py` (Boltz sans biomodals) | **OK** : `.venv\Scripts\python.exe -m modal run boltz_simple.py --input-faa x.fasta` (sans MSA par défaut) |
| Tamarind, job `test_ubiquitine_dimere` (Boltz) | OK : terminé en moins d'une minute (sans MSA), ipSAE calculé |
| DiffDock | installation OK après `setuptools<81`, aucun vrai calcul |
| Chai | OK, GPU vérifié |
| Germinal | reste en Python 3.10, non testé |
| `usalign`, `pdb2png` | OK |
| `sasa` | OK |
| `esmfold2` | **NE MARCHE PAS** : dépendance `github.com/Biohub/transformers` introuvable ; passer par Tamarind |
| `esmfold2_binder_design` | non lancé, utilise la même dépendance : même échec attendu |
| `af2rank` | OK |
| `afdesign` | **NE MARCHE PAS** : conflit de versions NumPy dans l'image, non corrigé |
| `rso` | OK : produit `backbone.pdb` et `binder_design_scores.csv` (copie aussi des fichiers de cache inutiles dans la sortie) |
| `anarci`, `faspr`, `germinal`, `mber`, `minimap2`, `nextflow_example`, `tmol` | non testés |

## Commandes vérifiées

SolubleMPNN (la commande du skill échoue, il manque le chemin du modèle) :

```powershell
.venv\Scripts\python.exe -m modal run biomodals/modal_ligandmpnn.py --input-pdb backbone.pdb --params-str "--model_type soluble_mpnn --checkpoint_soluble_mpnn /LigandMPNN/model_params/solublempnn_v_48_020.pt --chains_to_design A"
```

BoltzGen :

```powershell
.venv\Scripts\python.exe -m modal run biomodals/modal_boltzgen.py --input-yaml design.yaml --protocol protein-anything --num-designs 1
```

## Pièges

- **Chaînes** : vérifier quelle lettre est le binder avant MPNN. Dans la sortie de BoltzGen testée, le binder était `A` et la cible `B`, à l'inverse du YAML.
- **Germinal et Python 3.10** : ajouter `$env:MODAL_IMAGE_BUILDER_VERSION="2025.06"` (non testé). ESM2, DiffDock et IgGM sont passés en 3.11 et n'en ont plus besoin.
- **GPU** : selon le script, la variable est `GPU` ou `MODAL_GPU` (voir en tête de fichier).
- **Modal** : trop de lancements simultanés sont refusés (`App create rate limit exceeded`) ; les espacer.
- **Boltz** : `--use_msa_server` est actif par défaut et envoie les séquences à un serveur public. Pour l'éviter : YAML avec `msa: empty` et `--params-str "--seed 42"`.
- **Boltz** : `modal_boltz.py` désactive la vérification SSL.

## Correctifs appliqués dans `biomodals` (commit local, branche `corrections-hackathon`, rien de poussé)

- Chemins renvoyés en texte (`str(...)`) pour Windows, 14 scripts.
- `modal_ligandmpnn.py` : `setuptools<81`.
- `modal_esm2_predict_masked.py` : modèle envoyé sur le GPU ; Python 3.11, torch 2.2.1.
- `modal_diffdock.py`, `modal_iggm.py` : Python 3.11.
- `modal_boltz.py` : `.micromamba(python_version="3.11")`.

Voir : `git -C biomodals diff`
