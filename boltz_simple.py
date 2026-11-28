"""Boltz-2 sur Modal, sans dépendance à biomodals.

Exemple (depuis la racine du projet) :
    .venv\\Scripts\\python.exe -m modal run boltz_simple.py --input-faa complexe.fasta

Chaque enregistrement du FASTA devient une chaîne protéique (A, B, ...).
Par défaut aucune séquence ne sort de Modal (pas de MSA). Ajouter --use-msa
pour interroger le serveur MSA public.
"""

import os
from datetime import datetime
from pathlib import Path

import modal

CACHE = "/boltz-models"
weights = modal.Volume.from_name("boltz-models", create_if_missing=True)
image = modal.Image.debian_slim(python_version="3.11").pip_install("boltz[cuda]==2.2.1")
app = modal.App("boltz-simple", image=image)


@app.function(gpu=os.environ.get("GPU", "L40S"), timeout=60 * 60, volumes={CACHE: weights})
def predict(yaml_str: str, use_msa: bool) -> list:
    import subprocess
    from tempfile import TemporaryDirectory

    with TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "input.yaml", Path(tmp) / "out"
        inp.write_text(yaml_str)
        cmd = ["boltz", "predict", str(inp), "--out_dir", str(out), "--cache", CACHE,
               "--seed", "42", "--write_full_pae"]
        if use_msa:
            cmd.append("--use_msa_server")
        subprocess.run(cmd, check=True)
        files = [(f.relative_to(out).as_posix(), f.read_bytes()) for f in out.rglob("*") if f.is_file()]
    # boltz peut sortir avec le code 0 sans rien prédire
    if not any(name.endswith(".cif") for name, _ in files):
        raise RuntimeError("Boltz n'a produit aucune structure : voir les messages ci-dessus")
    return files


@app.local_entrypoint()
def main(input_faa: str, use_msa: bool = False, out_dir: str = "./out/boltz_simple", run_name: str = ""):
    records = Path(input_faa).read_text().split(">")[1:]
    seqs = ["".join(r.split("\n")[1:]).strip() for r in records]
    assert seqs and all(seqs), "FASTA vide ou mal formé"
    yaml_str = "sequences:\n"
    for chain, seq in zip("ABCDEFGHIJ", seqs):
        yaml_str += f"  - protein:\n      id: {chain}\n      sequence: {seq}\n"
        if not use_msa:
            yaml_str += "      msa: empty\n"

    dest = Path(out_dir) / (run_name or datetime.now().strftime("%y%m%d%H%M"))
    for name, content in predict.remote(yaml_str, use_msa):
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
    print(f"Résultats : {dest}")
