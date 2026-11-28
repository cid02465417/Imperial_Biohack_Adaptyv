"""Chaîne BoltzGen -> SolubleMPNN -> Chai sur Modal.

Exemple (depuis la racine du projet) :
    .venv\\Scripts\\python.exe pipeline.py --target-seq MQIF... --name essai1

Teste la mécanique de bout en bout. Le tri est minimal : la séquence MPNN de plus
haute confiance, issue du design BoltzGen classé premier.
"""

import argparse
import ast
import os
import re
import shlex
import struct
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
AA3 = dict(zip(
    "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(),
    "ARNDCQEGHILKMFPSTWYV",
))
SOLUBLE = "/LigandMPNN/model_params/solublempnn_v_48_020.pt"


def modal_run(script, *args):
    print(f"\n=== {script}", flush=True)
    env = {**os.environ, "PYTHONUTF8": "1"}
    cmd = [sys.executable, "-m", "modal", "run", str(ROOT / "biomodals" / script), *args]
    subprocess.run(cmd, check=True, env=env, cwd=ROOT)


def cif_to_pdb(cif, pdb):
    """Convertit un CIF en PDB et renvoie {chaîne: séquence}."""
    cols, lines, seqs = [], [], {}
    for line in cif.read_text(encoding="utf-8").splitlines():
        if line.startswith("_atom_site."):
            cols.append(line.split(".")[1].strip())
        elif cols and line.startswith(("ATOM", "HETATM")):
            r = dict(zip(cols, shlex.split(line, posix=False)))
            atom = r["label_atom_id"].strip('"')
            chain, num = r["label_asym_id"], int(r["label_seq_id"])
            seqs.setdefault(chain, {})[num] = AA3.get(r["label_comp_id"], "X")
            lines.append(
                "ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s"
                % (len(lines) + 1, atom if len(atom) == 4 else " " + atom, r["label_comp_id"],
                   chain, num, float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]),
                   r["type_symbol"])
            )
    pdb.write_text("\n".join(lines) + "\nEND\n")
    return {c: "".join(s[i] for i in sorted(s)) for c, s in seqs.items()}


def npz_scalar(npz, key):
    """Lit un float32 dans un .npz sans numpy."""
    raw = zipfile.ZipFile(npz).read(key + ".npy")
    start = 10 + int.from_bytes(raw[8:10], "little")
    assert ast.literal_eval(raw[10:start].decode())["descr"] == "<f4"
    return struct.unpack("<f", raw[start : start + 4])[0]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--target-seq", required=True)
    p.add_argument("--name", required=True)
    p.add_argument("--length", default="40", help="longueur du binder, ex. 60 ou 60..80")
    p.add_argument("--num-designs", type=int, default=2)
    p.add_argument("--num-seqs", type=int, default=4)
    a = p.parse_args()

    out = ROOT / "out" / "pipeline" / a.name
    if out.exists():
        sys.exit(f"{out} existe déjà : choisir un autre --name")
    out.mkdir(parents=True)

    # 1. BoltzGen
    yaml = out / "design.yaml"
    yaml.write_text(
        "entities:\n"
        f"  - protein:\n      id: B\n      sequence: {a.length}\n"
        f"  - protein:\n      id: A\n      sequence: {a.target_seq}\n"
    )
    modal_run("modal_boltzgen.py", "--input-yaml", str(yaml), "--protocol", "protein-anything",
              "--num-designs", str(a.num_designs), "--out-dir", str(out), "--run-name", "1_boltzgen")
    ranked = [f for f in (out / "1_boltzgen" / "final_ranked_designs").glob("final_*_designs/rank*.cif")]
    if not ranked:
        sys.exit("BoltzGen n'a rendu aucun design classé")
    best = min(ranked, key=lambda f: int(re.match(r"rank0*(\d+)", f.name).group(1)))

    # 2. SolubleMPNN : la chaîne du binder est identifiée par élimination de la cible
    pdb = out / "complex.pdb"
    chains = cif_to_pdb(best, pdb)
    targets = [c for c, s in chains.items() if s == a.target_seq]
    if len(chains) != 2 or len(targets) != 1:
        sys.exit(f"Impossible d'identifier la cible parmi les chaînes : {chains}")
    binder = next(c for c in chains if c != targets[0])
    print(f"Design {best.name} : binder = chaîne {binder}, cible = chaîne {targets[0]}")
    modal_run("modal_ligandmpnn.py", "--input-pdb", str(pdb), "--out-dir", str(out), "--run-name", "2_mpnn",
              "--params-str", f"--seed 1 --model_type soluble_mpnn --checkpoint_soluble_mpnn {SOLUBLE} "
                              f"--chains_to_design {binder} --number_of_batches {a.num_seqs}")
    fasta = next((out / "2_mpnn" / "seqs").glob("*.fa")).read_text().split(">")[1:]
    designs = []
    for entry in fasta:
        header, seq = entry.strip().split("\n", 1)
        conf = re.search(r"overall_confidence=([\d.]+)", header)
        if conf:  # la première entrée (séquence d'origine) n'a pas de score
            designs.append((float(conf.group(1)), seq.strip().split(":")[sorted(chains).index(binder)]))
    conf, seq = max(designs)
    print(f"Séquence retenue (confiance MPNN {conf:.3f}) : {seq}")

    # 3. Chai
    faa = out / "verif.fasta"
    faa.write_text(f">protein|name=binder\n{seq}\n>protein|name=target\n{a.target_seq}\n")
    modal_run("modal_chai1.py", "--input-faa", str(faa), "--out-dir", str(out), "--run-name", "3_chai")
    scores = [(npz_scalar(f, "aggregate_score"), f) for f in (out / "3_chai").glob("scores*.npz")]
    _, top = max(scores)
    print(f"\nBinder : {seq}")
    print(f"Chai   : ipTM {npz_scalar(top, 'iptm'):.3f}  pTM {npz_scalar(top, 'ptm'):.3f}  ({top.name})")
    print(f"Résultats : {out}")


if __name__ == "__main__":
    main()
