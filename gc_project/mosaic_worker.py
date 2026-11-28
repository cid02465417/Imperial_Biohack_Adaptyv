"""Mosaic (escalante-bio/mosaic) design loop for the Gc target; runs inside the uv environment of the Mosaic checkout.

Called by run_mosaic_modal.py with a JSON config. Per design: Boltz-2 hallucination of a binder against the 297 aa target
(residues 15..311, UniProt P08668), loss = Escalante weights + ProteinMPNN sequence recovery, simplex_APGM
(75 soft steps, then 50 sharpening steps, as in mosaic/examples/boltz_notebook.py), then a final Boltz-2 prediction of the complex.
Cysteine is NOT excluded here (filtered downstream); n_cys is reported.
"""
import json
import os
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

import mosaic.losses.structure_prediction as sp
from mosaic.common import TOKENS
from mosaic.losses.protein_mpnn import InverseFoldingSequenceRecovery
from mosaic.models.boltz2 import Boltz2
from mosaic.optimizers import simplex_APGM
from mosaic.proteinmpnn.mpnn import ProteinMPNN
from mosaic.structure_prediction import TargetChain

cfg = json.load(open(sys.argv[1]))
OUT = cfg["outdir"]
os.makedirs(OUT, exist_ok=True)
target, L, epi = cfg["target"], cfg["binder_length"], cfg["epitope_idx"]
for idx, letter in zip(epi, cfg["expected_letters"]):
    assert target[idx] == letter, f"hotspot index {idx}: target has {target[idx]}, expected {letter}"
print("devices:", jax.devices(), flush=True)
print("hotspot indices (0-based on the 297 aa target):", epi, "letters:", "".join(target[i] for i in epi), flush=True)

t0 = time.time()
model = Boltz2()
mpnn = ProteinMPNN.from_pretrained()
print(f"models loaded in {time.time() - t0:.0f}s", flush=True)
W = cfg["weights"]


def build(seed):
    features = model.binder_features(binder_length=L, chains=[TargetChain(sequence=target, use_msa=False)], key=jax.random.key(seed))
    loss = model.build_loss(
        loss=W["BinderTargetContact"] * sp.BinderTargetContact(epitope_idx=epi)
        + W["WithinBinderContact"] * sp.WithinBinderContact()
        + W["WithinBinderPAE"] * sp.WithinBinderPAE()
        + W["PLDDTLoss"] * sp.PLDDTLoss()
        + W["TargetBinderPAE"] * sp.TargetBinderPAE()
        + W["BinderTargetPAE"] * sp.BinderTargetPAE()
        + W["IPTMLoss"] * sp.IPTMLoss()
        + W["pTMEnergy"] * sp.pTMEnergy()
        + W["SequenceRecovery"] * InverseFoldingSequenceRecovery(mpnn, temp=jnp.array(0.01)),
        features=features,
    )
    return features, loss


def contacts(st, epi_idx, cut=4.5):
    """hotspots touched by the binder (first chain) in the predicted complex; target residue i = i-th residue of the 2nd chain."""
    ch = list(st[0])
    binder = np.array([a.pos.tolist() for r in ch[0] for a in r if a.element.name != "H"])
    touched, n_contact = [], 0
    for i, r in enumerate(ch[1]):
        xyz = np.array([a.pos.tolist() for a in r if a.element.name != "H"])
        hit = np.linalg.norm(xyz[:, None] - binder[None], axis=2).min() < cut
        n_contact += int(hit)
        if hit and i in epi_idx:
            touched.append(i)
    return touched, n_contact


results = open(os.path.join(OUT, "results.jsonl"), "a")
for k in range(cfg["n_designs"]):
    seed = cfg["seed"] * 1000 + k
    t1 = time.time()
    features, loss = build(seed)
    x0 = jax.nn.softmax(0.5 * jax.random.gumbel(jax.random.key(seed), shape=(L, 20)))
    _, pssm = simplex_APGM(loss_function=loss, n_steps=cfg["n_steps"], x=x0, stepsize=0.1, momentum=0.9)
    sharp, _ = simplex_APGM(loss_function=loss, n_steps=cfg["n_sharpen"], x=pssm, stepsize=0.5, scale=1.5, momentum=0.0)
    t_opt = time.time() - t1
    seq = "".join(TOKENS[i] for i in np.asarray(sharp).argmax(-1))
    pred = model.predict(PSSM=sharp, features=features, key=jax.random.key(seed + 7))
    pae = np.asarray(pred.pae)
    pae_min = float(min(pae[:L, L:].min(), pae[L:, :L].min()))
    touched, n_contact = contacts(pred.st, set(epi))
    name = f"{cfg['name']}_d{k}"
    open(os.path.join(OUT, name + ".pdb"), "w").write(pred.st.make_pdb_string())
    row = {"name": name, "epitope": cfg["epitope"], "seed": seed, "length": L, "sequence": seq, "n_cys": seq.count("C"),
           "i_pTM": float(pred.iptm), "pae_min": round(pae_min, 2), "binder_plddt": round(float(np.asarray(pred.plddt)[:L].mean()), 3),
           "hotspots_touched": f"{len(touched)}/{len(epi)}", "n_target_contact_res": n_contact,
           "seconds_opt": round(t_opt, 1), "seconds_total": round(time.time() - t1, 1)}
    print(json.dumps(row), flush=True)
    results.write(json.dumps(row) + "\n")
    results.flush()
print(f"DONE in {time.time() - t0:.0f}s", flush=True)
