"""Time MIDAS epochs on Frangieh before committing to the full Task 1 run.

Frangieh is CITE-seq: RNA and protein in the same cells, so there is no mosaic
integration to do. The Task 1 setup is the batch trick of the COVID prototype:
the knockouts whose protein is hidden go into an RNA-only batch, together with
controls and a slice of training knockouts whose protein is dropped too, so the
discriminator cannot equate "RNA-only batch" with "test perturbation".

This script only measures. It builds the MuData, trains for --epochs epochs and
reports seconds per epoch, so the cost of the real run can be estimated instead
of guessed.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import anndata as ad
import lightning as L
import mudata as mu
import numpy as np
import pandas as pd
import torch
from scmidas.config import load_config
from scmidas.model import MIDAS

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
ad.settings.allow_write_nullable_strings = True

RNA_H5AD = ROOT / "data" / "FrangiehIzar2021_RNA.h5ad"
PROT_H5AD = ROOT / "data" / "FrangiehIzar2021_protein.h5ad"


def subsample(obs: pd.DataFrame, n: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    keep = []
    for _, idx in obs.groupby(["perturbation", "condition"], observed=True).indices.items():
        keep.append(idx if len(idx) <= n else rng.choice(idx, n, replace=False))
    return np.sort(np.concatenate(keep))


def select_hvgs(X, mask, k: int) -> np.ndarray:
    import scipy.sparse as sp
    x = sp.csr_matrix(X[mask], dtype=np.float32)
    lib = np.asarray(x.sum(1)).ravel()
    lib[lib == 0] = 1
    x = sp.diags(1e4 / lib) @ x
    x.data = np.log1p(x.data)
    mean = np.asarray(x.mean(0)).ravel()
    var = np.asarray(x.multiply(x).mean(0)).ravel() - mean ** 2
    return np.sort(np.argsort(-var)[:k])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells-per-group", type=int, default=100)
    ap.add_argument("--n-hidden-knockouts", type=int, default=14)
    ap.add_argument("--rna-only-frac", type=float, default=0.3)
    ap.add_argument("--epochs", type=int, default=2)
    ap.add_argument("--n-hvg", type=int, default=4000)
    ap.add_argument("--batch-size", type=int, default=256)
    # scmidas draws at most n_max samples per sub-dataset per epoch (config default
    # 10000), so an "epoch" is not a pass over the data and its cost is flat in the
    # cell count until n_max is raised.
    ap.add_argument("--n-max", type=int, default=10000)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default=str(ROOT / "results" / "frangieh_midas_timing"))
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    L.seed_everything(args.seed, verbose=False)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    rna = ad.read_h5ad(RNA_H5AD)
    prot = ad.read_h5ad(PROT_H5AD)
    shared = rna.obs_names.intersection(prot.obs_names)
    rna, prot = rna[shared], prot[shared]
    o = rna.obs
    cond = o["perturbation_2"].astype(str).map(lambda s: "IFNg" if s.startswith("IFN") else s)
    base = pd.DataFrame({"perturbation": o["perturbation"].astype(str).to_numpy(),
                         "condition": cond.to_numpy()})
    rows = subsample(base[(o["nperts"] <= 1).to_numpy()].reset_index(drop=True),
                     args.cells_per_group, args.seed)
    rna, prot, obs = rna[rows].to_memory(), prot[rows].to_memory(), base.iloc[rows].reset_index(drop=True)
    print(f"loaded {len(obs)} cells in {time.time() - t0:.0f} s")

    rng = np.random.default_rng(args.seed)
    kos = np.array(sorted(set(obs["perturbation"]) - {"control"}))
    hidden_kos = set(rng.choice(kos, args.n_hidden_knockouts, replace=False))
    hidden = obs["perturbation"].isin(hidden_kos).to_numpy()
    extra = (~hidden) & (rng.random(len(obs)) < args.rna_only_frac)
    rna_only = hidden | extra
    obs["batch"] = np.where(rna_only, "RNAonly", "Full")

    hvgs = select_hvgs(rna.X, ~hidden, args.n_hvg)       # HVGs from non-hidden cells only
    rna = rna[:, hvgs].copy()
    prot = prot[:, [not ("IgG" in v) for v in prot.var_names]].copy()
    ids = [f"c{i}" for i in range(len(obs))]
    obs.index = ids
    rna.obs_names, prot.obs_names = ids, ids
    rna.obs = obs.copy()
    prot_tr = prot[~rna_only].copy()
    prot_tr.obs = obs[~rna_only].copy()

    mdata = mu.MuData({"rna": rna, "adt": prot_tr})
    MIDAS.setup_mudata(mdata, batch_key="batch")
    cfg = dict(load_config())
    cfg.update(num_workers=0, persistent_workers=False, pin_memory=False, n_max=args.n_max)
    model = MIDAS(mdata, configs=cfg, batch_size=args.batch_size,
                  save_model_path=str(out / "ckpt"), n_save=10 ** 9)
    n_par = sum(p.numel() for p in model.parameters()) if hasattr(model, "parameters") else None

    t1 = time.time()
    model.train(max_epochs=args.epochs, accelerator="cpu", devices=1,
                enable_checkpointing=False, logger=False, enable_progress_bar=False)
    per_epoch = (time.time() - t1) / args.epochs
    res = {"cells": int(len(obs)), "cells_per_group": args.cells_per_group,
           "rna_only_cells": int(rna_only.sum()), "hidden_knockouts": sorted(hidden_kos),
           "n_hvg": int(rna.shape[1]), "n_adt": int(prot.shape[1]),
           "batch_size": args.batch_size, "threads": args.threads, "n_max": args.n_max,
           "draws_per_epoch": int(min(len(obs), 2 * args.n_max)),
           "parameters": n_par, "epochs_timed": args.epochs,
           "seconds_per_epoch": round(per_epoch, 1),
           "hours_for_200_epochs": round(per_epoch * 200 / 3600, 2)}
    print(json.dumps(res, indent=2))
    (out / f"timing_{args.cells_per_group}_nmax{args.n_max}.json").write_text(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
