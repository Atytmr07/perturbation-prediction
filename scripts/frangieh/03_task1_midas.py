"""MIDAS on the Frangieh Task 1 gate: one fold of hidden knockouts per run.

Frangieh is CITE-seq, so RNA and protein are measured in the same cells and there
is no mosaic integration to do. Task 1 is created by hiding: the knockouts of one
fold lose their protein in every condition, and those cells go to an RNA-only
MIDAS batch. Controls and a slice of the training knockouts go to that batch too,
with their protein dropped, so the discriminator cannot equate "RNA-only batch"
with "held-out knockout" and erase the perturbation signal as a technical effect.

The fold map comes from 01_task1_gate.py --fold-file, so MIDAS and the linear
references are held out on exactly the same knockouts. Three folds cover every
knockout once; they are folds, not seeds, so these runs carry no seed variance.

GATE ENTRY, fixed before the run:
    The gate is MSE-based, and a translated absolute profile carries MIDAS's own
    offset, which MSE punishes independently of the response. So the entry is
    MIDAS_tt -- translated group minus translated control, both from the RNA-only
    batch, which cancels that offset the way the measured delta cancels the
    control. The test is MIDAS_tt against Ridge, paired over knockouts, on these
    folds. MIDAS (translated minus the measured control) is reported beside it
    because the COVID prototype entered that way, and its MSE there was twice
    NoChange's.

Scoring is in the gate's space, not a new one: the truth is half B of the group's
own cells, the stratum labels come from 01_task1_gate.strata, and the translated
protein goes through the same per-cell CLR before the group mean and the delta.
x_trans comes back as exp() of the decoder's log1p-space output, i.e. count + 1
(scmidas inverts log1p with exp, not expm1), so counts are recovered by
subtracting one before CLR; --no-minus-one keeps the raw value for comparison.

Usage:
    .venv-midas/Scripts/python scripts/frangieh/03_task1_midas.py --fold 0 \
        --cells-per-group 300 --epochs 200 --n-max 50000
    .venv-midas/Scripts/python scripts/frangieh/03_task1_midas.py --fold 0 --smoke
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import anndata as ad
import lightning as L
import mudata as mu
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from scmidas.config import load_config
from scmidas.model import MIDAS

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
ad.settings.allow_write_nullable_strings = True

from pertbench.data import KEYS, pseudobulk_sparse        # noqa: E402
from pertbench.datasets import FILES, _read               # noqa: E402

_spec = importlib.util.spec_from_file_location("gate", Path(__file__).with_name("01_task1_gate.py"))
gate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gate)                             # ADT_GENE, strata, deltas, CACHE, MIN_CELLS

OUT = ROOT / "results" / "frangieh_task1_midas"


def clr(X) -> np.ndarray:
    """Per-cell CLR, the same transform the gate applies to the measured protein."""
    Xd = np.log1p(np.asarray(X.todense() if sp.issparse(X) else X, dtype=np.float32))
    return Xd - Xd.mean(axis=1, keepdims=True)


def subsample(obs: pd.DataFrame, n: int, n_control: int, seed: int) -> np.ndarray:
    """Cap cells per (knockout, condition). Controls get their own, much larger cap:
    every delta in a condition is anchored on the control mean, so starving it would
    add noise to every group at once."""
    rng = np.random.default_rng(seed)
    keep = []
    for (pert, _), idx in obs.groupby(KEYS[:2], observed=True).indices.items():
        cap = n_control if pert == "control" else n
        keep.append(idx if len(idx) <= cap else rng.choice(idx, cap, replace=False))
    return np.sort(np.concatenate(keep))


def select_hvgs(X, mask, k: int, force: np.ndarray | None = None) -> np.ndarray:
    """HVGs from the non-hidden cells only: the held-out groups never touch preprocessing.

    `force` keeps genes that variance would drop. The knockout targets go in: a target
    whose own transcript is missing from the input leaves the model unable to see the
    knockdown at all, and the own-protein stratum is exactly where that transcript is
    the signal. The list comes from the perturbation labels, not from held-out data,
    so forcing it in is not leakage -- it is what pertbench's frangieh2021 loader does.
    """
    x = sp.csr_matrix(X[mask], dtype=np.float32)
    lib = np.asarray(x.sum(1)).ravel()
    lib[lib == 0] = 1
    x = sp.diags(1e4 / lib) @ x
    x.data = np.log1p(x.data)
    mean = np.asarray(x.mean(0)).ravel()
    var = np.asarray(x.multiply(x).mean(0)).ravel() - mean ** 2
    keep = set(np.argsort(-var)[:k].tolist())
    if force is not None:
        keep |= set(np.asarray(force).tolist())
    return np.sort(np.fromiter(keep, int, len(keep)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fold", type=int, required=True)
    ap.add_argument("--fold-file", default=str(ROOT / "results" / "frangieh_task1_gate_midas3fold"
                                               / "fold_map.json"))
    ap.add_argument("--cells-per-group", type=int, default=300)
    ap.add_argument("--control-cells", type=int, default=20000)
    ap.add_argument("--rna-only-frac", type=float, default=0.3)
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--n-hvg", type=int, default=4000)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--n-max", type=int, default=50000)
    ap.add_argument("--n-save", type=int, default=25, help="checkpoint every n epochs; a crash "
                                                          "five hours in should not cost the run")
    ap.add_argument("--threads", type=int, default=14)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-minus-one", action="store_true",
                    help="treat x_trans as counts instead of count + 1")
    ap.add_argument("--check-input", action="store_true",
                    help="also return MIDAS's own copy of the input and assert the row order of "
                         "x_trans; on by default in --smoke, off in a long run to save memory")
    ap.add_argument("--smoke", action="store_true", help="tiny end-to-end run, no gate value")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.smoke:
        args.epochs, args.cells_per_group, args.control_cells = 2, 60, 600
        args.n_hvg, args.n_max = 500, 2000
        args.check_input = True
    out = Path(args.out) if args.out else OUT / (f"smoke_fold{args.fold}" if args.smoke
                                                 else f"fold{args.fold}")
    out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(args.threads)
    L.seed_everything(args.seed, verbose=False)

    fold_of = {k: int(v) for k, v in json.loads(Path(args.fold_file).read_text())["fold_of"].items()}
    hidden_kos = {k for k, f in fold_of.items() if f == args.fold and k != "control"}
    if not hidden_kos:
        raise SystemExit(f"fold {args.fold} holds out no knockout")

    t0 = time.time()
    rna, prot = (_read(f) for f in FILES["frangieh2021"])
    shared = rna.obs_names.intersection(prot.obs_names)
    rna, prot = rna[shared], prot[shared]
    o = rna.obs
    cond = o["perturbation_2"].astype(str).map(lambda s: "IFNg" if s.startswith("IFN") else s)
    base = pd.DataFrame({"perturbation": o["perturbation"].astype(str).to_numpy(),
                         "cell_type": cond.to_numpy(), "donor": "patient"})
    single = (o["nperts"] <= 1).to_numpy()
    rows_single = np.flatnonzero(single)
    pick = subsample(base.iloc[rows_single].reset_index(drop=True), args.cells_per_group,
                     args.control_cells, args.seed)
    rows = rows_single[pick]
    rna, prot = rna[rows].to_memory(), prot[rows].to_memory()
    obs = base.iloc[rows].reset_index(drop=True)
    prot = prot[:, [not ("IgG" in v) for v in prot.var_names]].copy()
    for name, X in (("rna", rna.X), ("protein", prot.X)):
        d = X.data if sp.issparse(X) else X
        if not np.all(d == np.round(d)):
            raise SystemExit(f"{name} matrix is not integer counts; MIDAS expects counts")
    print(f"loaded {len(obs)} cells in {time.time() - t0:.0f} s; "
          f"{(obs.perturbation == 'control').sum()} controls; hiding {len(hidden_kos)} knockouts")

    rng = np.random.default_rng(args.seed)
    hidden = obs["perturbation"].isin(hidden_kos).to_numpy()
    extra = (~hidden) & (rng.random(len(obs)) < args.rna_only_frac)
    rna_only = hidden | extra
    obs["batch"] = np.where(rna_only, "RNAonly", "Full")

    gene_at = {g: i for i, g in enumerate(map(str, rna.var_names))}
    targets = np.array(sorted({gene_at[k] for k in set(obs["perturbation"]) if k in gene_at}))
    hvgs = select_hvgs(rna.X, ~hidden, args.n_hvg, force=targets)
    print(f"{len(hvgs)} RNA features = {args.n_hvg} HVGs + {len(hvgs) - args.n_hvg} forced "
          f"knockout targets ({len(targets)} targets found among the genes)")
    rna = rna[:, hvgs].copy()
    prot_true_clr = clr(prot.X)                      # evaluation only, never seen by the model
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
                  save_model_path=str(out / "ckpt"), n_save=args.n_save)
    t1 = time.time()
    model.train(max_epochs=args.epochs, accelerator="cpu", devices=1,
                enable_checkpointing=False, logger=False, enable_progress_bar=False)
    train_min = (time.time() - t1) / 60
    print(f"trained {args.epochs} epochs in {train_min:.1f} min")
    model.save(str(out / "model"), overwrite=True)

    pred = model.predict(joint_latent=True, translate=True, input=args.check_input, verbose=False)
    bid = list(model.batch_names).index("RNAonly")
    first = model.combs[bid][0]
    o1 = mdata[first].obs
    ro_ids = o1.index[o1["batch"].astype(str) == "RNAonly"].tolist()
    trans = np.asarray(pred["RNAonly"]["x_trans"]["rna_to_adt"], dtype=np.float32)
    if len(ro_ids) != len(trans):
        raise SystemExit(f"{len(ro_ids)} RNA-only cells but {len(trans)} translated rows")
    pos = pd.Series(np.arange(len(obs)), index=obs.index)
    ro_pos = pos[ro_ids].to_numpy()

    counts = trans if args.no_minus_one else np.clip(trans - 1.0, 0, None)
    pred_clr = clr(counts)

    # Row-order check. Everything below depends on x_trans row i being cell ro_ids[i],
    # which nothing in the scmidas API guarantees. With --check-input MIDAS also returns
    # its own copy of the input, so the claim is testable exactly and without relying on
    # the model having learnt anything: the echoed RNA must equal this script's RNA, row
    # for row. A per-cell correlation cannot stand in for it -- an undertrained model
    # predicts nearly the same profile for every cell, and then a shuffle changes nothing.
    sel = ~hidden[ro_pos]
    align = {"n_cells": int(sel.sum())}
    if args.check_input:
        xin = np.asarray(pred["RNAonly"]["x"]["rna"], dtype=np.float32)
        mine = np.asarray(rna.X[ro_pos].todense() if sp.issparse(rna.X) else rna.X[ro_pos],
                          dtype=np.float32)
        if xin.shape != mine.shape:
            raise SystemExit(f"echoed input {xin.shape} does not match {mine.shape}")
        err = {"raw": float(np.abs(xin - mine).max()),
               "log1p": float(np.abs(xin - np.log1p(mine)).max())}
        shuffled = float(np.abs(xin - mine[rng.permutation(len(mine))]).max())
        align.update(input_max_abs_err=err, input_max_abs_err_shuffled=shuffled)
        if min(err.values()) > 1e-3:
            raise SystemExit(f"x_trans row order is not ro_ids: {err}")
        print(f"row order verified: max |echo - input| = {min(err.values()):.2e} "
              f"(shuffled {shuffled:.2e})")

    # Per-cell agreement with the withheld truth, on the training knockouts and controls
    # that were pushed into the RNA-only batch. Not an order check (see above): a report
    # on how much cell-level signal the translation carries at all.
    chk_rows = ro_pos[sel]
    def _cell_corr(a, b):
        a, b = a - a.mean(1, keepdims=True), b - b.mean(1, keepdims=True)
        den = np.sqrt((a * a).sum(1) * (b * b).sum(1))
        return float(np.nanmean(np.where(den > 0, (a * b).sum(1) / np.where(den > 0, den, 1), np.nan)))
    align["cell_corr"] = _cell_corr(pred_clr[sel], prot_true_clr[chk_rows])
    align["cell_sd_of_prediction"] = float(np.mean(pred_clr[sel].std(0)))
    align["cell_sd_of_truth"] = float(np.mean(prot_true_clr[chk_rows].std(0)))
    print("alignment", json.dumps(align))

    # Pseudobulk in the gate's space: group = perturbation x condition, mean CLR.
    o_tr, Mt = pseudobulk_sparse(pred_clr, obs.iloc[ro_pos].reset_index(drop=True), gate.MIN_CELLS)
    np.savez_compressed(out / "translated_pseudobulk.npz",
                        obs=o_tr.to_records(index=False), clr=Mt,
                        prots=np.array(list(map(str, prot.var_names))),
                        hidden=np.array(sorted(hidden_kos)))
    (out / "run.json").write_text(json.dumps(
        {"fold": args.fold, "hidden_knockouts": sorted(hidden_kos), "cells": int(len(obs)),
         "controls": int((obs.perturbation == "control").sum()),
         "rna_only_cells": int(rna_only.sum()), "n_hvg": int(rna.shape[1]),
         "n_adt": int(prot.shape[1]), "epochs": args.epochs, "n_max": args.n_max,
         "batch_size": args.batch_size, "seed": args.seed, "smoke": args.smoke,
         "minus_one": not args.no_minus_one, "train_min": round(train_min, 1),
         "translated_groups": int(len(o_tr)), "alignment": align}, indent=2))
    print(f"wrote {out}/translated_pseudobulk.npz  groups={len(o_tr)}")


if __name__ == "__main__":
    main()
