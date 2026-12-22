"""Cheap test of the 'unmeasured modality' task on COVID CITE-seq (RNA + ADT, same cells).

ADT is hidden for whole donor x day groups (post-vaccination days of --hidden-donors).
Those cells go to an RNA-only MIDAS batch. To avoid confounding batch with the
hidden groups, a random fraction of the other cells (all days) also goes to the
RNA-only batch with ADT dropped.

Question: does MIDAS rna_to_adt translation recover the vaccination change (delta,
day t - Day0 within donor x cell type) of the hidden ADT? Compared with:
    NoChange      delta = 0
    OtherMean     mean ADT delta of the non-hidden groups (same day, cell type)
    Ridge         ridge from RNA delta (PCA) to ADT delta, fit on non-hidden groups
    MIDAS         translated ADT of hidden cells minus measured Day0 ADT of the same donor
    MIDAS_tt      translated minus translated (Day0 cells of the same donor also translated)

Usage:
    .venv-midas/Scripts/python scripts/midas/hidden_adt_test.py --out results/midas/hidden_adt
"""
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
from scipy import stats
from scmidas.config import load_config
from scmidas.model import MIDAS
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge

sys.path.insert(0, str(Path(__file__).parent))
from prepare_mudata import CITE_ADT, CITE_RNA, load_rows, select_hvgs, subsample  # noqa: E402

ad.settings.allow_write_nullable_strings = True
DAYS = ["Day2", "Day11", "Day28"]


def lognorm(x):
    s = x.sum(1, keepdims=True)
    s[s == 0] = 1
    return np.log1p(x / s * 1e4)


def dense(x):
    return np.asarray(x.todense() if hasattr(x, "todense") else x, dtype=np.float32)


def pb(x, obs, min_cells=10):
    out = {}
    for k, rows in obs.reset_index(drop=True).groupby(["donor", "day", "celltype"], observed=True).indices.items():
        if len(rows) >= min_cells:
            out[k] = x[rows].mean(0)
    return out


def metr(p, t):
    a, b = p - p.mean(), t - t.mean()
    den = np.sqrt((a * a).sum() * (b * b).sum())
    top = np.argsort(-np.abs(t))[:20]
    return {"pearson_delta": float((a * b).sum() / den) if den > 0 else np.nan,
            "mse_top20": float(((p[top] - t[top]) ** 2).mean())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells-per-group", type=int, default=300)
    ap.add_argument("--hidden-donors", default="donorA,donorB")
    ap.add_argument("--rna-only-frac", type=float, default=0.3)
    ap.add_argument("--epochs", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threads", type=int, default=12)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    torch.set_num_threads(args.threads)
    L.seed_everything(args.seed, verbose=False)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    hidden_donors = args.hidden_donors.split(",")

    cobs = ad.read_h5ad(CITE_RNA, backed="r").obs.copy()
    rows = subsample(cobs, args.cells_per_group, args.seed)
    rna = load_rows(CITE_RNA, rows)
    adt = load_rows(CITE_ADT, rows)
    obs = pd.DataFrame({"donor": rna.obs["donor"].astype(str).values,
                        "day": rna.obs["timepoint"].astype(str).values,
                        "celltype": rna.obs["celltypel1"].astype(str).values})
    print("donors", sorted(obs["donor"].unique()), "cells", len(obs))
    hidden = (obs["donor"].isin(hidden_donors) & (obs["day"] != "Day0")).values
    rng = np.random.default_rng(args.seed)
    extra = (~hidden) & (rng.random(len(obs)) < args.rna_only_frac)
    rna_only = hidden | extra
    obs["batch"] = np.where(rna_only, "RNAonly", "Full")
    obs["hidden"] = hidden

    hvgs = select_hvgs(rna, ~hidden, 4000)  # HVGs from non-hidden cells
    rna = rna[:, hvgs].copy()
    adt_feats = [f for f in adt.var_names if not ("igg" in f.lower() or "isotype" in f.lower())]
    adt = adt[:, adt_feats].copy()
    ids = [f"c{i}" for i in range(len(obs))]
    obs.index = ids
    rna.obs_names = ids
    adt.obs_names = ids
    rna.obs = obs.copy()
    adt_true = dense(adt.X)                     # kept for evaluation only
    adt_tr = adt[~rna_only].copy()
    adt_tr.obs = obs[~rna_only].copy()

    mdata = mu.MuData({"rna": rna, "adt": adt_tr})
    MIDAS.setup_mudata(mdata, batch_key="batch")
    cfg = dict(load_config())
    cfg.update(num_workers=0, persistent_workers=False, pin_memory=False)
    model = MIDAS(mdata, configs=cfg, batch_size=256, save_model_path=str(out / "ckpt"), n_save=10**9)
    t0 = time.time()
    model.train(max_epochs=args.epochs, accelerator="cpu", devices=1,
                enable_checkpointing=False, logger=False, enable_progress_bar=False)
    print(f"trained in {(time.time() - t0) / 60:.1f} min")
    pred = model.predict(joint_latent=True, translate=True, verbose=False)
    bid = list(model.batch_names).index("RNAonly")
    first = model.combs[bid][0]
    o1 = mdata[first].obs
    ro_ids = o1.index[o1["batch"].astype(str) == "RNAonly"].tolist()
    trans = pred["RNAonly"]["x_trans"]["rna_to_adt"]
    pos = pd.Series(np.arange(len(obs)), index=obs.index)
    adt_pred = np.full_like(adt_true, np.nan)
    adt_pred[pos[ro_ids].values] = trans

    # pseudobulks
    o = obs.reset_index(drop=True)
    t_adt = pb(lognorm(adt_true), o)
    t_rna = pb(lognorm(dense(rna.X)), o)
    ro = rna_only
    p_adt = pb(lognorm(adt_pred[ro]), o[ro])

    def deltas(table):
        d = {}
        for (don, day, ct), v in table.items():
            if day != "Day0" and (don, "Day0", ct) in table:
                d[(don, day, ct)] = v - table[(don, "Day0", ct)]
        return d

    d_adt, d_rna = deltas(t_adt), deltas(t_rna)
    test = [k for k in d_adt if k[0] in hidden_donors and k in d_rna]
    train = [k for k in d_adt if k[0] not in hidden_donors and k in d_rna]
    pca = PCA(n_components=min(20, len(train) - 1)).fit(np.array([d_rna[k] for k in train]))
    ridge = Ridge(alpha=1.0).fit(pca.transform(np.array([d_rna[k] for k in train])),
                                 np.array([d_adt[k] for k in train]))
    res = []
    for k in test:
        don, day, ct = k
        truth = d_adt[k]
        preds = {"NoChange": np.zeros_like(truth)}
        oth = [d_adt[j] for j in train if j[1] == day and j[2] == ct]
        if oth:
            preds["OtherMean"] = np.mean(oth, 0)
        preds["Ridge"] = ridge.predict(pca.transform(d_rna[k][None]))[0]
        if k in p_adt:
            preds["MIDAS"] = p_adt[k] - t_adt[(don, "Day0", ct)]
            if (don, "Day0", ct) in p_adt:
                preds["MIDAS_tt"] = p_adt[k] - p_adt[(don, "Day0", ct)]
        for name, pv in preds.items():
            r = {"donor": don, "day": day, "celltype": ct, "model": name}
            r.update(metr(pv, truth))
            res.append(r)
    res = pd.DataFrame(res)
    res.to_csv(out / "hidden_adt.csv", index=False)

    # Score every model on the same groups. OtherMean needs a matching day x cell
    # type in training and MIDAS needs the group to survive translation, so the
    # models do not all cover the same groups; averaging each over whatever it
    # has makes the comparison unequal and flattered train-time hiding.
    key = ["donor", "day", "celltype"]
    models = sorted(res["model"].unique())
    cover = res.groupby(key)["model"].nunique()
    common = cover[cover == len(models)].index
    res_c = res.set_index(key).loc[common].reset_index()
    summ = res_c.groupby("model")[["pearson_delta", "mse_top20"]].mean().round(4)
    print(f"{len(common)} of {len(test)} test groups covered by all {len(models)} models")
    print(summ)

    # Paired over groups, because a mean difference can come from a few groups.
    paired = {}
    base = res_c[res_c.model == "NoChange"].set_index(key)["mse_top20"]
    for m in models:
        if m == "NoChange":
            continue
        v = res_c[res_c.model == m].set_index(key)["mse_top20"].reindex(base.index)
        diff = v - base
        paired[m] = {
            "better_than_nochange": int((diff < 0).sum()), "n": int(diff.notna().sum()),
            "median_diff": round(float(diff.median()), 4),
            "wilcoxon_p": round(float(stats.wilcoxon(v, base).pvalue), 4)}
    print(pd.DataFrame(paired).T)

    (out / "summary.json").write_text(json.dumps({
        "hidden_donors": hidden_donors, "n_test_groups": len(test), "n_train_groups": len(train),
        "n_scored_groups": len(common), "epochs": args.epochs,
        "summary": summ.to_dict(),
        "paired_vs_nochange_mse_top20": paired}, indent=2))


if __name__ == "__main__":
    main()
