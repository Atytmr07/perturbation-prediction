"""Perturbation baselines in the MIDAS latent space for ONE strict LODO fold.

Requires a MuData built with --test-donor D (only D's Day0 cells were used to
train MIDAS) and its *_heldout.h5mu (D's Day2/11/28 cells, never seen).

Predictions of D's day-t profile per cell type, for RNA, ADT and ATAC:
    NoChange          real D Day0 pseudobulk
    PerturbationMean  real D Day0 + mean (day t - Day0) of the training donors
    LatentShift       D's Day0 CITE cells: c + mean c-shift (day t - Day0) of the
                      training donors in the same cell type, decoded by MIDAS
                      (u fixed to the CITE mean). Delta = decoded(shifted) -
                      decoded(unshifted), so decoder bias cancels.

Metrics on the delta (day t - Day0) per day x cell type:
    pearson_delta, mse_top20 (20 features with the largest true |delta|).

Usage:
    .venv-midas/Scripts/python scripts/midas/latent_baselines.py \
        --mudata data/midas/lodo_donorA.h5mu --run results/midas/lodo_donorA
"""
import argparse
import json
from pathlib import Path

import mudata as mu
import numpy as np
import pandas as pd
import torch
from scmidas.model import MIDAS

DAYS = ["Day2", "Day11", "Day28"]


def dense(x):
    return np.asarray(x.todense() if hasattr(x, "todense") else x, dtype=np.float32)


def norm(mod, x):
    """Comparable per-cell scale: RNA/ADT log1p CP10k, ATAC as given (0/1 or prob)."""
    if mod == "atac":
        return x
    s = x.sum(1, keepdims=True)
    s[s == 0] = 1
    return np.log1p(x / s * 1e4)


def pb(x, obs, keys=("day", "celltype"), min_cells=10):
    out = {}
    for k, rows in obs.reset_index(drop=True).groupby(list(keys), observed=True).indices.items():
        if len(rows) >= min_cells:
            out[k] = x[rows].mean(0)
    return out


def metrics(pred_d, true_d):
    a, b = pred_d - pred_d.mean(), true_d - true_d.mean()
    den = np.sqrt((a * a).sum() * (b * b).sum())
    top = np.argsort(-np.abs(true_d))[:20]
    return {"pearson_delta": float((a * b).sum() / den) if den > 0 else np.nan,
            "mse_top20": float(((pred_d[top] - true_d[top]) ** 2).mean())}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mudata", required=True)
    p.add_argument("--run", required=True)
    args = p.parse_args()
    run = Path(args.run)
    mdata = mu.read_h5mu(args.mudata)
    held = mu.read_h5mu(str(Path(args.mudata).with_name(Path(args.mudata).stem + "_heldout.h5mu")))
    D = mdata.uns["test_donor"]
    assert D, "needs a strict LODO MuData"

    atac_dims = [int(x) for x in mdata.uns["atac_dims"]]
    MIDAS.setup_mudata(mdata, batch_key="batch", dims_x={"atac": atac_dims})
    model = MIDAS.load(str(run / "model"), mdata, batch_size=256)
    model.net.eval()
    lat = pd.read_pickle(run / "latent.pkl")
    if "assay" not in lat.columns:
        lat["assay"] = lat["batch"].astype(str).str.split("_").str[0]
    cc = [c for c in lat.columns if c.startswith("c_")]
    uc = [c for c in lat.columns if c.startswith("u_")]
    dim_c = len(cc)

    # real data, normalised, per modality: training donors + D Day0 (mdata), D post (held)
    real = {}
    for m in ["rna", "adt", "atac"]:
        a = mdata[m]
        x = dense(a.X)
        if m == "atac":
            x = (x > 0).astype(np.float32)
        h = held[m]
        xh = dense(h.X)
        if m == "atac":
            xh = (xh > 0).astype(np.float32)
        real[m] = (np.vstack([norm(m, x), norm(m, xh)]),
                   pd.concat([a.obs[["donor", "day", "celltype"]], h.obs[["donor", "day", "celltype"]]]))

    # latent shift on D's Day0 CITE cells
    cite = lat[lat["assay"] == "CITE"]
    train = cite[cite["donor"] != D]
    d0 = cite[(cite["donor"] == D) & (cite["day"] == "Day0")]
    u_mean = torch.tensor(cite[uc].values.mean(0), dtype=torch.float32)

    def decode(c):
        z = torch.cat([torch.tensor(c, dtype=torch.float32), u_mean.expand(len(c), -1)], 1)
        with torch.no_grad():
            out = model.net.gen_real_data(model.net.decoder(z), sampling=False)
        return {m: v.numpy() for m, v in out.items()}

    base = decode(d0[cc].values)
    rows = []
    for day in DAYS:
        for ct in d0["celltype"].unique():
            cells = d0[d0["celltype"] == ct]
            if len(cells) < 10:
                continue
            shifts = []
            for donor, g in train[train["celltype"] == ct].groupby("donor"):
                a0, at = g[g["day"] == "Day0"], g[g["day"] == day]
                if len(a0) >= 5 and len(at) >= 5:
                    shifts.append(at[cc].values.mean(0) - a0[cc].values.mean(0))
            if not shifts:
                continue
            shifted = decode(cells[cc].values + np.mean(shifts, 0))
            unshifted = {m: v[(d0["celltype"] == ct).values] for m, v in base.items()}
            for m in ["rna", "adt", "atac"]:
                x, obs = real[m]
                o = obs.reset_index(drop=True)
                def grp(donor, dday):
                    r = o.index[(o["donor"] == donor) & (o["day"] == dday) & (o["celltype"] == ct)]
                    return x[r].mean(0) if len(r) >= 10 else None
                t0, tt = grp(D, "Day0"), grp(D, day)
                if t0 is None or tt is None:
                    continue
                true_d = tt - t0
                others = []
                for donor in o["donor"].unique():
                    if donor == D:
                        continue
                    g0, gt = grp(donor, "Day0"), grp(donor, day)
                    if g0 is not None and gt is not None:
                        others.append(gt - g0)
                preds = {"NoChange": np.zeros_like(true_d)}
                if others:
                    preds["PerturbationMean"] = np.mean(others, 0)
                lat_d = norm(m, shifted[m]).mean(0) - norm(m, unshifted[m]).mean(0)
                preds["LatentShift"] = lat_d
                for name, pd_ in preds.items():
                    r = {"donor": D, "day": day, "celltype": ct, "modality": m, "model": name}
                    r.update(metrics(pd_, true_d) if name != "NoChange" else
                             {"pearson_delta": np.nan, "mse_top20": float((true_d[np.argsort(-np.abs(true_d))[:20]] ** 2).mean())})
                    rows.append(r)
    res = pd.DataFrame(rows)
    res.to_csv(run / "latent_baselines.csv", index=False)
    summ = res.groupby(["modality", "model"])[["pearson_delta", "mse_top20"]].mean().round(4)
    print(summ)
    (run / "latent_baselines_summary.json").write_text(summ.reset_index().to_json(orient="records", indent=2))


if __name__ == "__main__":
    main()
