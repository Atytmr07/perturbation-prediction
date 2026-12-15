"""Sanity checks for a trained MIDAS run (exploration mode, all donors).

1. What does the biological latent c encode? 5-fold logistic regression,
   balanced accuracy for assay, donor, day, cell type (chance shown).
2. Cross-assay alignment: for each ASAP cell, k nearest CITE cells in c.
   - cell type agreement (CITE label vs ASAP's own predicted.CITE_l1)
   - donor agreement (are the nearest CITE cells from the same donor?)
   - day agreement
3. RNA -> ATAC translation: pseudobulk (donor x day x cell type) of
   CITE rna_to_atac vs real ASAP accessibility. Raw Pearson and, more
   importantly, delta Pearson (day t - Day0 within donor x cell type).
   Baselines on the delta: PerturbationMean of the real ATAC (mean delta of
   the other donors).
4. RNA -> ADT translation vs measured CITE ADT of the same cells (pseudobulk).

Usage:
    .venv-midas/Scripts/python scripts/midas/evaluate_midas.py \
        --run results/midas/pilot_all --mudata data/midas/pilot_all.h5mu
"""
import argparse
import json
from pathlib import Path

import mudata as mu
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
from sklearn.neighbors import NearestNeighbors
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

KEYS = ["donor", "day", "celltype"]


def probe(X, y, seed=0):
    clf = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
    s = cross_val_score(clf, X, y, cv=5, scoring="balanced_accuracy")
    return float(s.mean()), 1.0 / len(np.unique(y))


def pseudobulk(mat, meta, min_cells=10):
    groups = meta.groupby(KEYS, observed=True).indices
    out, idx = [], []
    for k, rows in groups.items():
        if len(rows) >= min_cells:
            out.append(np.asarray(mat[rows].mean(axis=0)).ravel())
            idx.append(k)
    return pd.DataFrame(np.vstack(out), index=pd.MultiIndex.from_tuples(idx, names=KEYS))


def pearson(a, b):
    a = a - a.mean(); b = b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else np.nan


def delta_eval(pred_pb, true_pb, top=1000):
    """Delta = day t - Day0 within donor x cell type. Compare predicted vs true,
    plus PerturbationMean of the TRUE data (other donors' mean delta)."""
    res = []
    common = pred_pb.index.intersection(true_pb.index)
    pred_pb, true_pb = pred_pb.loc[common], true_pb.loc[common]
    for (donor, day, ct) in common:
        if day == "Day0" or (donor, "Day0", ct) not in common:
            continue
        td = true_pb.loc[(donor, day, ct)].values - true_pb.loc[(donor, "Day0", ct)].values
        pdl = pred_pb.loc[(donor, day, ct)].values - pred_pb.loc[(donor, "Day0", ct)].values
        others = [o for o in common.get_level_values(0).unique() if o != donor
                  and (o, day, ct) in common and (o, "Day0", ct) in common]
        if not others:
            continue
        pm = np.mean([true_pb.loc[(o, day, ct)].values - true_pb.loc[(o, "Day0", ct)].values
                      for o in others], axis=0)
        sel = np.argsort(-np.abs(td))[:top]
        res.append({"donor": donor, "day": day, "celltype": ct,
                    "pearson_delta_translated": pearson(pdl, td),
                    "pearson_delta_pertmean": pearson(pm, td),
                    "pearson_delta_translated_top": pearson(pdl[sel], td[sel]),
                    "pearson_delta_pertmean_top": pearson(pm[sel], td[sel])})
    return pd.DataFrame(res)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--run", required=True)
    p.add_argument("--mudata", required=True)
    p.add_argument("--k", type=int, default=15)
    args = p.parse_args()
    run = Path(args.run)
    report = {}

    lat = pd.read_pickle(run / "latent.pkl")
    if "assay" not in lat.columns:
        lat["assay"] = lat["batch"].astype(str).str.split("_").str[0]
    C = lat[[c for c in lat.columns if c.startswith("c_")]].values
    U = lat[[c for c in lat.columns if c.startswith("u_")]].values

    # 1. probes
    probes = {}
    for key in ["assay", "donor", "day", "celltype"]:
        acc, chance = probe(C, lat[key].astype(str).values)
        probes[f"c->{key}"] = {"balanced_acc": round(acc, 3), "chance": round(chance, 3)}
    for key in ["assay", "day"]:
        acc, chance = probe(U, lat[key].astype(str).values)
        probes[f"u->{key}"] = {"balanced_acc": round(acc, 3), "chance": round(chance, 3)}
    # day within each cell type, CITE only (is the vaccine effect visible in c?)
    day_ct = []
    for ct, sub in lat[lat["assay"] == "CITE"].groupby("celltype"):
        if len(sub) > 200 and sub["day"].nunique() == 4:
            acc, chance = probe(sub[[c for c in lat.columns if c.startswith("c_")]].values, sub["day"].values)
            day_ct.append({"celltype": ct, "n": len(sub), "balanced_acc": round(acc, 3), "chance": chance})
    report["probes"] = probes
    report["day_probe_by_celltype"] = day_ct

    # 2. alignment
    cite = lat[lat["assay"] == "CITE"]
    asap = lat[lat["assay"] == "ASAP"]
    cc = [c for c in lat.columns if c.startswith("c_")]
    nn = NearestNeighbors(n_neighbors=args.k).fit(cite[cc].values)
    _, ind = nn.kneighbors(asap[cc].values)
    align = {}
    for key in ["celltype", "donor", "day"]:
        lab = cite[key].astype(str).values[ind]
        maj = pd.DataFrame(lab).mode(axis=1)[0].values
        align[f"{key}_agreement"] = round(float((maj == asap[key].astype(str).values).mean()), 3)
        align[f"{key}_chance"] = round(float((asap[key].astype(str).value_counts(normalize=True) ** 2).sum()), 3)
    # mixing: fraction of ASAP cells among each ASAP cell's neighbours in the joint space
    nn2 = NearestNeighbors(n_neighbors=args.k).fit(lat[cc].values)
    _, ind2 = nn2.kneighbors(asap[cc].values)
    is_asap = (lat["assay"].values == "ASAP")
    align["asap_neighbour_fraction"] = round(float(is_asap[ind2].mean()), 3)
    align["asap_global_fraction"] = round(float(is_asap.mean()), 3)
    report["alignment"] = align

    # 3/4. translations
    mdata = mu.read_h5mu(args.mudata)
    idx = json.loads((run / "trans_index.json").read_text())
    trans = {}
    if "rna_to_atac" in idx:
        pred = np.load(run / "trans_rna_to_atac.npy")
        meta = lat.loc[idx["rna_to_atac"], KEYS]
        pred_pb = pseudobulk(pred, meta.reset_index(drop=True))
        atac = mdata["atac"]
        X = atac.X
        X = (X > 0).astype(np.float32)
        true_pb = pseudobulk(X, atac.obs[KEYS].reset_index(drop=True))
        common = pred_pb.index.intersection(true_pb.index)
        raw = [pearson(pred_pb.loc[i].values, true_pb.loc[i].values) for i in common]
        d = delta_eval(pred_pb, true_pb)
        trans["rna_to_atac"] = {
            "n_groups": len(common),
            "pearson_raw_mean": round(float(np.nanmean(raw)), 3),
            "pearson_delta_translated_mean": round(float(d["pearson_delta_translated"].mean()), 3),
            "pearson_delta_pertmean_mean": round(float(d["pearson_delta_pertmean"].mean()), 3),
            "pearson_delta_translated_top_mean": round(float(d["pearson_delta_translated_top"].mean()), 3),
            "pearson_delta_pertmean_top_mean": round(float(d["pearson_delta_pertmean_top"].mean()), 3),
            "n_delta": len(d),
        }
        d.to_csv(run / "eval_rna_to_atac_delta.csv", index=False)
    if "rna_to_adt" in idx:
        pred = np.load(run / "trans_rna_to_adt.npy")
        ids = idx["rna_to_adt"]
        meta = lat.loc[ids, KEYS].reset_index(drop=True)
        adt = mdata["adt"][ids]
        true = np.log1p(np.asarray(adt.X.todense() if hasattr(adt.X, "todense") else adt.X))
        predl = np.log1p(pred)
        pred_pb, true_pb = pseudobulk(predl, meta), pseudobulk(true, meta)
        raw = [pearson(pred_pb.loc[i].values, true_pb.loc[i].values) for i in pred_pb.index]
        d = delta_eval(pred_pb, true_pb, top=30)
        trans["rna_to_adt"] = {
            "pearson_raw_mean": round(float(np.nanmean(raw)), 3),
            "pearson_delta_translated_mean": round(float(d["pearson_delta_translated"].mean()), 3),
            "pearson_delta_pertmean_mean": round(float(d["pearson_delta_pertmean"].mean()), 3),
            "n_delta": len(d),
        }
    report["translation"] = trans
    (run / "eval.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
