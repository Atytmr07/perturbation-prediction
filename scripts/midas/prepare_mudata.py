"""Build a MIDAS-ready MuData from the COVID vaccine CITE-seq and ASAP-seq data.

Mosaic layout (MIDAS batch = assay, never donor or day):
    batch "CITE": rna + adt   (same cells)
    batch "ASAP": atac + adt  (same cells)

Leakage rules (leave-one-donor-out):
    * --test-donor D: feature selection (HVGs, peaks) uses training donors only,
      and only D's Day0 cells enter the MuData. D's post-vaccination cells are
      written to a separate held-out file for evaluation.
    * without --test-donor: exploration mode, all cells, features from all cells.

Example (CPU pilot):
    python scripts/midas/prepare_mudata.py --cells-per-group 300 --n-peaks 30000 \
        --out data/midas/pilot_all.h5mu
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import mudata as mu
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

DATA = Path("data/covid")
CITE_RNA = DATA / "PBMC_vaccine_CITE__RNA.h5ad"
CITE_ADT = DATA / "PBMC_vaccine_CITE__ADT.h5ad"
ASAP_ATAC = DATA / "PBMC_vaccine_ASAP__ATAC.h5ad"
ASAP_ADT = DATA / "PBMC_vaccine_ASAP__ADT.h5ad"
DAY_ORDER = ["Day0", "Day2", "Day11", "Day28"]
CHROMS = [f"chr{i}" for i in range(1, 23)]
ad.settings.allow_write_nullable_strings = True


def subsample(obs, per_group, seed, keys=("donor", "timepoint")):
    rng = np.random.default_rng(seed)
    keep = []
    for _, idx in obs.groupby(list(keys), observed=True).indices.items():
        if per_group and len(idx) > per_group:
            idx = rng.choice(idx, per_group, replace=False)
        keep.extend(np.sort(idx).tolist())
    return np.sort(np.asarray(keep))


def load_rows(path, rows, cols=None):
    a = ad.read_h5ad(path, backed="r")
    sub = a[rows].to_memory()
    a.file.close()
    if cols is not None:
        sub = sub[:, cols].copy()
    sub.X = sp.csr_matrix(sub.X, dtype=np.float32)
    return sub


def select_hvgs(rna, train_mask, n):
    tmp = rna[train_mask].copy()
    sc.pp.normalize_total(tmp, target_sum=1e4)
    sc.pp.log1p(tmp)
    sc.pp.highly_variable_genes(tmp, n_top_genes=n, flavor="seurat")
    return tmp.var_names[tmp.var["highly_variable"]].tolist()


def select_peaks(atac, train_mask, n):
    names = pd.Index(atac.var_names)
    chrom = names.str.split("-").str[0]
    ok = np.isin(chrom, CHROMS)
    frac = np.asarray((atac.X[train_mask] > 0).mean(axis=0)).ravel()
    frac[~ok] = -1
    top = np.argsort(-frac)[:n]
    top = top[frac[top] > 0]
    sel = names[top]
    # order by chromosome, then start position, so chunks are contiguous
    df = pd.DataFrame({"name": sel})
    parts = df["name"].str.split("-", expand=True)
    df["chrom"] = pd.Categorical(parts[0], categories=CHROMS, ordered=True)
    df["start"] = parts[1].astype(int)
    df = df.sort_values(["chrom", "start"])
    dims = df.groupby("chrom", observed=False).size().reindex(CHROMS).fillna(0).astype(int)
    dims = [int(d) for d in dims if d > 0]
    return df["name"].tolist(), dims


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--test-donor", default=None)
    p.add_argument("--cells-per-group", type=int, default=0, help="per donor x day x assay; 0 = all")
    p.add_argument("--n-hvg", type=int, default=4000)
    p.add_argument("--n-peaks", type=int, default=100000)
    p.add_argument("--drop-isotypes", action="store_true", default=True)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--batch-by-day", action="store_true",
                   help="MIDAS batch = assay x day (u-swap counterfactual baseline, MultiCPA/totalVI style)")
    p.add_argument("--out", required=True)
    args = p.parse_args()

    cobs = ad.read_h5ad(CITE_RNA, backed="r").obs.copy()
    aobs = ad.read_h5ad(ASAP_ADT, backed="r").obs.copy()
    crow = subsample(cobs, args.cells_per_group, args.seed)
    arow = subsample(aobs, args.cells_per_group, args.seed + 1)
    print(f"CITE cells {len(crow)}, ASAP cells {len(arow)}")

    rna = load_rows(CITE_RNA, crow)
    cadt = load_rows(CITE_ADT, crow)
    aadt = load_rows(ASAP_ADT, arow)
    atac = load_rows(ASAP_ATAC, arow)

    if args.test_donor:
        c_train = (rna.obs["donor"] != args.test_donor).values
        a_train = (atac.obs["donor"] != args.test_donor).values
    else:
        c_train = np.ones(rna.n_obs, bool)
        a_train = np.ones(atac.n_obs, bool)

    hvgs = select_hvgs(rna, c_train, args.n_hvg)
    peaks, atac_dims = select_peaks(atac, a_train, args.n_peaks)
    adt_feats = [f for f in cadt.var_names if f in set(aadt.var_names)]
    if args.drop_isotypes:
        adt_feats = [f for f in adt_feats if not ("igg" in f.lower() or "isotype" in f.lower())]
    rna = rna[:, hvgs].copy()
    atac = atac[:, peaks].copy()
    cadt = cadt[:, adt_feats].copy()
    aadt = aadt[:, adt_feats].copy()
    print(f"features: rna {len(hvgs)}, adt {len(adt_feats)}, atac {len(peaks)} in {len(atac_dims)} chunks")

    def tidy(a, prefix, assay, ct_col):
        a.obs_names = [f"{prefix}_{i}" for i in range(a.n_obs)]
        a.obs = pd.DataFrame({
            "batch": (assay + "_" + a.obs["timepoint"].astype(str)).values if args.batch_by_day else assay,
            "assay": assay,
            "donor": a.obs["donor"].astype(str).values,
            "day": a.obs["timepoint"].astype(str).values,
            "celltype": a.obs[ct_col].astype(str).values,
        }, index=a.obs_names)
        return a

    rna = tidy(rna, "CITE", "CITE", "celltypel1")
    cadt = tidy(cadt, "CITE", "CITE", "celltypel1")
    atac = tidy(atac, "ASAP", "ASAP", "predicted.CITE_l1")
    aadt = tidy(aadt, "ASAP", "ASAP", "predicted.CITE_l1")
    adt = ad.concat([cadt, aadt], join="outer")
    adt.obs = pd.concat([cadt.obs, aadt.obs])

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    if args.test_donor:
        held = {}
        for name, a in [("rna", rna), ("adt", adt), ("atac", atac)]:
            post = (a.obs["donor"] == args.test_donor) & (a.obs["day"] != "Day0")
            held[name] = a[post.values].copy()
            a._inplace_subset_obs(~post.values)
        mu.MuData(held).write(out.with_name(out.stem + "_heldout.h5mu"))

    mdata = mu.MuData({"rna": rna, "adt": adt, "atac": atac})
    mdata.uns["atac_dims"] = atac_dims
    mdata.uns["test_donor"] = args.test_donor or ""
    mdata.write(out)
    meta = {"test_donor": args.test_donor, "n_cite": int(rna.n_obs), "n_asap": int(atac.n_obs),
            "n_hvg": len(hvgs), "n_adt": len(adt_feats), "n_peaks": len(peaks), "atac_dims": atac_dims}
    out.with_suffix(".json").write_text(json.dumps(meta, indent=2))
    print("wrote", out, meta)


if __name__ == "__main__":
    main()
