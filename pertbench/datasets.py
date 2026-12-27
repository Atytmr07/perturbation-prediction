"""Loaders for public perturbation datasets (scPerturb harmonised h5ad files on Zenodo).

Files are cached under data/. Download them with scripts/download_data.py.
Each loader maps the dataset's own columns onto perturbation / cell_type / donor.
When a dataset has no donors, a replicate or batch column stands in, and the
loader says so, because "unseen replicate" is a much easier task than "unseen donor".
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from pertbench.data import PerturbData, _dense, _normalise_counts

DATA = Path(__file__).resolve().parents[1] / "data"
ZENODO = "https://zenodo.org/records/10044268/files/{}?download=1"

FILES = {
    "papalexi2021": ["PapalexiSatija2021_eccite_RNA.h5ad", "PapalexiSatija2021_eccite_protein.h5ad"],
    "frangieh2021_protein": ["FrangiehIzar2021_protein.h5ad"],
    "frangieh2021": ["FrangiehIzar2021_RNA.h5ad", "FrangiehIzar2021_protein.h5ad"],   # RNA file is 1.5 GB
    "norman2019": ["NormanWeissman2019_filtered.h5ad"],                               # 0.7 GB, RNA only
}


def _read(name: str):
    import anndata as ad
    p = DATA / name
    if not p.exists():
        raise FileNotFoundError(f"{p} missing; run: python scripts/download_data.py {name}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ad.read_h5ad(p)


def _hvg(x: np.ndarray, names: list[str], k: int, force: set[str] = frozenset()):
    """Top-k variance features, always keeping `force` (e.g. perturbation targets)."""
    order = np.argsort(-x.var(axis=0))
    keep = set(order[:k]) | {i for i, n in enumerate(names) if n in force}
    keep = np.array(sorted(keep))
    return x[:, keep], [names[i] for i in keep]


def _sparse_log1p_cp10k_hvg(x, names: list[str], k: int, force: set[str]):
    """log1p(CP10k) + top-k variance selection without densifying the full matrix."""
    import scipy.sparse as sp
    x = sp.csr_matrix(x, dtype=np.float32)
    lib = np.asarray(x.sum(axis=1)).ravel()
    lib[lib == 0] = 1
    x = sp.diags(1e4 / lib) @ x
    x.data = np.log1p(x.data)
    mean = np.asarray(x.mean(axis=0)).ravel()
    var = np.asarray(x.multiply(x).mean(axis=0)).ravel() - mean ** 2
    keep = set(np.argsort(-var)[:k]) | {i for i, n in enumerate(names) if n in force}
    keep = np.array(sorted(keep))
    return _dense(x[:, keep]), [names[i] for i in keep]


def _build(mods: dict, obs: pd.DataFrame, norm: dict, n_hvg: int, targets: set[str], mask) -> PerturbData:
    X, var = {}, {}
    for m, a in mods.items():
        names = list(map(str, a.var_names))
        if m == "rna" and norm[m] == "log1p_cp10k" and a.shape[1] > n_hvg:
            x, names = _sparse_log1p_cp10k_hvg(a.X[mask], names, n_hvg, targets)
        else:
            x = _normalise_counts(_dense(a.X[mask]), norm[m])
        X[m], var[m] = x.astype(np.float32), names
    perts = sorted(set(obs["perturbation"]) - {"control"})
    meta = pd.DataFrame({"perturbation": perts, "target_gene": perts})
    return PerturbData(X=X, obs=obs.reset_index(drop=True), var=var, pert_meta=meta)


def papalexi2021(n_hvg: int = 2000) -> PerturbData:
    """ECCITE-seq in THP-1 (Papalexi et al., Nat Genet 2021): RNA + 4 surface proteins, 25 target genes.

    Guides are collapsed to target genes. There is one cell line and no donors;
    the `donor` column holds the experimental replicate (rep1/rep3/rep4).
    """
    rna, prot = (_read(f) for f in FILES["papalexi2021"])
    o = rna.obs
    pert = o["perturbation"].astype(str).str.replace(r"g\d+$", "", regex=True)
    rep = o["hto"].astype(str).str.replace(r"-.*$", "", regex=True)
    mask = rep.isin(["rep1", "rep3", "rep4"]).to_numpy()
    obs = pd.DataFrame({"perturbation": pert[mask].to_numpy(), "cell_type": "THP-1", "donor": rep[mask].to_numpy()})
    return _build({"rna": rna, "protein": prot}, obs, {"rna": "log1p_cp10k", "protein": "clr"},
                  n_hvg, set(obs["perturbation"]), mask)


def frangieh2021_protein() -> PerturbData:
    """Perturb-CITE-seq in patient-derived melanoma cells (Frangieh et al., Nat Genet 2021), protein only.

    `cell_type` holds the culture condition (Control / IFN-gamma / TIL co-culture),
    so the unseen_cell_type split asks: predict the response under a new stimulus.
    Only single-guide cells are kept; isotype controls are dropped.
    """
    (prot,) = (_read(f) for f in FILES["frangieh2021_protein"])
    mask = (prot.obs["nperts"] <= 1).to_numpy()
    obs = _frangieh_obs(prot.obs, mask)
    prot = prot[:, [not re.search(r"IgG", v) for v in prot.var_names]]
    return _build({"protein": prot}, obs, {"protein": "clr"}, 0, set(), mask)


def _frangieh_obs(o: pd.DataFrame, mask: np.ndarray) -> pd.DataFrame:
    """Condition goes in `cell_type`, so unseen_context on it asks for a new stimulus."""
    cond = o["perturbation_2"].astype(str).map(lambda s: "IFNg" if s.startswith("IFN") else s)
    return pd.DataFrame({"perturbation": o["perturbation"].astype(str)[mask].to_numpy(),
                         "cell_type": cond[mask].to_numpy(), "donor": "patient"})


def frangieh2021(n_hvg: int = 2000) -> PerturbData:
    """Perturb-CITE-seq in patient-derived melanoma cells (Frangieh et al., Nat Genet 2021), RNA + protein.

    Paired version of `frangieh2021_protein`: the same cells with their RNA, which
    is what the RNA-delta-to-protein-delta reference of Task 1 needs. The two
    scPerturb files are intersected on cell barcodes rather than assumed to be in
    the same order. `cell_type` holds the culture condition (Control / IFNg /
    Co-culture). Only single-guide cells are kept; isotype controls are dropped.
    The RNA file is 1.5 GB.
    """
    rna, prot = (_read(f) for f in FILES["frangieh2021"])
    shared = rna.obs_names.intersection(prot.obs_names)
    if len(shared) == 0:
        raise ValueError("Frangieh RNA and protein files share no cell barcodes")
    rna, prot = rna[shared], prot[shared]
    mask = (rna.obs["nperts"] <= 1).to_numpy()
    prot = prot[:, [not re.search(r"IgG", v) for v in prot.var_names]]
    obs = _frangieh_obs(rna.obs, mask)
    return _build({"rna": rna, "protein": prot}, obs, {"rna": "log1p_cp10k", "protein": "clr"},
                  n_hvg, set(obs["perturbation"]), mask)


def martin_rufino2025(files: dict, perturbation_key: str = "perturbation",
                      timepoint_key: str = "timepoint", control_label: str = "control",
                      cell_type_key: str | None = None, donor_key: str | None = None,
                      single_guide_key: str | None = None, n_hvg: int = 2000,
                      n_peaks: int = 5000, force_peaks=None,
                      max_cells_per_group: int | None = 500,
                      max_control_cells: int | None = 20000,
                      seed: int = 0) -> PerturbData:
    """Perturb-multiome in human HSPCs (Martin-Rufino et al., Science 2025): RNA + ATAC.

    The only dataset here in which RNA and chromatin accessibility are measured in the
    **same cell**, which makes it the dataset for the RNA-to-ATAC direction of Task 1.
    Published design: a pooled CRISPR screen with 19 transcription-factor knockouts
    sampled at four timepoints, about 137,000 cells (GEO GSE274113).

    `cell_type` holds the timepoint, so unseen_context asks for the response at a
    sampling point the model has not seen, and the perturbation x context grid of
    Task 2 is knockout x timepoint. Pass `cell_type_key` to put the haematopoietic
    cell type in the context as well, as "<cell type>|<timepoint>".

    files: {"rna": name, "atac": name}, both under data/. Barcodes are intersected
    rather than assumed aligned.

    The column names are parameters rather than constants because the processed
    object's cell-level annotations have not been read yet: the GEO sample titles
    carry only a replicate number, so the timepoint has to come from inside the
    object. Fill them from the inspect step.

    `force_peaks` keeps the given peaks whatever their variance, as a list of names
    or a path to one name per line. Nothing is forced by default, and on binarised
    CP10k data the top variance goes to the most accessible peaks, so without it there
    is no guarantee that the peaks at the 19 knocked-out loci survive selection. For
    the RNA-to-ATAC direction those are the peaks the perturbation acts on. Reporting
    how many of the 19 loci keep a peak needs the peak annotations, so it waits on the
    download; `force_peaks` is what the answer plugs into.

    Controls are capped by `max_control_cells`, not by `max_cells_per_group`: every
    delta is measured against its condition's control mean, so capping controls to a
    per-group size starves every group at once.

    `n_peaks` and `max_cells_per_group` exist for memory, not for science: the
    processed object is about 31 GB and `PerturbData` holds dense matrices, so the
    defaults keep a cell-level object small enough to work with. Raise both for a
    real run and say what was used.

    Feature selection runs on every cell passed, as in frangieh2021. That is not
    the leakage rule being relaxed: the Task 1 scripts select their own HVGs from
    the cells that are not hidden, which is where the rule is enforced.

    NOT YET RUN ON THE REAL FILE. The frangieh2021 loader was also written against
    fake data and the real file produced two surprises (a forced-target count above
    n_hvg, and condition labels carrying a prefix), so treat the defaults here as
    unverified until a run on the real object reports otherwise.
    """
    for key in ("rna", "atac"):
        if key not in files:
            raise ValueError(f"files needs an '{key}' entry; got {sorted(files)}")
    rna, atac = (_read(files[k]) for k in ("rna", "atac"))
    for key, a in (("rna", rna), ("atac", atac)):
        if not a.obs_names.is_unique:
            dup = list(a.obs_names[a.obs_names.duplicated()][:3])
            raise ValueError(
                f"the {key} file repeats cell barcodes, e.g. {dup}. GSE274113 pools four "
                "timepoints and their replicates, so a barcode alone need not be unique: "
                "the barcodes have to carry their sample suffix before the two files can "
                "be aligned on them")
    shared = rna.obs_names.intersection(atac.obs_names)
    if len(shared) == 0:
        raise ValueError("Martin-Rufino RNA and ATAC files share no cell barcodes")
    rna, atac = rna[shared], atac[shared]
    o = rna.obs

    pert = o[perturbation_key].astype(str)
    pert = pert.where(pert != str(control_label), "control")
    tp = o[timepoint_key].astype(str)
    tp = tp.where(~tp.str.fullmatch(r"\d+"), "t" + tp)            # "2" -> "t2", "day2" stays
    context = tp if cell_type_key is None else o[cell_type_key].astype(str) + "|" + tp
    obs = pd.DataFrame({"perturbation": pert.to_numpy(), "cell_type": context.to_numpy(),
                        "donor": (o[donor_key].astype(str).to_numpy() if donor_key else "pooled")})

    mask = np.ones(len(obs), bool)
    if single_guide_key is not None:
        if single_guide_key not in o:
            raise ValueError(f"{single_guide_key} is not a column of the RNA file")
        mask &= (o[single_guide_key].to_numpy() <= 1)
    if max_cells_per_group or max_control_cells:
        rng = np.random.default_rng(seed)
        capped = np.zeros(len(obs), bool)
        groups = obs[mask].groupby(["perturbation", "cell_type"], observed=True).indices
        for (pert_name, _), idx in groups.items():
            rows = np.flatnonzero(mask)[idx]
            cap = max_control_cells if pert_name == "control" else max_cells_per_group
            capped[rows if not cap or len(rows) <= cap
                   else rng.choice(rows, cap, replace=False)] = True
        mask = capped

    # The knockout targets are forced in: without its own transcript in the input the
    # model cannot see the knockdown, and for the RNA-to-ATAC direction that transcript
    # is where the perturbation enters. Taken from the cells that survive the filters,
    # so a knockout the guide filter removed entirely does not keep its transcript.
    perts = sorted(set(obs["perturbation"][mask]) - {"control"})
    rna_names = list(map(str, rna.var_names))
    xr, rna_names = _sparse_log1p_cp10k_hvg(rna.X[mask], rna_names, n_hvg, set(perts))

    all_peaks = np.asarray(atac.var_names.astype(str))
    force_idx: set[int] = set()
    if force_peaks is not None:
        wanted = _feature_list(force_peaks)
        force_idx = {i for i, n in enumerate(all_peaks) if n in wanted}
        if not force_idx:
            raise ValueError(f"none of the {len(wanted)} given force_peaks are in {files['atac']}")
    elif n_peaks and n_peaks < len(all_peaks):
        warnings.warn("ATAC peaks are being selected on variance alone. On binarised CP10k "
                      "data that favours the most accessible peaks, so the peaks at the "
                      "knocked-out loci may not survive. Pass force_peaks once the peak "
                      "annotations are read.", stacklevel=2)
    xa, keep = _sparse_norm_select(atac.X[mask], "binary_log1p_cp10k", n_peaks, force_idx)
    atac_names = list(all_peaks[keep] if keep is not None else all_peaks)
    return PerturbData(X={"rna": xr.astype(np.float32), "atac": _dense(xa).astype(np.float32)},
                       obs=obs[mask].reset_index(drop=True),
                       var={"rna": rna_names, "atac": atac_names},
                       pert_meta=pd.DataFrame({"perturbation": perts, "target_gene": perts}))


def _sparse_norm_select(X, kind: str, n_top: int | None, force_idx: set[int] | None = None):
    """Normalise a cells x features count matrix sparsely and keep the n_top most variable
    features, plus any column in `force_idx` whatever its variance."""
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    if kind == "binary_log1p_cp10k":   # ATAC peaks: binarise first
        X.data[:] = 1.0
        kind = "log1p_cp10k"
    if kind == "log1p_cp10k":
        lib = np.asarray(X.sum(axis=1)).ravel()
        lib[lib == 0] = 1
        X = sp.diags(1e4 / lib) @ X
        X.data = np.log1p(X.data)
    elif kind == "clr":                # ADT
        Xd = np.log1p(X.toarray())
        X = sp.csr_matrix(Xd - Xd.mean(axis=1, keepdims=True))
    elif kind != "none":
        raise ValueError(kind)
    keep = None
    if n_top and n_top < X.shape[1]:
        mean = np.asarray(X.mean(axis=0)).ravel()
        var = np.asarray(X.multiply(X).mean(axis=0)).ravel() - mean ** 2
        keep = set(np.argsort(-var)[:n_top]) | (force_idx or set())
        keep = np.sort(np.fromiter(keep, int, len(keep)))
        X = X[:, keep]
    return X, keep


def _feature_list(spec) -> set[str]:
    if isinstance(spec, (str, Path)):
        return {ln.strip() for ln in Path(spec).read_text(encoding="utf-8").splitlines() if ln.strip()}
    return set(map(str, spec))


def covid_vaccine(files: dict, donor_key: str, day_key: str, cell_type_key: str | dict, control_day: str,
                  norm: dict | None = None, n_top: dict | None = None, min_cells: int = 10,
                  cell_type_map: dict | None = None, train_donors: list[str] | None = None,
                  features: dict | None = None):
    """Zhang et al. 2023 (Nat Immunol) COVID vaccination: 6 donors x day 0/2/11/28,
    CITE-seq (RNA+ADT) and ASAP-seq (ATAC+ADT) on different aliquots of the same samples.

    files: {table: {modality: h5ad path}}, e.g.
        {"cite": {"rna": ".../PBMC_vaccine_CITE__RNA.h5ad", "adt": ".../PBMC_vaccine_CITE__ADT.h5ad"},
         "asap": {"atac": ".../PBMC_vaccine_ASAP__peaks.h5ad", "adt": ".../PBMC_vaccine_ASAP__ADT.h5ad"}}
    Returns one ConditionTable with modalities rna, cite_adt, atac, asap_adt (pseudobulk per
    donor x day x cell type). Day `control_day` becomes the control.

    train_donors: if given, feature selection (top-variance features) uses only these donors' cells,
    so the held-out donor does not leak into preprocessing.
    cell_type_key: one column name, or {table: column} when the assays name it differently
        (CITE "celltypel1" vs ASAP "predicted.CITE_l1").
    norm / n_top: keyed by modality ("adt") or, to override one table, "<table>_<modality>"
        (e.g. {"asap_adt": "none"} because ASAP only ships scaled ADT values).
    features: fixed feature list per modality (same keys as norm), as a list of names or a path to a
        text file with one name per line. Replaces top-variance selection for that modality, e.g.
        {"atac": "data/covid/antigen_module_peaks.txt"}. Names missing from the data are ignored.
    """
    import anndata as ad
    from pertbench.data import ConditionTable, merge_tables, pseudobulk_sparse
    norm = {"rna": "log1p_cp10k", "adt": "clr", "atac": "binary_log1p_cp10k", **(norm or {})}
    n_top = {"rna": 3000, "atac": 20000, **(n_top or {})}
    tables = {}
    for tname, mods in files.items():
        means, var, obs0 = {}, {}, None
        ct_key = cell_type_key[tname] if isinstance(cell_type_key, dict) else cell_type_key
        for m, path in mods.items():
            kind = norm.get(f"{tname}_{m}", norm[m])
            top = n_top.get(f"{tname}_{m}", n_top.get(m))
            a = ad.read_h5ad(path)
            o = a.obs
            ct = o[ct_key].astype(str)
            if cell_type_map:
                ct = ct.map(lambda s: cell_type_map.get(s, s))
            day = o[day_key].astype(str)
            label = day.where(~day.str.fullmatch(r"\d+"), "day" + day)  # "2" -> "day2", "Day2" stays
            obs = pd.DataFrame({"perturbation": np.where(day == str(control_day), "control", label),
                                "cell_type": ct.to_numpy(), "donor": o[donor_key].astype(str).to_numpy()})
            names = np.asarray(a.var_names.astype(str))
            fixed = (features or {}).get(f"{tname}_{m}", (features or {}).get(m))
            if fixed is not None:  # normalise on all features, then keep the given ones
                wanted = _feature_list(fixed)
                X, _ = _sparse_norm_select(a.X, kind, None)
                keep = np.array([i for i, n in enumerate(names) if n in wanted])
                if len(keep) == 0:
                    raise ValueError(f"{tname}_{m}: none of the given features are in {path}")
                X = X[:, keep]
            elif train_donors is None:
                X, keep = _sparse_norm_select(a.X, kind, top)
            else:  # pick features on training donors only, then apply to everyone
                in_train = obs["donor"].isin(train_donors).to_numpy()
                _, keep = _sparse_norm_select(a.X[in_train], kind, top)
                X, _ = _sparse_norm_select(a.X, kind, None)
                if keep is not None:
                    X = X[:, keep]
            names = names[keep] if keep is not None else names
            pb_obs, M = pseudobulk_sparse(X, obs, min_cells=min_cells)
            if obs0 is None:
                obs0 = pb_obs
            elif not obs0[["perturbation", "cell_type", "donor"]].equals(pb_obs[["perturbation", "cell_type", "donor"]]):
                raise ValueError(f"{tname}: modalities do not share cells/metadata")
            means[m], var[m] = M, list(names)
        tables[tname] = ConditionTable(obs=obs0, means=means, var=var)
    return merge_tables(tables) if len(tables) > 1 else next(iter(tables.values()))


LOADERS = {"papalexi2021": papalexi2021, "frangieh2021_protein": frangieh2021_protein,
           "frangieh2021": frangieh2021}
