import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pertbench import make_synthetic, pseudobulk  # noqa: E402
from pertbench.metrics import condition_metrics  # noqa: E402
from pertbench.models import (ContextRidge, NoChange, PerturbationMean,  # noqa: E402
                              default_models)
from pertbench.runner import evaluate_split, run, summarise  # noqa: E402
from pertbench.splits import SPLITS, unseen_context, unseen_perturbation  # noqa: E402


@pytest.fixture(scope="module")
def ct():
    return pseudobulk(make_synthetic(n_genes=60, n_proteins=10, n_peaks=20, n_perts=10,
                                     n_cell_types=2, n_donors=5, cells_per_condition=15, seed=1))


def test_pseudobulk_shapes(ct):
    assert len(ct.obs) == 11 * 2 * 5
    assert ct.means["rna"].shape == (110, 60)
    assert ct.is_control().sum() == 10


def test_splits_keep_controls_in_train(ct):
    for name, f in SPLITS.items():
        for s in f(ct):
            assert not (s.test & s.train).any()
            assert s.train[ct.is_control()].all(), name
            assert s.test.any(), name


def test_unseen_donor_hides_whole_donor(ct):
    s = unseen_context(ct, "donor", "donor0")
    test_donors = set(ct.obs.loc[s.test, "donor"])
    assert test_donors == {"donor0"}
    train_nc = s.train & ~ct.is_control()
    assert "donor0" not in set(ct.obs.loc[train_nc, "donor"])


def test_unseen_perturbation_disjoint(ct):
    s = unseen_perturbation(ct, frac=0.3)
    tr = set(ct.obs.loc[s.train, "perturbation"]) - {"control"}
    te = set(ct.obs.loc[s.test, "perturbation"])
    assert tr.isdisjoint(te)


def test_metrics_perfect_prediction():
    rng = np.random.default_rng(0)
    c, t = rng.normal(size=50), rng.normal(size=50)
    m = condition_metrics(t, t, c)
    assert m["mse"] == 0 and m["pearson_delta"] == pytest.approx(1) and m["direction_acc_top20"] == 1


def test_nochange_has_zero_delta(ct):
    df = evaluate_split(NoChange(), ct, unseen_context(ct, "donor", "donor1"))
    assert np.isnan(df["pearson_delta"]).all()  # zero predicted delta -> undefined correlation


def test_models_beat_nochange_on_unseen_donor(ct):
    s = unseen_context(ct, "donor", "donor2")
    base = evaluate_split(NoChange(), ct, s)["mse_top20"].mean()
    for m in [PerturbationMean(), ContextRidge()]:
        assert evaluate_split(m, ct, s)["mse_top20"].mean() < base


def test_donor_aware_model_helps_when_donor_interaction_exists():
    ct = pseudobulk(make_synthetic(n_donors=10, donor_interaction=1.0, seed=3))
    res = run([PerturbationMean(), ContextRidge()], ct, ["unseen_donor"], verbose=False)
    s = res[res.modality == "rna"].groupby("model")["mse_top20"].mean()
    assert s["ContextRidge"] < s["PerturbationMean"]


def test_full_run_smoke(ct):
    res = run(default_models(ct.modalities), ct, list(SPLITS), verbose=False)
    summ = summarise(res)
    assert set(summ["modality"]) == {"rna", "protein", "atac"}
    assert not res["mse"].isna().any()


def test_external_roundtrip(tmp_path, ct):
    import pandas as pd
    from pertbench.external import ExternalPredictions
    from pertbench.models import PerturbationMean
    s = unseen_context(ct, "donor", "donor3")
    train, test = ct.subset(s.train), ct.subset(s.test)
    pred = PerturbationMean().fit(train).predict(test.obs)
    rows = []
    for m, P in pred.items():
        df = pd.DataFrame(P, columns=ct.var[m])
        df = pd.concat([test.obs[["perturbation", "cell_type", "donor"]].reset_index(drop=True), df], axis=1)
        df.insert(3, "modality", m)
        rows.append(df)
    csv = tmp_path / "pred.csv"
    pd.concat(rows).to_csv(csv, index=False)
    a = evaluate_split(PerturbationMean(), ct, s)["mse"].to_numpy()
    b = evaluate_split(ExternalPredictions(csv, "ext"), ct, s)["mse"].to_numpy()
    assert np.allclose(a, b, atol=1e-6)


def _fake_covid(tmp_path, seed=0):
    """Two assays on different cells of the same donor x day samples, raw sparse counts."""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    donors, days, cts = [f"D{i}" for i in range(6)], ["0", "2", "10", "28"], ["CD4", "CD8", "Mono"]
    paths = {}
    for tname, mods in {"cite": {"rna": 300, "adt": 20}, "asap": {"atac": 500, "adt": 20}}.items():
        rows = [(d, day, c) for d in donors for day in days for c in cts for _ in range(rng.integers(15, 30))]
        obs = pd.DataFrame(rows, columns=["donor_id", "day", "celltype"])
        obs.index = [f"{tname}_{i}" for i in range(len(obs))]
        paths[tname] = {}
        for m, nf in mods.items():
            lam = rng.gamma(1.0, 1.0, nf)
            eff = 1 + (obs["day"].astype(int).to_numpy()[:, None] / 28) * rng.normal(0, 0.5, nf)
            X = rng.poisson(np.clip(lam * eff, 0.01, None))
            a = ad.AnnData(sp.csr_matrix(X.astype(np.float32)), obs=obs.copy())
            a.var_names = [f"{m}{j}" for j in range(nf)]
            p = tmp_path / f"{tname}_{m}.h5ad"
            a.write_h5ad(p)
            paths[tname][m] = str(p)
    return {"files": paths, "donor_key": "donor_id", "day_key": "day", "cell_type_key": "celltype",
            "control_day": "0", "n_top": {"rna": 100, "atac": 200}}


def test_covid_loader_merges_assays(tmp_path):
    from pertbench.datasets import covid_vaccine
    cfg = _fake_covid(tmp_path)
    ct = covid_vaccine(**cfg)
    assert set(ct.modalities) == {"rna", "cite_adt", "atac", "asap_adt"}
    assert ct.means["rna"].shape[1] == 100 and ct.means["atac"].shape[1] == 200
    assert len(ct.obs) == 6 * 4 * 3 and ct.is_control().sum() == 18
    strict = covid_vaccine(train_donors=[f"D{i}" for i in range(1, 6)], **cfg)
    assert strict.means["rna"].shape == ct.means["rna"].shape


def test_covid_lodo_runs(tmp_path):
    from pertbench.datasets import covid_vaccine
    from pertbench.models import default_models
    ct = covid_vaccine(**_fake_covid(tmp_path))
    df = evaluate_split(default_models(ct.modalities)[2], ct, unseen_context(ct, "donor", "D3"))
    assert set(df["donor"]) == {"D3"} and not df["mse"].isna().any()


def test_distribution_metrics_detect_shift():
    from pertbench.metrics import distribution_metrics
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=(400, 10)), rng.normal(size=(400, 10))
    near = distribution_metrics(a, b)
    small = distribution_metrics(a, b + 0.3)
    big = distribution_metrics(a, b + 1.0)
    for k in ("mmd", "energy"):
        assert abs(near[k]) < small[k] < big[k], k
    # same mean, different spread: invisible to pseudobulk metrics, visible here
    wide = distribution_metrics(a, b * 2.0)
    assert wide["energy"] > small["energy"] * 0.5 and wide["mmd"] > near["mmd"]


def test_covid_loader_per_table_keys_and_norm(tmp_path):
    """ASAP names the cell type column differently and ships pre-scaled ADT."""
    import anndata as ad
    from pertbench.datasets import covid_vaccine
    cfg = _fake_covid(tmp_path)
    for m, p in cfg["files"]["asap"].items():
        a = ad.read_h5ad(p)
        a.obs = a.obs.rename(columns={"celltype": "predicted_l1"})
        if m == "adt":  # dense, centred values like Seurat scale.data
            x = a.X.toarray()
            a.X = (x - x.mean(0)) / (x.std(0) + 1e-6)
        a.write_h5ad(p)
    cfg["cell_type_key"] = {"cite": "celltype", "asap": "predicted_l1"}
    ct = covid_vaccine(norm={"asap_adt": "none"}, **cfg)
    assert set(ct.modalities) == {"rna", "cite_adt", "atac", "asap_adt"}
    assert len(ct.obs) == 6 * 4 * 3
    # "none" keeps the scaled values: pseudobulk means of z-scores stay near 0
    assert abs(ct.means["asap_adt"].mean()) < 0.5


def test_evaluate_skips_conditions_without_control(ct):
    from pertbench.models import PerturbationMean
    # drop one context's control: its perturbed conditions must be skipped, not crash
    drop = ct.is_control() & (ct.obs["cell_type"] == "ct0").to_numpy() & (ct.obs["donor"] == "donor1").to_numpy()
    sub = ct.subset(~drop)
    df = evaluate_split(PerturbationMean(), sub, unseen_context(sub, "donor", "donor1"))
    assert len(df) and "ct0" not in set(df["cell_type"])


def test_covid_loader_fixed_feature_list(tmp_path):
    from pertbench.datasets import covid_vaccine
    cfg = _fake_covid(tmp_path)
    wanted = ["atac3", "atac7", "atac42", "not_a_peak"]
    f = tmp_path / "peaks.txt"
    f.write_text("\n".join(wanted) + "\n", encoding="utf-8")
    for spec in (str(f), wanted):
        ct = covid_vaccine(features={"atac": spec}, **cfg)
        assert ct.var["atac"] == ["atac3", "atac7", "atac42"]
        strict = covid_vaccine(features={"atac": spec}, train_donors=["D1", "D2", "D3", "D4", "D5"], **cfg)
        assert strict.var["atac"] == ["atac3", "atac7", "atac42"]


def _fake_frangieh(tmp_path, seed=0):
    """RNA and protein on the same cells, but shuffled and each with a cell the other lacks."""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    perts = ["control", "STAT1", "B2M", "CD274"]
    conds = ["Control", "IFN\u03b3", "Co-culture"]
    rows = [(p, c) for p in perts for c in conds for _ in range(12)]
    obs = pd.DataFrame(rows, columns=["perturbation", "perturbation_2"])
    obs["nperts"] = (obs["perturbation"] != "control").astype(int)
    obs.loc[rng.choice(len(obs), 6, replace=False), "nperts"] = 2   # multi-guide, must be dropped
    obs.index = [f"cell{i}" for i in range(len(obs))]
    out = {}
    for name, nf, extra in [("FrangiehIzar2021_RNA.h5ad", 80, "rna_only_cell"),
                            ("FrangiehIzar2021_protein.h5ad", 6, "prot_only_cell")]:
        o = pd.concat([obs, obs.iloc[[0]].rename(index={obs.index[0]: extra})])
        o = o.sample(frac=1.0, random_state=seed + nf)                # different order per file
        X = rng.poisson(1.5, (len(o), nf)).astype(np.float32)
        a = ad.AnnData(sp.csr_matrix(X), obs=o)
        a.var_names = ([f"g{j}" for j in range(nf - 3)] + ["STAT1", "B2M", "CD274"] if nf == 80
                       else ["CD274", "HLA_A", "CD47", "CD58", "Mouse_IgG1", "Rat_IgG2a"])
        a.write_h5ad(tmp_path / name)
        out[name] = len(o)
    return out


def test_frangieh_paired_loader_aligns_cells(tmp_path, monkeypatch):
    from pertbench import datasets
    _fake_frangieh(tmp_path)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    pd_ = datasets.frangieh2021(n_hvg=20)

    assert set(pd_.X) == {"rna", "protein"}
    # cells present in only one file are dropped, multi-guide cells too
    assert pd_.X["rna"].shape[0] == pd_.X["protein"].shape[0] == len(pd_.obs) == 4 * 3 * 12 - 6
    assert "Mouse_IgG1" not in pd_.var["protein"] and "Rat_IgG2a" not in pd_.var["protein"]
    assert set(pd_.obs["cell_type"]) == {"Control", "IFNg", "Co-culture"}
    # knockout targets survive HVG selection, which the RNA-delta reference needs
    assert {"STAT1", "B2M", "CD274"} <= set(pd_.var["rna"])


def test_frangieh_paired_loader_rejects_disjoint_files(tmp_path, monkeypatch):
    import anndata as ad
    import pandas as pd
    from pertbench import datasets
    _fake_frangieh(tmp_path)
    p = tmp_path / "FrangiehIzar2021_protein.h5ad"
    a = ad.read_h5ad(p)
    a.obs_names = [f"other{i}" for i in range(a.n_obs)]
    a.write_h5ad(p)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    with pytest.raises(ValueError, match="share no cell barcodes"):
        datasets.frangieh2021(n_hvg=20)


def _fake_martin_rufino(tmp_path, seed=0):
    """RNA and ATAC on the same cells, shuffled, each with a cell the other lacks.

    ATAC counts are deliberately above one, so that binarisation is observable in the
    output rather than assumed.
    """
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    rng = np.random.default_rng(seed)
    perts = ["non-targeting", "GATA1", "SPI1", "TAL1"]
    tps = ["2", "4", "6", "8"]
    rows = [(p, t, "HSC" if i % 2 else "MPP", 1 if p != "non-targeting" else 0)
            for p in perts for t in tps for i in range(12)]
    obs = pd.DataFrame(rows, columns=["perturbation", "timepoint", "celltype", "nguides"])
    obs.loc[rng.choice(len(obs), 8, replace=False), "nguides"] = 2   # multi-guide, droppable
    obs.index = [f"cell{i}" for i in range(len(obs))]
    for name, nf, extra, atac in [("MR2025_RNA.h5ad", 60, "rna_only_cell", False),
                                  ("MR2025_ATAC.h5ad", 40, "atac_only_cell", True)]:
        o = pd.concat([obs, obs.iloc[[0]].rename(index={obs.index[0]: extra})])
        o = o.sample(frac=1.0, random_state=seed + nf)               # different order per file
        X = rng.poisson(3.0 if atac else 1.5, (len(o), nf)).astype(np.float32)
        a = ad.AnnData(sp.csr_matrix(X), obs=o)
        a.var_names = ([f"peak{j}" for j in range(nf)] if atac
                       else [f"g{j}" for j in range(nf - 3)] + ["GATA1", "SPI1", "TAL1"])
        a.write_h5ad(tmp_path / name)
    return {"rna": "MR2025_RNA.h5ad", "atac": "MR2025_ATAC.h5ad"}


def test_martin_rufino_loader_aligns_cells(tmp_path, monkeypatch):
    from pertbench import datasets
    files = _fake_martin_rufino(tmp_path)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    pd_ = datasets.martin_rufino2025(files, control_label="non-targeting",
                                     single_guide_key="nguides", n_hvg=15, n_peaks=10,
                                     max_cells_per_group=5)

    assert set(pd_.X) == {"rna", "atac"}
    n = pd_.X["rna"].shape[0]
    assert n == pd_.X["atac"].shape[0] == len(pd_.obs)
    # uncapped, the count pins down both filters: cells present in only one file
    # are dropped, and so are the 8 multi-guide cells
    full = datasets.martin_rufino2025(files, control_label="non-targeting",
                                     single_guide_key="nguides", n_hvg=15, n_peaks=10,
                                     max_cells_per_group=None)
    assert len(full.obs) == 4 * 4 * 12 - 8
    # and without the guide column every single-file cell still goes
    loose = datasets.martin_rufino2025(files, control_label="non-targeting",
                                       n_hvg=15, n_peaks=10, max_cells_per_group=None)
    assert len(loose.obs) == 4 * 4 * 12
    # the per-group cap holds for the knockouts, while the controls keep their cells
    size = pd_.obs.groupby(["perturbation", "cell_type"], observed=True).size()
    assert size[size.index.get_level_values(0) != "control"].max() <= 5
    assert size["control"].min() > 5
    # the context is the timepoint
    assert set(pd_.obs["cell_type"]) == {"t2", "t4", "t6", "t8"}
    assert set(pd_.obs["donor"]) == {"pooled"}
    assert "control" in set(pd_.obs["perturbation"])
    # knockout targets survive HVG selection: without its own transcript the model
    # cannot see the knockdown
    assert {"GATA1", "SPI1", "TAL1"} <= set(pd_.var["rna"])
    assert pd_.X["atac"].shape[1] == len(pd_.var["atac"]) == 10
    # binarised: every nonzero entry of a cell became 1 and was scaled by the same
    # library size, so a cell's nonzero values are all equal even though the raw
    # counts were not
    for row in pd_.X["atac"]:
        nz = np.unique(np.round(row[row > 0], 5))
        assert len(nz) <= 1, nz


def test_martin_rufino_loader_rejects_disjoint_files(tmp_path, monkeypatch):
    import anndata as ad
    from pertbench import datasets
    files = _fake_martin_rufino(tmp_path)
    p = tmp_path / files["atac"]
    a = ad.read_h5ad(p)
    a.obs_names = [f"other{i}" for i in range(a.n_obs)]
    a.write_h5ad(p)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    with pytest.raises(ValueError, match="share no cell barcodes"):
        datasets.martin_rufino2025(files, control_label="non-targeting", n_hvg=15, n_peaks=10)
    with pytest.raises(ValueError, match="needs an 'atac' entry"):
        datasets.martin_rufino2025({"rna": files["rna"]})


def test_martin_rufino_loader_rejects_repeated_barcodes(tmp_path, monkeypatch):
    """Repeated barcodes used to surface as pandas' InvalidIndexError, which does not
    say which file is at fault. GSE274113 pools timepoints and replicates, so an
    unsuffixed barcode collision is the likely case, not an exotic one."""
    import anndata as ad
    from pertbench import datasets
    files = _fake_martin_rufino(tmp_path)
    p = tmp_path / files["atac"]
    a = ad.read_h5ad(p)
    names = list(a.obs_names)
    names[1] = names[0]                      # the same cell twice
    a.obs_names = names
    a.write_h5ad(p)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    with pytest.raises(ValueError, match="the atac file repeats cell barcodes"):
        datasets.martin_rufino2025(files, control_label="non-targeting", n_hvg=15, n_peaks=10)


def test_martin_rufino_loader_spares_controls_and_forces_peaks(tmp_path, monkeypatch):
    from pertbench import datasets
    files = _fake_martin_rufino(tmp_path)
    monkeypatch.setattr(datasets, "DATA", tmp_path)
    with pytest.warns(UserWarning, match="variance alone"):
        pd_ = datasets.martin_rufino2025(files, control_label="non-targeting", n_hvg=15,
                                         n_peaks=10, max_cells_per_group=2,
                                         max_control_cells=None)
    size = pd_.obs.groupby(["perturbation", "cell_type"], observed=True).size()
    # every delta is measured against its condition's control mean, so the control
    # groups must not be cut down to the knockout groups' size
    assert size[size.index.get_level_values(0) != "control"].max() <= 2
    assert size["control"].min() == 12

    # a named peak is kept whatever its variance, which is how the knocked-out loci
    # will be protected once the annotations are read
    forced = datasets.martin_rufino2025(files, control_label="non-targeting", n_hvg=15,
                                        n_peaks=3, force_peaks=["peak39"],
                                        max_cells_per_group=2)
    assert "peak39" in forced.var["atac"]
    assert forced.X["atac"].shape[1] == len(forced.var["atac"]) <= 4
    with pytest.raises(ValueError, match="none of the 1 given force_peaks"):
        datasets.martin_rufino2025(files, control_label="non-targeting", n_hvg=15,
                                   n_peaks=3, force_peaks=["no_such_peak"])


def _totalvi_module():
    """Import 05_task1_totalvi for its pure helpers. scvi is imported inside main, so
    this works in .venv, where scvi is not installed."""
    import importlib.util
    path = Path(__file__).resolve().parents[1] / "scripts" / "frangieh" / "05_task1_totalvi.py"
    spec = importlib.util.spec_from_file_location("totalvi_run", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_probe_warns_when_it_measured_nothing():
    """The quiet failure, found in a real run: trainko_in_batch came back n = 0, the
    medians were NaN, both comparisons were skipped by their own NaN guards, and the run
    printed nothing at all. A missing measurement must not read as a passing one."""
    mod = _totalvi_module()
    nan = float("nan")

    silent = mod.probe_warnings({"hidden": 13.5, "trainko_in_batch": nan},
                                {"hidden": 40, "trainko_in_batch": 0},
                                cells_per_group=60, rna_only_frac=0.3, min_cells=30)
    assert len(silent) == 1
    assert "did not measure trainko_in_batch" in silent[0]
    assert "about 18 cells" in silent[0]           # 60 x 0.3, against MIN_CELLS = 30
    assert "--cells-per-group 150" in silent[0]    # the floor that measures it properly
    # and it does not quote the hidden side's own number: with nothing to compare it
    # against, printing it next to a warning is how an unusable figure gets read as a result
    assert "13.5" not in silent[0]

    # the same numbers, measured: the classifier signature must be reported
    caught = mod.probe_warnings({"hidden": 0.11, "trainko_in_batch": 1.0},
                                {"hidden": 40, "trainko_in_batch": 12},
                                cells_per_group=300, rna_only_frac=0.3, min_cells=30)
    assert len(caught) == 1 and "adversarial classifier" in caught[0]

    # both sides equally flat: the ratio looks healthy, the floor still fires
    flat = mod.probe_warnings({"hidden": 0.19, "trainko_in_batch": 0.22},
                              {"hidden": 40, "trainko_in_batch": 12},
                              cells_per_group=300, rna_only_frac=0.3, min_cells=30)
    assert len(flat) == 1 and "little response for anyone" in flat[0]

    # a healthy run says nothing
    assert mod.probe_warnings({"hidden": 0.9, "trainko_in_batch": 1.0},
                              {"hidden": 40, "trainko_in_batch": 12},
                              cells_per_group=300, rna_only_frac=0.3, min_cells=30) == []
