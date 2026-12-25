"""Task 1 go/no-go gate on Frangieh: is the protein response recoverable from the
measured RNA response, and does a linear map already do it?

Task 1 hides a whole knockout's protein in every condition. RNA stays measured,
so the reference is a ridge from the *measured* RNA delta of the test group to
its protein delta. `pertbench.models.CrossModal` is a different model: it maps a
*predicted* RNA delta and belongs to Task 2.

`PerturbationMean` is undefined here by construction: a knockout hidden in all
three conditions has no measured protein response anywhere in training.

GO / NO-GO RULE, fixed before the run:
  On the groups with a pronounced protein effect, reported separately for the
  own-protein and pathway strata, compare ridge against NoChange by a Wilcoxon
  signed-rank test over groups, and against the split-half ceiling.
    NO-GO for the three extensions as the headline contribution
        ridge beats NoChange (p < 0.05) and reaches >= 70% of the split-half
        reference's improvement over NoChange. A linear map on measured RNA already does
        the job; the extensions would be competing for the remainder.
    GO   ridge does not beat NoChange, or stays below 40% of that reference.
         There is a gap a model could fill.
    UNCLEAR  anything between, or fewer than 10 knockouts in a stratum.
  The unit is the knockout: its three conditions are not independent samples.
  The decision itself is the team's and the advisor's; this script only
  produces the table the rule is read against.

Usage:
    python scripts/frangieh/01_task1_gate.py --build      # one-off pseudobulk, ~4 min
    python scripts/frangieh/01_task1_gate.py
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertbench.data import KEYS, pseudobulk_sparse            # noqa: E402
from pertbench.datasets import DATA, FILES, _read             # noqa: E402
from pertbench.metrics import condition_metrics               # noqa: E402

CACHE = DATA / "frangieh_task1_pseudobulk.npz"
OUT = ROOT / "results" / "frangieh_task1_gate"

# A knockout of one of these genes hits its own protein in the panel. Name matching
# would miss most of them: CD119 is IFNGR1, CD117 is KIT, CD202b is TEK.
ADT_GENE = {
    "CD117": "KIT", "CD119": "IFNGR1", "CD140a": "PDGFRA", "CD140b": "PDGFRB",
    "CD172a": "SIRPA", "CD184": "CXCR4", "CD202b": "TEK", "CD274": "CD274",
    "CD29": "ITGB1", "CD309": "KDR", "CD44": "CD44", "CD47": "CD47",
    "CD49f": "ITGA6", "CD58": "CD58", "CD59": "CD59", "CD61": "ITGB3",
    "HLA_A": "HLA-A", "HLA_E": "HLA-E", "CD9": "CD9", "CD279": "PDCD1",
}

Z_THRESHOLD = 5.0     # same definition as docs/29: a pronounced effect in >= 1 protein
MIN_CELLS = 30
TOP_K = 3             # the panel has 20 proteins, so "top20" would be plain MSE


def build():
    """All-gene pseudobulk, built sparsely. Feature selection happens per fold, not here."""
    import scipy.sparse as sp
    from pertbench.datasets import _frangieh_obs, _sparse_norm_select

    rna, prot = (_read(f) for f in FILES["frangieh2021"])
    shared = rna.obs_names.intersection(prot.obs_names)
    rna, prot = rna[shared], prot[shared]
    mask = (rna.obs["nperts"] <= 1).to_numpy()
    prot = prot[:, [not ("IgG" in v) for v in prot.var_names]]
    obs = _frangieh_obs(rna.obs, mask)
    genes = list(map(str, rna.var_names))
    prots = list(map(str, prot.var_names))

    Xr, _ = _sparse_norm_select(rna.X[mask], "log1p_cp10k", None)      # per cell, no leak
    Xp, _ = _sparse_norm_select(prot.X[mask], "clr", None)
    o, Mr = pseudobulk_sparse(Xr, obs, MIN_CELLS)
    o2, Mp = pseudobulk_sparse(Xp, obs, MIN_CELLS)
    assert o[KEYS].equals(o2[KEYS])

    # Split-half protein pseudobulks, for the ceiling: the best any model could do
    # given how noisy a group's own measurement is.
    rng = np.random.default_rng(0)
    half = rng.random(len(obs)) < 0.5
    oa, Mpa = pseudobulk_sparse(Xp[half], obs[half], MIN_CELLS // 2)
    ob, Mpb = pseudobulk_sparse(Xp[~half], obs[~half], MIN_CELLS // 2)

    # Per-protein SE of a group mean, for the effect-size z score.
    sd = np.sqrt(np.asarray(Xp.multiply(Xp).mean(0)).ravel() - np.asarray(Xp.mean(0)).ravel() ** 2)

    CACHE.parent.mkdir(exist_ok=True)
    np.savez_compressed(
        CACHE, obs=o.to_records(index=False), rna=Mr, prot=Mp, genes=np.array(genes),
        prots=np.array(prots), sd=sd,
        obs_a=oa.to_records(index=False), prot_a=Mpa,
        obs_b=ob.to_records(index=False), prot_b=Mpb)
    print(f"{CACHE}  groups={len(o)}  genes={len(genes)}  proteins={len(prots)}")


def strata(o: pd.DataFrame, Dp: np.ndarray, prots: list[str], sd: np.ndarray):
    """Effect-size stratum of every perturbed group, fixed before the run.

    A group counts as having a pronounced effect if any protein moves more than
    Z_THRESHOLD standard errors of the group mean. Among those, `own_protein`
    means the knockout's own gene product is in the panel. Returned alongside the
    flag so that other scripts score in exactly these strata instead of redefining
    them.
    """
    se = sd[None, :] / np.sqrt(o["n_cells"].to_numpy()[:, None])
    strong = (np.abs(Dp / se) > Z_THRESHOLD).any(axis=1)
    own = {ADT_GENE.get(p) for p in prots}
    is_own = np.array([g in own for g in o["perturbation"]])
    return strong, np.where(~strong, "weak", np.where(is_own, "own_protein", "pathway"))


def deltas(obs: pd.DataFrame, M: np.ndarray):
    """Group minus the control of the same condition. Returns the perturbed rows only."""
    ctrl = {r.cell_type: M[i] for i, r in obs.iterrows() if r.perturbation == "control"}
    keep = (obs["perturbation"] != "control").to_numpy()
    D = np.stack([M[i] - ctrl[obs["cell_type"].iloc[i]] for i in np.flatnonzero(keep)])
    return obs[keep].reset_index(drop=True), D


def fit_ridge(Xtr, Ytr, groups, seed, score_on=None):
    """alpha and PCA size chosen on the training groups only, grouped by knockout.

    `score_on` restricts the inner-CV loss to a subset of the training groups.
    93% of groups have no pronounced effect, so an unrestricted loss tunes the
    reference to fit noise and hands the gate an artificially weak bar. Using the
    effect-size flag of *training* groups is not leakage.
    """
    if score_on is None:
        score_on = np.ones(len(Xtr), bool)
    inner = list(GroupKFold(n_splits=3).split(Xtr, Ytr, groups))
    # The upper end is bounded by the smallest inner training set, not by the grid:
    # with few outer folds a group count below 320 is reached inside the CV first.
    cap = min(min(len(itr) for itr, _ in inner), Xtr.shape[1])
    grid_pcs = [n for n in (10, 20, 40, 80, 160, 320) if n < cap]
    # PCA components are ordered, so fit once per split at the largest size and
    # slice; refitting per (n_pcs, alpha) would be twelve times the work.
    splits = []
    for itr, ite in inner:
        p = PCA(n_components=max(grid_pcs), random_state=seed).fit(Xtr[itr])
        sel = score_on[ite]
        if not sel.any():
            sel = np.ones(len(ite), bool)
        splits.append((p.transform(Xtr[itr]), Ytr[itr], p.transform(Xtr[ite])[sel], Ytr[ite][sel]))
    best = None
    for n_pcs in grid_pcs:
        for alpha in (1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1000.0):
            err = [np.mean((Ridge(alpha=alpha).fit(a[:, :n_pcs], b).predict(c[:, :n_pcs]) - d) ** 2)
                   for a, b, c, d in splits]
            if best is None or np.mean(err) < best[0]:
                best = (np.mean(err), n_pcs, alpha)
    _, n_pcs, alpha = best
    p = PCA(n_components=n_pcs, random_state=seed).fit(Xtr)
    return p, Ridge(alpha=alpha).fit(p.transform(Xtr), Ytr), n_pcs, alpha


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--report", action="store_true", help="re-summarise per_group.csv without refitting")
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--tag", default="", help="suffix for the output directory, to keep a "
                                             "second protocol out of the pre-registered one")
    ap.add_argument("--fold-file", default="", help="knockout -> fold map; written if absent, "
                                                   "read if present. Only with --repeats 1, so "
                                                   "another model can be held to the same split.")
    args = ap.parse_args()
    out_dir = Path(str(OUT) + (f"_{args.tag}" if args.tag else ""))
    if args.build or not CACHE.exists():
        build()
        if args.build:
            return

    z = np.load(CACHE, allow_pickle=True)
    obs = pd.DataFrame(z["obs"])
    for c in KEYS:
        obs[c] = obs[c].astype(str)
    genes, prots, sd = list(z["genes"]), list(z["prots"]), z["sd"]
    gidx = {g: i for i, g in enumerate(genes)}
    pidx = {p: i for i, p in enumerate(prots)}
    GENE_ADT = {g: p for p, g in ADT_GENE.items() if g in gidx and p in pidx}
    o, Dr = deltas(obs, z["rna"])
    _, Dp = deltas(obs, z["prot"])

    strong, stratum = strata(o, Dp, prots, sd)
    print(pd.Series(stratum).value_counts().to_string(), "\n")

    # Split-half reference. Every model is scored against the SAME truth, half B,
    # and SplitHalf predicts it from half A of the group's own cells. It is a
    # reference for how much of a group's response is reproducible at all, NOT a
    # strict ceiling: both halves are noisy, so a model that smooths over groups
    # can beat it where the real effect is near zero. Training uses full-group
    # deltas throughout.
    oa, Dpa = deltas(pd.DataFrame(z["obs_a"]).astype({c: str for c in KEYS}), z["prot_a"])
    ob, Dpb = deltas(pd.DataFrame(z["obs_b"]).astype({c: str for c in KEYS}), z["prot_b"])
    ka = {k: i for i, k in enumerate(oa[KEYS].itertuples(index=False, name=None))}
    kb = {k: i for i, k in enumerate(ob[KEYS].itertuples(index=False, name=None))}

    fold_file = Path(args.fold_file) if args.fold_file else None
    if fold_file is not None and args.repeats != 1:
        raise SystemExit("--fold-file needs --repeats 1: one map cannot stand for several repeats")

    rows = []
    for rep in ([] if args.report else range(args.repeats)):
        ko = o["perturbation"].to_numpy()
        rng = np.random.default_rng(rep)
        uniq = np.array(sorted(set(ko)))
        if fold_file is not None and fold_file.exists():
            fold_of = {k: int(v) for k, v in json.loads(fold_file.read_text())["fold_of"].items()}
            missing = set(uniq) - set(fold_of)
            if missing:
                raise SystemExit(f"{fold_file} does not cover {len(missing)} knockouts")
        else:
            fold_of = {k: int(v) for k, v in zip(uniq, rng.permutation(len(uniq)) % args.folds)}
            if fold_file is not None:
                fold_file.parent.mkdir(parents=True, exist_ok=True)
                fold_file.write_text(json.dumps({"folds": args.folds, "seed": rep,
                                                 "fold_of": fold_of}, indent=1))
                print(f"wrote {fold_file}")
        folds = np.array([fold_of[k] for k in ko])
        for f in range(args.folds):
            te, tr = folds == f, folds != f
            p, m, n_pcs, alpha = fit_ridge(Dr[tr], Dp[tr], ko[tr], rep, score_on=strong[tr])
            pred_ridge = m.predict(p.transform(Dr[te]))

            # Own-protein references. A PCA of training knockouts cannot carry the
            # single-gene direction of a held-out knockout, so ridge is structurally
            # blind exactly where the effect is largest. These two say whether a
            # one-line rule closes that stratum: TargetGene scales the target's own
            # RNA delta, OwnProteinMean ignores RNA and uses the average drop.
            own_tr = np.array([k in GENE_ADT for k in ko[tr]]) & strong[tr]
            beta, drop = None, None
            if own_tr.sum() >= 3:
                xs = np.array([Dr[np.flatnonzero(tr)[j], gidx[ko[np.flatnonzero(tr)[j]]]]
                               for j in np.flatnonzero(own_tr)])
                ys = np.array([Dp[np.flatnonzero(tr)[j], pidx[GENE_ADT[ko[np.flatnonzero(tr)[j]]]]]
                               for j in np.flatnonzero(own_tr)])
                beta = float(xs @ ys / (xs @ xs)) if xs @ xs > 0 else 0.0
                drop = float(ys.mean())
            for j, i in enumerate(np.flatnonzero(te)):
                key = tuple(o[KEYS].iloc[i])
                if key not in ka or key not in kb:
                    continue                      # too few cells to split in half
                truth = Dpb[kb[key]]
                cond = o["cell_type"].iloc[i]
                oth = tr & (o["cell_type"].to_numpy() == cond)
                preds = {"NoChange": np.zeros(Dp.shape[1]),
                         "OtherMean": Dp[oth].mean(0),
                         "Ridge": pred_ridge[j],
                         "SplitHalf": Dpa[ka[key]]}
                if key[0] in GENE_ADT and beta is not None:
                    pr = pidx[GENE_ADT[key[0]]]
                    v = pred_ridge[j].copy()
                    v[pr] = beta * Dr[i, gidx[key[0]]]
                    preds["TargetGene"] = v
                    v2 = pred_ridge[j].copy()
                    v2[pr] = drop
                    preds["OwnProteinMean"] = v2
                for name, pv in preds.items():
                    r = {"repeat": rep, "fold": f, "perturbation": key[0], "condition": key[1],
                         "stratum": stratum[i], "model": name, "n_pcs": n_pcs, "alpha": alpha}
                    r.update(condition_metrics(pv, truth, np.zeros(Dp.shape[1]), top_k=TOP_K))
                    rows.append(r)
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.report:
        res = pd.read_csv(out_dir / "per_group.csv")
    else:
        res = pd.DataFrame(rows)
        res.to_csv(out_dir / "per_group.csv", index=False)

    # Average over repeats and over the conditions of one knockout. The three
    # conditions of a knockout are not independent samples, so the paired test
    # runs over knockouts; testing over groups would triple the apparent n.
    g = res.groupby(["stratum", "model", "perturbation"])[
        ["mse", f"mse_top{TOP_K}", "pearson_delta"]].mean().reset_index()
    n_groups = res.groupby("stratum")[["perturbation", "condition"]].apply(
        lambda d: d.drop_duplicates().shape[0]).to_dict()
    lines = []
    for st in ["own_protein", "pathway", "weak"]:
        s = g[g.stratum == st]
        if s.empty:
            continue
        piv = s.pivot_table(index="perturbation", columns="model", values="mse")
        tab = s.groupby("model")[["mse", f"mse_top{TOP_K}", "pearson_delta"]].mean().round(4)
        tab["n_knockouts"] = len(piv)
        tab["n_groups"] = n_groups.get(st)
        for mdl in piv.columns:
            if mdl == "NoChange":
                continue
            d = (piv[mdl] - piv["NoChange"]).dropna()
            tab.loc[mdl, "better_than_nochange"] = int((d < 0).sum())
            tab.loc[mdl, "wilcoxon_p"] = round(float(stats.wilcoxon(d).pvalue), 4) if len(d) > 5 else np.nan
        # The gate reads against this: how much of the reachable improvement over
        # NoChange, as bounded by the group's own measurement noise, a model takes.
        # Printed for every model, so a later entrant's share is on the same scale
        # as ridge's and lands in summary.txt rather than in a one-off calculation.
        for metric in ("mse", f"mse_top{TOP_K}"):
            t = s.groupby("model")[metric].mean()
            if "SplitHalf" not in t or "NoChange" not in t:
                continue
            reach = t["NoChange"] - t["SplitHalf"]
            if not reach > 0:
                continue
            for mdl in t.index:
                if mdl in ("NoChange", "SplitHalf"):
                    continue
                frac = (t["NoChange"] - t[mdl]) / reach
                tab.loc[mdl, f"ceiling_frac_{metric}"] = round(float(frac), 3)
        lines.append(f"\n### {st}  (n = {len(piv)} groups)\n{tab.to_string()}")
        print(lines[-1])
    (out_dir / "summary.txt").write_text("\n".join(lines), encoding="utf-8")
    (out_dir / "summary.json").write_text(json.dumps(
        # --report reads a table someone else may have written, so the folds and
        # repeats it actually holds are recorded, not this invocation's defaults.
        {"z_threshold": Z_THRESHOLD, "top_k": TOP_K,
         "folds": args.folds, "repeats": args.repeats,
         "folds_in_table": sorted(int(f) for f in res["fold"].unique()),
         "repeats_in_table": sorted(int(r) for r in res["repeat"].unique()),
         "strata": pd.Series(stratum).value_counts().to_dict()}, indent=2))


if __name__ == "__main__":
    main()
