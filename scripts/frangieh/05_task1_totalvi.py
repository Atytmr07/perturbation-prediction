"""totalVI on the Frangieh Task 1 gate: one fold of hidden knockouts per run.

The scvi-tools reference for this task is totalVI, not MultiVI, and the reason is
a capability one rather than a preference. In scvi-tools 1.5.1 `MULTIVI` exposes
no method that returns protein *values*: `get_normalized_expression` decodes RNA
only (`px_scale`), and the single protein getter,
`get_protein_foreground_probability`, returns `1 - py_mixing`, a probability.
The gate scores a CLR delta, so a probability cannot enter it. `TOTALVI`'s
`get_normalized_expression` returns `(rna, protein)` and takes `transform_batch`,
which is exactly the readout 03_task1_midas.py gets from MIDAS's
`x_trans["rna_to_adt"]`. MultiVI entered this project from the Fu et al. 2025
benchmark, where it is strong on *mosaic* RNA+ADT, i.e. the COVID setup of two
assays over different cells. Frangieh is paired CITE-seq, which is totalVI's case.

Everything else is held to 03_task1_midas.py so the two are comparable: the same
fold map, the same hiding rule, the same HVG selection from the non-hidden cells
only, the same per-cell CLR, the same pseudobulk space, and the same output file
layout, so the scoring step reads either run identically.

Hiding. The knockouts of one fold lose their protein in every condition and go to
an RNA-only batch, together with the controls and a slice of the training
knockouts, whose protein is dropped as well. Without that company the batch would
consist purely of test perturbations and the model could treat the perturbation
signal as a batch effect and remove it.

Protein is dropped by zeroing it for every cell of the RNA-only batch, which is
what "this batch did not measure protein" means to totalVI. Prediction then asks
for those cells with `transform_batch` set to the Full batch, i.e. decode them as
if they had been measured there.

Masking is real: `scvi/data/fields/_protein.py::_get_batch_mask_protein_data`
defines a protein as absent in a batch when it is all-zero there, and the mask is
taken out of the reconstruction loss. --probe still checks it, because the design
rests on it.

The classifier is the sharper risk. When a panel is all-zero in some batch,
totalVI switches its adversarial classifier on by itself. The batch trap of
03_task1_midas.py therefore fires here automatically: if the RNA-only batch held
only the held-out knockouts, "batch" and "held-out knockout" would be the same
variable and the classifier would remove the perturbation signal as a technical
difference. --rna-only-frac is a requirement, not a precaution, and the script
refuses a run that sets it to zero.

So --probe reports two things, and the second is the one that decides whether a
run is usable:
  1. Do the hidden cells decode to non-zero protein at all (masking worked)?
  2. Is their *response* suppressed relative to the training knockouts sharing
     their batch? Both groups are hidden, so a gap between them cannot be the
     hiding; it is the signature of the classifier. Decoding above zero is not
     sufficient, because the classifier removes a signal rather than flattening a
     profile.

Usage:
    .venv-models/bin/python scripts/frangieh/05_task1_totalvi.py --fold 0 --probe --smoke
    .venv-models/bin/python scripts/frangieh/05_task1_totalvi.py --fold 0 \
        --cells-per-group 300 --epochs 200
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
ad.settings.allow_write_nullable_strings = True

from pertbench.data import KEYS, pseudobulk_sparse        # noqa: E402
from pertbench.datasets import FILES, _read               # noqa: E402

_spec = importlib.util.spec_from_file_location("gate", Path(__file__).with_name("01_task1_gate.py"))
gate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gate)                             # ADT_GENE, strata, deltas, CACHE, MIN_CELLS

# `subsample`, `select_hvgs` and `clr` below are deliberate copies of
# 03_task1_midas.py rather than imports: importing that module would pull in scmidas
# and torch-on-MIDAS, which `.venv-models` does not have. Keep the two in step by hand;
# a change to the hiding or feature-selection rule has to be made in both.

OUT = ROOT / "results" / "frangieh_task1_totalvi"


def clr(X) -> np.ndarray:
    """Per-cell CLR, the same transform the gate applies to the measured protein."""
    Xd = np.log1p(np.asarray(X.todense() if sp.issparse(X) else X, dtype=np.float32))
    return Xd - Xd.mean(axis=1, keepdims=True)


def subsample(obs: pd.DataFrame, n: int, n_control: int, seed: int) -> np.ndarray:
    """Cap cells per (knockout, condition); controls get their own, much larger cap.

    Every delta in a condition is anchored on that condition's control mean, so a
    small control cap would add noise to every group at once.
    """
    rng = np.random.default_rng(seed)
    keep = []
    for (pert, _), idx in obs.groupby(KEYS[:2], observed=True).indices.items():
        cap = n_control if pert == "control" else n
        keep.append(idx if len(idx) <= cap else rng.choice(idx, cap, replace=False))
    return np.sort(np.concatenate(keep))


def select_hvgs(X, mask, k: int, force: np.ndarray | None = None) -> np.ndarray:
    """HVGs from the non-hidden cells only; `force` keeps the knockout targets in.

    A target whose own transcript is absent from the input leaves the model unable
    to see the knockdown at all, and the own-protein stratum is exactly where that
    transcript carries the signal. The target list comes from the perturbation
    labels, not from held-out measurements, so forcing it in is not leakage.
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


def delta_ratio(o: pd.DataFrame, Mpred: np.ndarray, Mtrue: np.ndarray,
                hidden_kos: set[str]) -> tuple[dict[str, float], dict[str, int]]:
    """Predicted over measured delta magnitude, median across groups, split by whether
    the knockout is the held-out one or a training knockout sharing its batch.

    Both are hidden from the model, so a gap between the two is not the hiding: it is
    what the adversarial classifier looks like when it removes the perturbation along
    with the batch. `o` indexes both matrices; rows must already be aligned.
    """
    ctrl_p = {r.cell_type: Mpred[i] for i, r in o.iterrows() if r.perturbation == "control"}
    ctrl_t = {r.cell_type: Mtrue[i] for i, r in o.iterrows() if r.perturbation == "control"}
    ratios: dict[str, list[float]] = {"hidden": [], "trainko_in_batch": []}
    for i, r in o.iterrows():
        if r.perturbation == "control" or r.cell_type not in ctrl_p:
            continue
        mt = float(np.mean(np.abs(Mtrue[i] - ctrl_t[r.cell_type])))
        if mt <= 0:
            continue
        mp = float(np.mean(np.abs(Mpred[i] - ctrl_p[r.cell_type])))
        ratios["hidden" if r.perturbation in hidden_kos else "trainko_in_batch"].append(mp / mt)
    med = {k: (float(np.median(v)) if v else float("nan")) for k, v in ratios.items()}
    return med, {k: len(v) for k, v in ratios.items()}


def probe_warnings(med: dict[str, float], counts: dict[str, int], cells_per_group: int,
                   rna_only_frac: float, min_cells: int) -> list[str]:
    """The probe's verdict in words, as a list of warnings; empty when nothing is wrong.

    A pure function because the dangerous case is the quiet one: a median of NaN skips
    every comparison, so the run reads as clean when in fact nothing was measured. That
    has to be exercised on fabricated numbers, not only seen in a real run.
    """
    out = []
    h, t = med["hidden"], med["trainko_in_batch"]
    if min(counts.values()) == 0:
        empty = " and ".join(k for k, v in counts.items() if v == 0)
        out.append(
            f"WARNING: the probe did not measure {empty}: no group of that kind cleared "
            f"MIN_CELLS = {min_cells}. The pseudobulk is built from the RNA-only cells "
            f"alone, so at --cells-per-group {cells_per_group} and --rna-only-frac "
            f"{rna_only_frac} such a group holds about {cells_per_group * rna_only_frac:.0f} "
            f"cells. This run cannot say whether the response survived; the other checks are "
            f"silent because the number is missing, not because it passed. Re-run with "
            f"--cells-per-group {int(1.5 * min_cells / rna_only_frac)} or more.")
    # A floor as well as a comparison. If the training knockouts in the batch are
    # themselves near-flat, the translation carries almost no response for anyone and the
    # comparison has nothing to compare: both sides are small and their ratio looks
    # reassuring. Masking that fails partially lands exactly here.
    if t == t and t < 0.3:
        out.append(
            f"WARNING: the training knockouts in the RNA-only batch reach only {t:.2f} of "
            f"their measured delta magnitude. The translation is carrying little response "
            f"for anyone, so the hidden/training comparison is not informative. Check the "
            f"masking before scoring this run.")
    if h == h and t == t and t > 0 and h < 0.5 * t:
        # Not an exit: the threshold is a judgement the team has to make, and the number is
        # more informative than a verdict. But it must not pass unseen.
        out.append(
            f"WARNING: the hidden groups' response is {h / t:.2f} of the training knockouts' "
            f"in the same batch. That is the signature of the adversarial classifier removing "
            f"the perturbation along with the batch. Raise --rna-only-frac or reconsider the "
            f"batch design before scoring this run.")
    return out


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
    ap.add_argument("--n-latent", type=int, default=20)
    ap.add_argument("--batch-size", type=int, default=256)
    ap.add_argument("--threads", type=int, default=14)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--no-rescale", action="store_true",
                    help="keep totalVI's normalised rate instead of putting it on the measured "
                         "protein library scale before CLR")
    ap.add_argument("--probe", action="store_true",
                    help="report what the model registered and compare the protein it returns "
                         "for hidden against training cells; always use it on a first run")
    ap.add_argument("--smoke", action="store_true", help="tiny end-to-end run, no gate value")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    if args.smoke:
        args.epochs, args.cells_per_group, args.control_cells = 2, 60, 600
        args.n_hvg = 500
        args.probe = True
    if args.probe and args.rna_only_frac > 0:
        # The probe's second number is built from the RNA-only cells alone, so a training
        # knockout reaches the pseudobulk with about cells-per-group x rna-only-frac cells
        # and has to clear the gate's MIN_CELLS. --smoke sets 60, which cannot.
        per_group = args.cells_per_group * args.rna_only_frac
        if per_group < 1.5 * gate.MIN_CELLS:
            print(f"NOTE: at --cells-per-group {args.cells_per_group} and --rna-only-frac "
                  f"{args.rna_only_frac} a training knockout enters the RNA-only batch with "
                  f"about {per_group:.0f} cells, against MIN_CELLS = {gate.MIN_CELLS}. The "
                  f"probe's second number will be thin or empty; "
                  f"--cells-per-group {int(1.5 * gate.MIN_CELLS / args.rna_only_frac)} or more "
                  f"measures it properly.")
    out = Path(args.out) if args.out else OUT / (f"smoke_fold{args.fold}" if args.smoke
                                                 else f"fold{args.fold}")
    out.mkdir(parents=True, exist_ok=True)

    import scvi                                            # noqa: PLC0415  (.venv-models only)
    import torch                                           # noqa: PLC0415
    torch.set_num_threads(args.threads)
    scvi.settings.seed = args.seed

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
            raise SystemExit(f"{name} matrix is not integer counts; totalVI expects counts")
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

    prot_counts = np.asarray(prot.X.todense() if sp.issparse(prot.X) else prot.X, dtype=np.float32)
    prot_true_clr = clr(prot_counts)                 # evaluation only, never seen by the model
    prot_names = list(map(str, prot.var_names))

    # The RNA-only batch measured no protein: zero the whole panel for those cells.
    prot_in = prot_counts.copy()
    prot_in[rna_only] = 0.0

    ids = [f"c{i}" for i in range(len(obs))]
    obs.index = ids
    adata = ad.AnnData(X=sp.csr_matrix(rna.X), obs=obs.copy(),
                       var=pd.DataFrame(index=list(map(str, rna.var_names))))
    adata.obs_names = ids
    adata.obsm["protein"] = pd.DataFrame(prot_in, index=ids, columns=prot_names)

    scvi.model.TOTALVI.setup_anndata(adata, protein_expression_obsm_key="protein",
                                     batch_key="batch")
    model = scvi.model.TOTALVI(adata, n_latent=args.n_latent)
    # totalVI turns its adversarial classifier on by itself when a panel is all-zero in
    # some batch (_totalvi.py sets _use_adversarial_classifier in that case). That makes
    # the batch trap of 03_task1_midas.py mandatory here rather than a precaution: if the
    # RNA-only batch were made of held-out knockouts alone, the classifier would have
    # "batch" and "held-out knockout" as the same variable and would remove the
    # perturbation signal as a technical difference. Hence the refusal below.
    adv = bool(getattr(model, "_use_adversarial_classifier", False))
    print(f"adversarial classifier: {adv}")
    if adv and args.rna_only_frac <= 0:
        raise SystemExit(
            "totalVI enabled its adversarial classifier and --rna-only-frac is 0, so the "
            "RNA-only batch holds held-out knockouts only. The classifier would then erase "
            "the perturbation signal as a batch effect. Use --rna-only-frac > 0.")
    if args.probe:
        # What did totalVI decide about the zeroed panel? With per-batch masking the
        # RNA-only batch should be recorded as missing protein. The attribute name has
        # changed across versions, so report whatever is present instead of asserting one.
        seen = {}
        for attr in ("protein_mask", "_protein_mask"):
            if hasattr(model, attr):
                seen[attr] = np.asarray(getattr(model, attr)).tolist()
        reg = model.adata_manager.registry.get("field_registries", {}).get("proteins", {})
        print("protein registry summary:", json.dumps(
            {"model_attrs": seen,
             "state_registry_keys": sorted(reg.get("state_registry", {}).keys())}, default=str))

    t1 = time.time()
    model.train(max_epochs=args.epochs, batch_size=args.batch_size)
    train_min = (time.time() - t1) / 60
    print(f"trained {args.epochs} epochs in {train_min:.1f} min")
    model.save(str(out / "model"), overwrite=True)

    # Readout. return_numpy stays False so the returned frames carry obs_names as the
    # index: the row identity is then explicit and does not have to be inferred from the
    # order of `indices`, which is the assumption that cost 03_task1_midas.py a dedicated
    # check. transform_batch is a list because the implementation iterates it, and a bare
    # string would be iterated character by character.
    ro_idx = np.flatnonzero(rna_only)
    _, prot_hat = model.get_normalized_expression(
        indices=ro_idx, transform_batch=["Full"], n_samples=1, return_mean=True,
        return_numpy=False, batch_size=args.batch_size)
    if not isinstance(prot_hat, pd.DataFrame):
        raise SystemExit("expected a DataFrame from get_normalized_expression; got "
                         f"{type(prot_hat).__name__}. Row identity is then unverifiable.")
    got_ids = list(map(str, prot_hat.index))
    want_ids = [ids[i] for i in ro_idx]
    if got_ids != want_ids:
        # Not fatal: reindex to the order this script expects, having checked the sets match.
        if set(got_ids) != set(want_ids):
            raise SystemExit("returned cells are not the requested RNA-only cells")
        prot_hat = prot_hat.loc[want_ids]
        print("note: reordered the returned rows to the requested order")
    if list(map(str, prot_hat.columns)) != prot_names:
        raise SystemExit("protein column order differs from the measured panel")

    # totalVI returns a normalised rate, not counts, and the gate's CLR is
    # log1p(counts) - mean. A per-cell multiplicative factor cancels exactly under
    # log, but only approximately under log1p, so the rates are first put on the
    # measured library scale: each predicted cell is scaled to the median protein
    # library size of the measured (Full) cells. --no-rescale keeps the raw rate,
    # for the comparison.
    vals = prot_hat.to_numpy(dtype=np.float32)
    lib_target = float(np.median(prot_counts[~rna_only].sum(axis=1)))
    if not args.no_rescale:
        s = vals.sum(axis=1, keepdims=True)
        vals = np.divide(vals, np.where(s > 0, s, 1.0)) * lib_target
    pred_clr = clr(vals)
    align = {"n_rna_only": int(len(ro_idx)), "lib_target": lib_target,
             "rescaled": not args.no_rescale}
    if args.probe:
        # If the zeroed panel was fitted as a real zero instead of masked, the hidden
        # cells come back at the floor and the whole run is void. Training knockouts in
        # the same batch are the control for that: they are hidden too, so a gap between
        # the two would mean something other than masking is at work.
        h = hidden[ro_idx]
        align["pred_mean_hidden"] = float(prot_hat.to_numpy()[h].mean())
        align["pred_mean_trainko_in_batch"] = float(prot_hat.to_numpy()[~h].mean())
        align["measured_mean_full_batch"] = float(prot_counts[~rna_only].mean())
        print("probe", json.dumps(align))
        if align["pred_mean_hidden"] <= 0.0:
            raise SystemExit("hidden cells decode to zero protein: the panel was fitted as a "
                             "real zero, not masked. Do not score this run.")

    # Pseudobulk in the gate's space: group = perturbation x condition, mean CLR.
    obs_ro = obs.iloc[ro_idx].reset_index(drop=True)
    o_tr, Mt = pseudobulk_sparse(pred_clr, obs_ro, gate.MIN_CELLS)

    # Second probe, and the one that decides whether a run is usable. Decoding above
    # zero is not enough: the adversarial classifier removes a signal rather than
    # flattening a profile, so the question is whether the *response* of the hidden
    # groups is suppressed relative to the training knockouts sharing their batch.
    # Both are hidden from the model, so a gap between them cannot be explained by the
    # hiding itself. Measured here as the ratio of predicted to measured delta
    # magnitude, per group, against the control of the same condition.
    if args.probe:
        o_true, Mtrue = pseudobulk_sparse(prot_true_clr[ro_idx], obs_ro, gate.MIN_CELLS)
        if not o_true[KEYS].equals(o_tr[KEYS]):
            raise SystemExit("predicted and measured pseudobulk rows are not aligned")
        med, counts = delta_ratio(o_tr, Mt, Mtrue, hidden_kos)
        align["delta_ratio_median"] = med
        align["delta_ratio_n"] = counts
        align["adversarial_classifier"] = adv
        print("probe (response): predicted/measured delta magnitude, median per group",
              json.dumps({"median": med, "n": counts}))
        for line in probe_warnings(med, counts, args.cells_per_group,
                                   args.rna_only_frac, gate.MIN_CELLS):
            print(line)

    np.savez_compressed(out / "translated_pseudobulk.npz",
                        obs=o_tr.to_records(index=False), clr=Mt,
                        prots=np.array(prot_names), hidden=np.array(sorted(hidden_kos)))
    (out / "run.json").write_text(json.dumps(
        {"model": "totalVI", "scvi_version": scvi.__version__, "fold": args.fold,
         "hidden_knockouts": sorted(hidden_kos), "cells": int(len(obs)),
         "controls": int((obs.perturbation == "control").sum()),
         "rna_only_cells": int(rna_only.sum()), "n_hvg": int(rna.shape[1]),
         "n_adt": int(len(prot_names)), "epochs": args.epochs, "n_latent": args.n_latent,
         "batch_size": args.batch_size, "seed": args.seed, "smoke": args.smoke,
         "train_min": round(train_min, 1), "translated_groups": int(len(o_tr)),
         "probe": align}, indent=2))
    print(f"wrote {out}/translated_pseudobulk.npz  groups={len(o_tr)}")


if __name__ == "__main__":
    main()
