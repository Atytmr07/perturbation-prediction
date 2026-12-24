"""Score the MIDAS folds in the gate's own table and merge them with the linear references.

Also scores any other model that writes the same translated_pseudobulk.npz: pass
--midas-dir and --model-name (05_task1_totalvi.py writes that format, so
`--midas-dir results/frangieh_task1_totalvi --model-name totalVI --tag totalvi`
scores it). The defaults are unchanged, so the MIDAS command line stays as it was.

Reads translated_pseudobulk.npz from each fold of 03_task1_midas.py, turns it into
the same rows the gate writes (one per group x model, metrics from
pertbench.metrics.condition_metrics), appends the linear references scored on the
same 3-fold split, and writes one per_group.csv. The table is then summarised by
the gate itself, so the go/no-go rule is read off the same code as before:

    .venv/Scripts/python scripts/frangieh/01_task1_gate.py --report --tag midas

Two variants per model, as fixed in 03_task1_midas.py (<M> is --model-name):
    <M>_tt    translated group minus translated control of the same condition.
              The gate entry: it cancels the model's own offset the way a measured
              delta cancels the control.
    <M>       translated group minus the *measured* control pseudobulk of the gate
              cache, which is built from every control cell, not the subsample.
"""

from __future__ import annotations

import argparse
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from pertbench.data import KEYS                       # noqa: E402
from pertbench.metrics import condition_metrics       # noqa: E402

_spec = importlib.util.spec_from_file_location("gate", Path(__file__).with_name("01_task1_gate.py"))
gate = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gate)

MIDAS_DIR = ROOT / "results" / "frangieh_task1_midas"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", default="0,1,2")
    ap.add_argument("--midas-dir", default=str(MIDAS_DIR))
    ap.add_argument("--ridge-csv", default=str(ROOT / "results" /
                                               "frangieh_task1_gate_midas3fold" / "per_group.csv"))
    ap.add_argument("--model-name", default="MIDAS",
                    help="name the two variants are reported under: <name> and <name>_tt")
    ap.add_argument("--tag", default="midas")
    args = ap.parse_args()

    z = np.load(gate.CACHE, allow_pickle=True)
    obs = pd.DataFrame(z["obs"])
    for c in KEYS:
        obs[c] = obs[c].astype(str)
    prots = list(map(str, z["prots"]))
    o, Dp = gate.deltas(obs, z["prot"])
    strong, stratum = gate.strata(o, Dp, prots, z["sd"])
    stratum_of = {k: s for k, s in zip(o[KEYS].itertuples(index=False, name=None), stratum)}

    # Truth: half B of the group's own cells, exactly as in the gate.
    ob, Dpb = gate.deltas(pd.DataFrame(z["obs_b"]).astype({c: str for c in KEYS}), z["prot_b"])
    truth_of = {k: Dpb[i] for i, k in enumerate(ob[KEYS].itertuples(index=False, name=None))}
    # Measured control pseudobulk per condition, from every control cell.
    ctrl_meas = {r.cell_type: z["prot"][i] for i, r in obs.iterrows() if r.perturbation == "control"}

    rows = []
    for f in [int(x) for x in args.folds.split(",")]:
        d = np.load(Path(args.midas_dir) / f"fold{f}" / "translated_pseudobulk.npz",
                    allow_pickle=True)
        if list(map(str, d["prots"])) != prots:
            raise SystemExit(f"fold {f}: protein order differs from the gate cache")
        to = pd.DataFrame(d["obs"])
        for c in KEYS:
            to[c] = to[c].astype(str)
        M = d["clr"]
        hidden = set(map(str, d["hidden"]))
        trans = {k: M[i] for i, k in enumerate(to[KEYS].itertuples(index=False, name=None))}
        ctrl_trans = {k[1]: v for k, v in trans.items() if k[0] == "control"}
        for key, v in trans.items():
            pert, cond, _ = key
            if pert not in hidden or key not in truth_of:
                continue              # only the held-out knockouts; truth needs both halves
            truth = truth_of[key]
            preds = {}
            if cond in ctrl_trans:
                preds[f"{args.model_name}_tt"] = v - ctrl_trans[cond]
            if cond in ctrl_meas:
                preds[args.model_name] = v - ctrl_meas[cond]
            for name, pv in preds.items():
                r = {"repeat": 0, "fold": f, "perturbation": pert, "condition": cond,
                     "stratum": stratum_of[key], "model": name, "n_pcs": np.nan, "alpha": np.nan}
                r.update(condition_metrics(pv, truth, np.zeros(len(truth)), top_k=gate.TOP_K))
                rows.append(r)
    mid = pd.DataFrame(rows)
    if mid.empty:
        raise SystemExit(f"no {args.model_name} rows: check that the folds cover held-out knockouts")

    ridge = pd.read_csv(args.ridge_csv)
    both = pd.concat([ridge, mid], ignore_index=True)
    # Keep only groups that every core model covers. A group MIDAS lost (too few cells
    # after the subsample to pseudobulk) must not stay in the table for the linear
    # references alone, or the comparison is between different group sets. TargetGene
    # and OwnProteinMean are deliberately excluded from the requirement: they exist
    # only for knockouts whose own protein is in the panel.
    core = ["NoChange", "OtherMean", "Ridge", "SplitHalf",
            args.model_name, f"{args.model_name}_tt"]
    cov = both[both.model.isin(core)].groupby(["perturbation", "condition"])["model"].nunique()
    keep = set(cov[cov == len(core)].index)
    both = both[[tuple(x) in keep for x in
                 both[["perturbation", "condition"]].itertuples(index=False, name=None)]]
    out = Path(str(gate.OUT) + f"_{args.tag}")
    out.mkdir(parents=True, exist_ok=True)
    both.to_csv(out / "per_group.csv", index=False)
    n_all = ridge[["perturbation", "condition"]].drop_duplicates().shape[0]
    print(f"{len(keep)} of {n_all} groups covered by all {len(core)} core models")
    print(both.groupby(["stratum", "model"]).size().to_string())
    print(f"\nwrote {out / 'per_group.csv'}\n"
          f"summarise with: .venv/Scripts/python scripts/frangieh/01_task1_gate.py "
          f"--report --tag {args.tag}")


if __name__ == "__main__":
    main()
