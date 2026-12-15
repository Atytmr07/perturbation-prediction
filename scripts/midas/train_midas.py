"""Train MIDAS on a MuData built by prepare_mudata.py and export latents + translations.

Outputs in --out-dir:
    model/            MIDAS.save() directory
    latent.pkl        per cell: batch, donor, day, celltype, c_0..c_31, u_0..u_1
    trans_<key>.npy   translated modality for each cell of the batch that has the input
    trans_index.json  {key: [cell ids in row order]}

Example:
    .venv-midas/Scripts/python scripts/midas/train_midas.py \
        --mudata data/midas/pilot_all.h5mu --epochs 200 --out-dir results/midas/pilot_all
"""
import argparse
import json
import time
from pathlib import Path

import lightning as L
import mudata as mu
import numpy as np
import pandas as pd
import torch
from scmidas.config import load_config
from scmidas.model import MIDAS

KEEP_TRANS = ["rna_to_atac", "rna_to_adt", "adt_rna_to_atac", "atac_to_rna", "adt_atac_to_rna", "atac_to_adt"]


def cell_ids(model, mdata, batch_id, batch_name):
    first = model.combs[batch_id][0]
    obs = mdata[first].obs
    return obs.index[obs["batch"].astype(str) == str(batch_name)].tolist()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mudata", required=True)
    p.add_argument("--epochs", type=int, default=200)
    p.add_argument("--batch-size", type=int, default=256)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--threads", type=int, default=12)
    p.add_argument("--out-dir", required=True)
    args = p.parse_args()

    torch.set_num_threads(args.threads)
    L.seed_everything(args.seed, verbose=False)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    mdata = mu.read_h5mu(args.mudata)
    atac_dims = [int(x) for x in mdata.uns["atac_dims"]]
    MIDAS.setup_mudata(mdata, batch_key="batch", dims_x={"atac": atac_dims})

    configs = dict(load_config())
    configs.update(num_workers=0, persistent_workers=False, pin_memory=False)
    model = MIDAS(mdata, configs=configs, batch_size=args.batch_size,
                  save_model_path=str(out / "ckpt"), n_save=10**9)

    t0 = time.time()
    model.train(max_epochs=args.epochs, accelerator="cpu", devices=1,
                enable_checkpointing=False, logger=False, enable_progress_bar=False)
    train_min = (time.time() - t0) / 60
    print(f"training done in {train_min:.1f} min")
    model.save(str(out / "model"), overwrite=True)

    pred = model.predict(joint_latent=True, translate=True, verbose=False)
    rows, trans_index = [], {}
    for bid, bname in enumerate(model.batch_names):
        ids = cell_ids(model, mdata, bid, bname)
        zc = pred[bname]["z_c"]["joint"]
        zu = pred[bname]["z_u"]["joint"]
        df = pd.DataFrame(zc, index=ids, columns=[f"c_{i}" for i in range(zc.shape[1])])
        for i in range(zu.shape[1]):
            df[f"u_{i}"] = zu[:, i]
        rows.append(df)
        for key, arr in pred[bname].get("x_trans", {}).items():
            if key in KEEP_TRANS:
                np.save(out / f"trans_{key}.npy", arr.astype(np.float32))
                trans_index[key] = ids
    lat = pd.concat(rows)
    meta = pd.concat([mdata[m].obs[["batch", "assay", "donor", "day", "celltype"]] for m in mdata.mod])
    meta = meta[~meta.index.duplicated()]
    lat = meta.loc[lat.index].join(lat)
    lat.to_pickle(out / "latent.pkl")
    (out / "trans_index.json").write_text(json.dumps(trans_index))
    feats = {m: mdata[m].var_names.tolist() for m in mdata.mod}
    (out / "features.json").write_text(json.dumps(feats))
    (out / "run.json").write_text(json.dumps({"epochs": args.epochs, "train_min": train_min,
                                               "seed": args.seed, "mudata": args.mudata}, indent=2))
    print("exported", lat.shape, list(trans_index))


if __name__ == "__main__":
    main()
