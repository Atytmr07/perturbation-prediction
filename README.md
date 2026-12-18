# Predicting Single-Cell Perturbation Response with Multi-Omic Data Integration

Code and results for a graduation project (CS4001) at Antalya Bilim University,
Department of Computer Engineering.

- **Authors:** Emre Atay Tumer, Hasan Berk Berber, Alperen Cantay, Bengisu Atli
- **Supervisor:** Assoc. Prof. Hilal Kazan
- **Status:** first semester complete. The evaluation package and the baseline and integration experiments below are implemented; the proposed model is specified but not yet implemented.

Predicting single-cell perturbation response in **omic layers that were not measured for that perturbation**.

Laboratories measure RNA broadly and surface protein or chromatin accessibility only for a subset of conditions. Existing work does not cover this case: perturbation models operate on RNA alone, multi-omic perturbation models require every layer in the same cell, and integration methods impute unmeasured layers without modelling perturbation. The main task here is to hide the protein or ATAC measurements of whole perturbation groups and predict them, under a protocol in which the hidden groups never enter preprocessing.

The planned method extends MIDAS (He et al. 2024) with a basal-state / perturbation decomposition, a set-transformer module in the latent space, and a delta-consistency loss. Everything is scored with delta metrics against `PerturbationMean`, a ridge regression from RNA change to the hidden layer's change, and `NoChange`.

Results so far: [RESULTS.md](RESULTS.md) · COVID baseline table: [results/LEADERBOARD.md](results/LEADERBOARD.md)

## Layout

| Path | Content |
|---|---|
| `pertbench/` | Benchmark package: pseudobulk condition tables, splits (unseen donor / perturbation / cell type), delta metrics, baselines (`NoChange`, `PerturbationMean`, `Additive`, `ContextKNN`, `ContextRidge`, ...), synthetic multi-donor data |
| `scripts/covid/` | COVID vaccine data (Zhang et al. 2023, Zenodo 7555405): download, inspect and convert Seurat `.rds` without R, LODO baselines |
| `scripts/multipert/` | MultiPert: original run, rescoring, COVID LODO, attention check, variants, unseen-knockout test |
| `scripts/cellflow/` | CellFlow: LODO on synthetic data, seed / setting sweep, aggregation |
| `scripts/midas/` | MIDAS mosaic integration of the COVID data, cross-modal evaluation, latent baselines, hidden-ADT test |
| `scripts/run_benchmark.py`, `scripts/download_data.py` | pertbench on public perturbation datasets (scPerturb) |
| `results/` | Summary tables |
| `tests/` | pytest |

External code (`external/MultiPert`, `external/cellflow`) and data (`data/`) are not tracked.

## License

The code in this repository is released under the MIT License ([LICENSE](LICENSE)).
The datasets it analyses are published by their original authors under their own
terms; see the accession numbers in `scripts/` and in [RESULTS.md](RESULTS.md).

## Setup

```bash
python -m venv .venv
.venv/Scripts/python -m pip install -r requirements.txt
.venv/Scripts/python -m pip install git+https://github.com/cellgeni/py8rds.git   # read Seurat .rds files
.venv/Scripts/python -m pytest -q tests
```

CellFlow needs Python 3.11 and its own environment:

```bash
git clone https://github.com/theislab/cellflow external/cellflow
uv venv .venv-cellflow --python 3.11
uv pip install --python .venv-cellflow -e external/cellflow requests pytest
```

## Running

```bash
# pertbench baselines
.venv/Scripts/python scripts/run_benchmark.py --dataset synthetic

# COVID: download -> inspect -> convert -> LODO baselines
.venv/Scripts/python scripts/covid/01_download.py
.venv/Scripts/python scripts/covid/04_run_lodo.py --config scripts/covid/config_full.json --strict

# CellFlow LODO on synthetic data; the sweep takes [cores] [hours] and resumes where it stopped
.venv-cellflow/Scripts/python scripts/cellflow/01_synthetic_lodo.py --iterations 50000 --lr 5e-4
bash scripts/cellflow/02_sweep.sh 0 6
.venv-cellflow/Scripts/python scripts/cellflow/03_aggregate.py

# MIDAS: build the MuData, train, evaluate, then the hidden-ADT test
.venv-midas/Scripts/python scripts/midas/prepare_mudata.py
.venv-midas/Scripts/python scripts/midas/train_midas.py
.venv-midas/Scripts/python scripts/midas/evaluate_midas.py
.venv-midas/Scripts/python scripts/midas/hidden_adt_test.py
```

See [scripts/midas/README.md](scripts/midas/README.md) for the MIDAS environment.

Rule: held-out data never enters preprocessing. Feature selection, scaling and PCA are fit on the training part of each fold only. Integration methods are given the assay as batch, never the donor.
