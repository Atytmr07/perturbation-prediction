# MIDAS on the COVID vaccine data

Mosaic integration of CITE-seq (RNA + ADT) and ASAP-seq (ATAC + ADT) with MIDAS
(He et al. 2024, `scmidas` 0.3.0). The MIDAS batch is the assay. Donor and day
are never given as batch.

## Environment

```bash
py -3.13 -m venv .venv-midas
.venv-midas/Scripts/python -m pip install "torch>=2.5,<2.11" --index-url https://download.pytorch.org/whl/cpu
.venv-midas/Scripts/python -m pip install scmidas==0.3.0
```

On the RTX 5070 machine, install torch from the cu128 index instead. scmidas pins torch to <2.11.

## Steps

1. `prepare_mudata.py`: builds the MuData.
   - Uses raw counts. Drops the 9 isotype controls, which leaves 166 ADT.
   - Selects 4000 HVGs and the top-N peaks on chr1–22, split by chromosome.
   - Leakage control with `--test-donor D`:
     - Features are chosen from the training donors only.
     - Only D's Day0 cells are used for training.
     - D's Day2/11/28 cells go to `*_heldout.h5mu`.
2. `train_midas.py`: trains on CPU or GPU. Exports:
   - the latent (`c` biological, 32 dims; `u` technical, 2 dims)
   - the translations (`rna_to_atac`, `rna_to_adt`, ...)
3. `evaluate_midas.py`: runs the sanity checks.
   - Probes: which of assay, donor, day and cell type `c` encodes.
   - Cross-assay kNN agreement.
   - RNA→ATAC and RNA→ADT translation, raw and delta.
4. `latent_baselines.py`: compares NoChange, PerturbationMean and LatentShift on held-out donor D.
   - LatentShift is the mean c-shift of the training donors, decoded by MIDAS.
   - Reported per modality: delta Pearson and mse_top20.

## Pilot settings (CPU, 13 Nov 2026)

- 300 cells per donor × day × assay.
- 30k peaks.
- MIDAS has 18.2M parameters.
- About 30 s per epoch on the 14-thread laptop CPU.
