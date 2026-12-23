# Results

Question: can the perturbation response be predicted in an **omic layer that was not measured for that perturbation**? Sections 1-3 cover the earlier donor-generalisation framing and the method surveys that led here; section 4 is the current task.

All evaluations use delta metrics on pseudobulk means and compare against `PerturbationMean` (the mean change of the other groups). Held-out data never enters preprocessing.

Metrics: `pearson_delta` (correlation of predicted vs true change, higher is better), `mse_top20` (error on the 20 most changed features, lower is better), and MMD / energy distance between predicted and true cells (lower is better).

## 1. Baselines on COVID vaccine data

See [results/LEADERBOARD.md](results/LEADERBOARD.md). On 6 donors the vaccine effect is small; no donor-aware baseline (ContextRidge, ContextKNN) clearly beats `PerturbationMean`.

## 2. MultiPert (Zhao et al. 2026)

- **Predictions do not depend on the input cell.** In `DualFusionAttention` the cross-attention gets a sequence of length 1, so the softmax weight is always 1 and the output is a function of the perturbation only; there is no residual path. Different cells with the same perturbation give identical outputs (`scripts/multipert/06_attention_check.py`). This matches the equations in the paper, so it is a design property, not a code bug.
- **COVID (LODO, RNA + protein):** predictions collapse to one profile per day; top-20 MSE is 3–4× `PerturbationMean` (table in the leaderboard). An independent pipeline (`scripts/multipert/04–05`) found the same collapse.
- **Variants on THP-1** (`scripts/multipert/07_variants.py`): residual / FiLM conditioning lets the cell reach the output; a group-level MMD + mean loss restores realistic cell spread (MMD 1.18 → 0.06). No variant beats `PerturbationMean` on that split, because test knockouts are also in training.
- **Unseen knockout** (`scripts/multipert/09_unseen_knockout.py`, leave-one-knockout-out, 9 knockouts): MultiPert does not beat "control + mean effect of the other knockouts".

| Model | RNA pearson_δ | RNA mse_top20 | Protein pearson_δ | Protein mse_top20 |
|---|---|---|---|---|
| LeaveOutMean | **0.688** | **0.243** | **0.460** | **0.004** |
| MultiPert, shipped embeddings | 0.564 | 0.272 | 0.448 | 0.067 |
| MultiPert, leakage-free GEARS embeddings | 0.583 | 0.265 | 0.387 | 0.099 |
| MultiPert FiLM + MMD/mean loss | 0.468 | 0.291 | 0.142 | 0.013 |

## 3. CellFlow (Klein et al. 2025) on synthetic multi-donor data

CellFlow is a flow-matching model that represents each donor by the mean of its control cells and starts each prediction from that donor's own controls. The paper evaluates fully unseen donors, but only on RNA. Here it runs on synthetic data with RNA, ATAC and protein measured in the same cells (`pertbench.make_synthetic`), in a joint PCA space (30 PCs, fit on training donors only).

- Scripts: `scripts/cellflow/01_synthetic_lodo.py` (one LODO run), `02_sweep.sh` (settings × seeds), `03_aggregate.py`.
- Output: `results/cellflow_sweep/aggregate.csv`.
- Settings:
  - Linear or nonlinear donor effect. With `donor_nonlinear=0.5`, donor sensitivity gets a quadratic term that is not linear in the control profile.
  - Large (8 donors, 30 perturbations) or small (6 donors, 3 perturbations, COVID-like).
- Training: 50k iterations, lr 5e-4, ~10 min per fold on CPU.

**RNA.** Top-20 MSE columns are the median over donor folds of the per-fold ratio CellFlow / baseline; below 1 means CellFlow is better.

| Setting | Seeds | pearson_δ PerturbationMean / ContextRidge / CellFlow | mse_top20 CellFlow ÷ PerturbationMean | mse_top20 CellFlow ÷ ContextRidge |
|---|---|---|---|---|
| Linear, 8 donors, 30 perts | 1 | 0.86 / **0.89** / 0.81 | **0.46** | 0.88 |
| Nonlinear, 8 donors, 30 perts | 3 | 0.74 / **0.79** / 0.70 | **0.61** | 1.11 |
| Linear, 6 donors, 3 perts | 3 | 0.83 / **0.85** / 0.74 | 1.00 | 1.04 |
| Nonlinear, 6 donors, 3 perts | 3 | 0.76 / **0.79** / 0.66 | 1.00 | 1.16 |

Findings:
1. **Overall delta correlation.** The ranking is ContextRidge > `PerturbationMean` > CellFlow in every setting and seed. CellFlow is noisy on features that change little.
2. **Most-changed features.** CellFlow roughly halves the error of `PerturbationMean` only when there are many perturbations. In the small setting there is no gain.
3. **Against ContextRidge.** CellFlow is on par with ContextRidge per fold, with median ratios 0.9–1.2. Its mean-level advantage in single runs comes from large gains on a few outlier donors.
4. **Nonlinear donor effects** do not shift the comparison towards CellFlow.
5. **ATAC and protein.** In the small nonlinear setting, CellFlow has the best ATAC and protein delta correlation (0.66 and 0.64, against 0.63 and 0.59 for ContextRidge). In the large nonlinear setting, ContextRidge is better on protein.
6. **Cell distributions.** CellFlow is the only model here that predicts them (energy distance 1.5 vs 4.2 for NoChange in the small nonlinear setting, seed 0).

Takeaway:
- On data the size of the COVID set, CellFlow should not be expected to beat a donor-aware linear baseline on mean profiles. ContextRidge has to be reported next to it.
- CellFlow is still the most suitable base model for this project: it is the only one that is donor-aware and predicts cell distributions.

## 4. MIDAS (He et al. 2024) on the COVID data

Mosaic integration of CITE-seq (RNA + ADT) and ASAP-seq (ATAC + ADT), where the two assays measure different cells of the same samples and share a 166-protein panel. The MIDAS batch is the assay; donor and day are never given as batch. Scripts: `scripts/midas/`.

**Integration works.** On the donor-A fold the shared latent aligns the two assays (90.3% of CITE cells have an ASAP cell among their neighbours, against 50% expected) and keeps cell type (84.6% label agreement, chance 21.9%) without encoding the day (27.4%, chance 25.2%).

**Translation keeps the profile but loses the change.** Predicting ADT from RNA gives a raw correlation of 0.989, but the correlation of the predicted *change* with the true change is 0.504; for ATAC it is 0.926 raw and 0.012 on the change. A model can reproduce the profile almost perfectly and still carry none of the perturbation effect. This is the observation the delta-consistency loss is meant to address.

**Hidden-ADT test** (`scripts/midas/hidden_adt_test.py`): the ADT of 34 of 103 donor x day x cell-type groups is hidden, MIDAS is trained on the rest and asked to predict it. Vaccination groups of two donors are held out.

Scored on the 24 of those groups for which every model produced a value, so that the comparison is like for like:

| Model | pearson_delta | mse_top20 |
|---|---|---|
| MIDAS | **0.30** | 0.526 |
| MIDAS, train-time hiding | 0.13 | **0.230** |
| Ridge, RNA delta to ADT delta | 0.01 | 0.255 |
| OtherMean | -0.10 | 0.311 |
| NoChange | not defined | 0.242 |

`NoChange` has no delta correlation because the change it predicts is identically zero.

MIDAS is the only model that carries the direction of the change (0.30 against ~0 for every baseline). On magnitude no model beats `NoChange`. The train-time-hiding row looks better on the mean, but per group it wins in only 10 of the 24, with a median difference of +0.003 and a paired Wilcoxon p of 0.90; Ridge is likewise indistinguishable (8 of 24, p = 0.36), while MIDAS and OtherMean are significantly worse (both p < 0.001). The vaccination effect in this dataset is small, so the decisive test has to be run on data with a stronger effect.

**Latent baselines** on the same fold confirm the ceiling: a latent-space shift reaches pearson_delta 0.088 on RNA, 0.044 on ATAC and -0.041 on ADT.

## 5. Task 1 gate on Frangieh: how much of the protein response is linear in the measured RNA response?

The COVID vaccination effect is too small to decide anything, so the gate was run on Frangieh (`scripts/frangieh/01_task1_gate.py`, 702 groups of knockout x condition with at least 30 cells, 20 proteins).

Protocol. A knockout's protein is hidden in **all three** conditions at once and the folds are grouped by knockout, so `PerturbationMean` is undefined by construction: nothing in training measures that knockout's protein response. RNA stays measured, which is what Task 1 means, so the reference is a ridge from the group's **measured** RNA delta to its protein delta. (`pertbench.models.CrossModal` maps a *predicted* RNA delta instead and belongs to Task 2.) Pseudobulk is taken over all 23,712 genes once; PCA size and ridge alpha are chosen per fold by inner cross-validation grouped by knockout, on training groups only. 5 folds x 3 fold partitions, averaged per group before the paired test.

Groups are split in advance by effect size, because only about 7% of them have a pronounced protein effect and an all-groups average would therefore measure mostly noise. A group counts as strong if any protein moves more than 5 standard errors from its condition's control; strong groups are then split by whether the knocked-out gene has its own protein in the panel, through an explicit alias map (CD119 is IFNGR1, CD117 is KIT, CD202b is TEK; name matching would miss most of them).

**Ceiling.** Each group's cells are split in half; every model is scored against half B, and the ceiling is what half A of the group's own cells achieves on it. This is the limit set by measurement noise, and without it the table cannot say whether ridge leaves room.

| Stratum | n | NoChange mse | OtherMean mse | Ridge mse | Ceiling mse | Ridge pearson_delta | Ridge better than NoChange | Wilcoxon p | Ridge share of reachable gain |
|---|---|---|---|---|---|---|---|---|---|
| own protein | 19 | 0.0446 | 0.0447 | 0.0391 | 0.0033 | 0.238 | 14/19 | 0.006 | **0.13** |
| pathway | 30 | 0.0383 | 0.0383 | 0.0191 | 0.0051 | 0.534 | 26/30 | <0.001 | **0.58** |
| weak | 641 | 0.0053 | 0.0050 | 0.0041 | 0.0079 | 0.421 | 491/641 | <0.001 | n/a |

Findings:

1. **Pathway effects are substantially, but not mostly, linear in RNA.** On the 30 pathway groups ridge halves the error of `NoChange` and reaches delta correlation 0.53, against 0.07 for `OtherMean`. It takes 58% of the gain the split-half ceiling shows to be reachable, so roughly 40% of the recoverable signal is left. Against the rule fixed before the run (no-go at 70%, go at 40%) this is **unclear**: there is headroom, but a linear map on measured RNA is already a serious reference.
2. **Own-protein effects are the opposite case, and the more interesting one.** These are the largest and most obvious effects in the data, yet ridge takes only 13% of the reachable gain. A single global linear map cannot express "whichever gene is knocked out, that gene's own protein falls", because the protein concerned differs per knockout. This is a structural limit of the reference rather than a weak signal, and it is the kind of gap a perturbation-aware model is built to close. Against the rule this stratum is a **go**.
3. **`OtherMean` is worthless on strong groups** in both strata (p = 0.76 and 1.00, i.e. indistinguishable from predicting no change), which is expected: the mean response of other knockouts carries nothing about this one.
4. **The weak stratum should not be read as a result.** Its ceiling is *worse* than `NoChange` (0.0079 against 0.0053): half a group's cells are noisier than the real effect, so there is no reachable gain to divide by. It is reported for completeness only, and it is also why the all-groups average would have been misleading.

Caveats: one dataset, one modality pair (RNA to protein), and the strong strata are small (19 and 30 groups). MIDAS translation is not in this table yet; on COVID it was the only method carrying the direction of the change, so it has to be added before the gate is read as final. The decision the rule feeds into belongs to the team and the advisor.

## Limitations

- Synthetic data only for CellFlow; the three modalities are measured in the same cells there. In the real data (CITE-seq vs ASAP-seq) they are not. The next step is to replace the PCA space with a multimodal integration latent (MultiVI / MIDAS, with assay, not donor, as batch).
- Hyperparameters were chosen on one fold of one setting, except in the Frangieh gate, where they are chosen per fold by inner cross-validation.
- The Frangieh gate covers the linear references only; MIDAS is not in it yet.
