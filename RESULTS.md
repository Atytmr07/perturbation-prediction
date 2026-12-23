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

## 5. Task 1 gate on Frangieh: how much of the protein response is recoverable from the measured RNA response?

The COVID vaccination effect is too small to decide anything, so the gate was run on Frangieh (`scripts/frangieh/01_task1_gate.py`, 702 groups of knockout x condition with at least 30 cells, 20 proteins).

Protocol. A knockout's protein is hidden in **all three** conditions at once and the folds are grouped by knockout, so `PerturbationMean` is undefined by construction: nothing in training measures that knockout's protein response. RNA stays measured, which is what Task 1 means, so the reference is a ridge from the group's **measured** RNA delta to its protein delta. (`pertbench.models.CrossModal` maps a *predicted* RNA delta instead and belongs to Task 2.) Pseudobulk is taken over all 23,712 genes once; PCA size and ridge alpha are chosen per fold by inner cross-validation grouped by knockout, on training groups only, with the inner loss restricted to training groups that show an effect. 5 folds x 3 fold partitions.

**The unit of inference is the knockout, not the group.** A knockout's three conditions are not independent samples, so results are averaged over them and the paired test runs over knockouts. This matters: the two strong strata hold 19 and 30 groups but only 7 and 14 knockouts.

Groups are split in advance by effect size, because only about 7% have a pronounced protein effect and an all-groups average would measure mostly noise. A group is strong if any protein moves more than 5 standard errors from its condition's control; strong groups are then split by whether the knocked-out gene has its own protein in the panel, through an explicit alias map (CD119 is IFNGR1, CD117 is KIT, CD202b is TEK; name matching would miss most of them).

**Split-half reference.** Each group's cells are split in half; every model is scored against half B, and `SplitHalf` predicts it from half A of the same group's cells. It indicates how much of a response is reproducible at all. It is *not* a strict ceiling: both halves are noisy, which is why a model that smooths over groups beats it in the weak stratum.

Two references exist only for knockouts whose own protein is in the panel. `TargetGene` scales that gene's own measured RNA delta; `OwnProteinMean` ignores RNA entirely and predicts the average own-protein drop seen in training.

| Stratum | knockouts (groups) | Model | mse | pearson_delta | better than NoChange | Wilcoxon p | share of reachable gain |
|---|---|---|---|---|---|---|---|
| own protein | 7 (19) | NoChange | 0.0407 | – | – | – | – |
| | | OtherMean | 0.0408 | 0.08 | 4/7 | 0.58 | – |
| | | Ridge | 0.0358 | 0.23 | 6/7 | 0.16 | 0.13 |
| | | TargetGene | 0.0456 | 0.85 | 6/7 | 0.30 | <0 |
| | | **OwnProteinMean** | **0.0111** | **0.92** | 6/7 | **0.047** | **0.79** |
| | | SplitHalf | 0.0033 | 0.89 | 7/7 | 0.016 | – |
| pathway | 14 (30) | NoChange | 0.0363 | – | – | – | – |
| | | OtherMean | 0.0361 | 0.12 | 9/14 | 0.27 | – |
| | | **Ridge** | **0.0148** | **0.62** | 12/14 | **0.0006** | **0.69** |
| | | SplitHalf | 0.0051 | 0.84 | 13/14 | 0.0002 | – |

Findings:

1. **Pathway effects are largely linear in the measured RNA.** Ridge cuts `NoChange`'s error by 60% and reaches delta correlation 0.62, against 0.12 for `OtherMean`, and it wins in 12 of 14 knockouts (p = 0.0006). It takes 69% of the gain the split-half reference shows to be reachable, which sits just under the 70% no-go line fixed before the run. Read against that rule the stratum is **unclear, at the boundary**: a linear map on measured RNA is already a strong reference here.
2. **The own-protein stratum gives no support for a learned model.** These are the largest effects in the data, and ridge does badly on them (13% of the reachable gain, and not significant over 7 knockouts, p = 0.16) because a single global linear map cannot express "whichever gene is knocked out, that gene's own protein falls". But that gap is not something a model needs to learn: `OwnProteinMean`, which ignores RNA and applies the average drop to the knocked-out gene's own protein, takes 79% of the reachable gain with delta correlation 0.92. A one-line rule closes the stratum. With 7 knockouts it is **unclear** by the rule's own size condition in any case.
3. **Scaling the target gene's RNA delta does not work.** `TargetGene` gets the direction right (delta correlation 0.85) but is worse than `NoChange` on error: knockdown at the RNA level and loss at the protein level are not proportional across genes.
4. **`OtherMean` is worthless on strong groups** in both strata (p = 0.58 and 0.27, indistinguishable from predicting no change), as expected: the mean response of other knockouts carries nothing about this one.
5. **The weak stratum should not be read as a result.** Its split-half reference is *worse* than `NoChange` (0.0082 against 0.0055), so there is no reachable gain to divide by. It is also why the all-groups average would have been misleading.

Tuning check: the inner cross-validation selects 160 or 320 components and the smallest alpha in the grid. Widening alpha from 0.01 down to 1e-4 left every number unchanged, so the reference is an essentially unregularised PCA regression and the grid edge is not binding. The component count is bounded by the number of training groups, not by the grid.

Caveats: one dataset, one modality pair (RNA to protein), and both strong strata are small (7 and 14 knockouts). MIDAS translation is **not** in this table; on COVID it was the only method that carried the direction of the change, so the gate is half built until it is added. The decision the rule feeds into belongs to the team and the advisor.

## Limitations

- Synthetic data only for CellFlow; the three modalities are measured in the same cells there. In the real data (CITE-seq vs ASAP-seq) they are not. The next step is to replace the PCA space with a multimodal integration latent (MultiVI / MIDAS, with assay, not donor, as batch).
- Hyperparameters were chosen on one fold of one setting, except in the Frangieh gate, where they are chosen per fold by inner cross-validation.
- The Frangieh gate covers the linear references only; MIDAS is not in it yet.
