# MIDAS timing on Frangieh

Measured with `scripts/frangieh/02_midas_timing.py` before committing to the Task 1
run, on the 14-thread laptop CPU, 4000 HVGs, 20 ADT, batch size 256, two MIDAS
batches (Full and RNAonly).

| cells | sampling cap `n_max` | draws per epoch | s / epoch |
|---|---|---|---|
| 21,734 | 10,000 | 20,000 | 21.1 |
| 67,642 | 10,000 | 20,000 | 19.4 |
| 149,799 | 10,000 | 20,000 | 21.1 |
| 149,799 | 50,000 | 100,000 | 102.3 |

**An scmidas epoch is not a pass over the data.** `MultiBatchSampler` draws at most
`n_max` samples from each sub-dataset per epoch, and `n_max` defaults to 10,000
(`scmidas/config.py`), so with two batches an epoch is 20,000 draws whatever the
dataset size. That is why the first three rows are flat, and the fourth confirms
it: raising the cap five-fold multiplies the epoch cost by 4.85.

The consequence matters more than the cost. The COVID pilot's 200 epochs on about
30,000 cells is roughly 133 passes per cell. Running Frangieh's 150,000 cells for
200 epochs at the default cap would be 27 passes per cell, five times less
training, and any comparison with the pilot would be reading undertraining as a
property of the data.

Planning figures, at matched per-cell exposure (~133 passes):

| setting | epochs | hours per run | 3 seeds |
|---|---|---|---|
| 300 cells/group (149,799 cells), `n_max` 50,000 | 200 | 5.7 | ~17 h |
| 100 cells/group (67,642 cells), `n_max` 50,000 | 90 | 2.6 | ~8 h |

Cost tracks total sample draws, about 21 s per 20,000 draws, so trading cells per
group against epochs is close to cost-neutral; what must not be traded away is the
exposure itself.
