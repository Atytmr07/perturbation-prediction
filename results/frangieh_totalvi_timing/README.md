# totalVI timing on Frangieh

One epoch at the script's own defaults, so the figure is the real run's, not a
scaled-down one. Measured because two earlier estimates in this project were
wrong by 1.7x in each direction: epoch cost here is measured, never extrapolated.

- 892 s an epoch (14.9 min), 202,594 cells, 4092 RNA features, CPU only.
- 6.2 min on top for load, translation and pseudobulk, whatever the epoch count.
- 200 epochs is about 50 hours. 58 epochs matches MIDAS's exposure in cell
  visits (82,342 cells x 143 epochs = 11.8M; MIDAS's n_max exceeds its per-batch
  cell count, so its epochs are full passes), and costs about 14.5 hours.

The run also confirmed the response probe forms its comparison at 300 cells a
group: 396 training-knockout groups, against 0 at --smoke's 60.
