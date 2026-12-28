# deltaQTL 0.99.0

* First package release, refactored from the OneK1K B-cell analysis scripts
  (`delta_nb.R`, `delta_nb_fast.R`/`.cpp`, `delta_io.R`, `delta_parallel.R`,
  `run_scan_block.R`). Results are identical to those scripts on identical
  inputs.
* Stage 1 runs on glmGamPoi only; overdispersion is the conditional estimator
  only (the pooled/global estimate survives solely as the pass-1 start).
* The null lock is the closed-form REML (C++); RTMB is no longer a dependency.
  The unlocked per-SNP refit reuses it on an augmented design.
* Default pipeline: null lock + adaptive donor permutation (1,000 -> 10,000).
* Every stage stores its output per gene block; stages are resumable and
  re-running one invalidates its downstream outputs.
* Gene blocks run via `mclapply` or a generated SLURM job array.
* Renamed: test `coord1` -> `static`; per-coordinate columns are named by
  coordinate (`beta_intercept`, `beta_pt_1`, ...).
* Removed: IRLS Stage 1 backend; pooled, per-donor and global dispersion
  schemes; scalar, low-rank and scalar-V Sigma structures; `delta_combine()`.
