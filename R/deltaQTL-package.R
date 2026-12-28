#' deltaQTL: Donor Effects Linked via Two-stage Analysis
#'
#' Two-stage mapping of dynamic (context-dependent) eQTLs from single-cell
#' RNA-seq. Stage 1 fits per-donor negative-binomial regressions on a context
#' basis (glmGamPoi) and stores donor-level sufficient statistics; Stage 2
#' locks a between-donor covariance per gene by REML under the null, screens
#' cis variants by GLS, and assigns gene-level p-values by adaptive donor
#' permutation.
#'
#' Start with [run_delta()] (one machine) or [delta_setup()] followed by
#' [run_delta_parallel()] (mclapply or a SLURM job array).
#'
#' @keywords internal
#' @useDynLib deltaQTL, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importClassesFrom Matrix dgCMatrix
"_PACKAGE"
