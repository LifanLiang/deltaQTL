# =============================================================================
# utils.R -- internal helpers shared by every stage
#
#   linear algebra     psd_project(), .safe_solve(), .row_outer(), .Xd_list()
#   nuisance layout    .keep_index(), .V_cube()
#   safety checks      .check_donor_align()
#   reproducibility    .seed_for(), .with_seed()
#   execution          .set_blas_threads(), .run_chunked()
#   storage            .stage_file(), .save_atomic(), .bind_rows_fill()
# =============================================================================


# -----------------------------------------------------------------------------
# linear algebra
# -----------------------------------------------------------------------------

#' Project a symmetric matrix onto the positive semi-definite cone
#'
#' Symmetrises `S` and clamps its eigenvalues at `eps`.
#'
#' @param S A square numeric matrix.
#' @param eps Eigenvalue floor.
#' @return A symmetric positive-definite matrix of the same dimension.
#' @examples
#' psd_project(matrix(c(1, 2, 2, 1), 2))
#' @export
psd_project <- function(S, eps = 1e-8) {
    S <- (S + t(S)) / 2
    e <- eigen(S, symmetric = TRUE)
    e$vectors %*% diag(pmax(e$values, eps), nrow(S)) %*% t(e$vectors)
}

# Cholesky inverse, falling back to solve(), NULL when singular.
.safe_solve <- function(A) {
    tryCatch(chol2inv(chol(A)), error = function(e) {
        tryCatch(solve(A), error = function(e2) NULL)
    })
}

# cells x p -> cells x p^2, row i = vec(xtil_i xtil_i'); column (j-1)*p + i
# holds x_i x_j, matching column-major vec().
.row_outer <- function(Xtil) {
    p <- ncol(Xtil)
    Xtil[, rep(seq_len(p), times = p), drop = FALSE] *
        Xtil[, rep(seq_len(p), each = p), drop = FALSE]
}

# Per-donor nuisance design X_d = t(kronecker(z_d, I_K1)[keep, ]).
# Used only by the R reference paths (delta_beta_vcov); the C++ kernels use
# the index vectors from .keep_index() instead.
.Xd_list <- function(Zmat, K1, keep) {
    lapply(seq_len(nrow(Zmat)), function(d)
        t(kronecker(matrix(Zmat[d, ], ncol = 1), diag(K1))[keep, , drop = FALSE]))
}


# -----------------------------------------------------------------------------
# nuisance layout
# -----------------------------------------------------------------------------

# keep -> (covariate, coordinate) index vectors.
# Row (j-1)*K1 + k of kronecker(z_d, I_K1) carries z_j in coordinate k, so kept
# parameter m corresponds to covariate cov_idx[m] and coordinate coord_idx[m].
.keep_index <- function(q, K1, keep = NULL) {
    full <- expand.grid(coord = seq_len(K1), cov = seq_len(q))  # coordinate-minor
    if (is.null(keep)) keep <- rep(TRUE, q * K1)
    if (length(keep) != q * K1)
        stop("keep must have length q * K1 = ", q * K1, ", got ", length(keep))
    list(cov_idx = as.integer(full$cov[keep]),
         coord_idx = as.integer(full$coord[keep]),
         nb = sum(keep))
}

.V_cube <- function(V_list) {
    K1 <- nrow(V_list[[1]])
    a <- array(unlist(V_list, use.names = FALSE),
               dim = c(K1, K1, length(V_list)))
    if (anyNA(a)) stop("V_list contains NA; subset to usable donors first.")
    a
}


# -----------------------------------------------------------------------------
# safety checks
# -----------------------------------------------------------------------------

# Verify donor alignment by NAME wherever names are available. Same donors in a
# different order is silent otherwise: every gene pairs the wrong covariates to
# the wrong donors, the nuisance design explains nothing, and the leftover
# variance lands in Sigma_slope as inflated tests.
.check_donor_align <- function(Theta_g, Zmat, Gmat = NULL, what = "Stage 2") {
    tn <- colnames(Theta_g); zn <- rownames(Zmat)
    if (!is.null(tn) && !is.null(zn) && !identical(tn, zn)) {
        same <- setequal(tn, zn)
        stop(what, ": donor order of Theta and Zmat disagree",
             if (same) " (same donors, different ORDER -- index by name)"
             else sprintf(" (%d only in Theta, %d only in Zmat)",
                          length(setdiff(tn, zn)), length(setdiff(zn, tn))),
             ".")
    }
    if (!is.null(Gmat) && !is.null(rownames(Gmat)) && !is.null(zn) &&
        !identical(rownames(Gmat), zn))
        stop(what, ": donor order of the genotype matrix and Zmat disagree.")
    invisible(TRUE)
}


# -----------------------------------------------------------------------------
# reproducibility
# -----------------------------------------------------------------------------

# Per-gene permutation seed derived from the gene ID, so a gene's permutations
# do not depend on which block it landed in or how many workers ran.
# Identical to seed_for() in the original run_scan_block.R when offset = 0.
.seed_for <- function(id, offset = 0L) {
    u <- utf8ToInt(id)
    s <- sum(as.numeric(u) * seq_along(u)) %% 2147483000
    as.integer((s + as.numeric(offset)) %% 2147483000)
}

# Evaluate `expr` under set.seed(seed) WITHOUT disturbing the caller's RNG
# stream: the global .Random.seed is restored on exit.
.with_seed <- function(seed, expr) {
    genv <- globalenv()
    had <- exists(".Random.seed", envir = genv, inherits = FALSE)
    old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
    on.exit({
        if (had) assign(".Random.seed", old, envir = genv)
        else if (exists(".Random.seed", envir = genv, inherits = FALSE))
            rm(".Random.seed", envir = genv)
    }, add = TRUE)
    set.seed(seed)
    expr
}


# -----------------------------------------------------------------------------
# execution
# -----------------------------------------------------------------------------

# Parallelism in deltaQTL is across genes or blocks; letting each worker also
# spawn BLAS threads oversubscribes the node.
.set_blas_threads <- function(n = 1L) {
    n <- as.character(as.integer(n))
    Sys.setenv(OMP_NUM_THREADS = n, OPENBLAS_NUM_THREADS = n,
               MKL_NUM_THREADS = n, VECLIB_MAXIMUM_THREADS = n)
    if (requireNamespace("RhpcBLASctl", quietly = TRUE))
        try(RhpcBLASctl::blas_set_num_threads(as.integer(n)), silent = TRUE)
    invisible(NULL)
}

# Run FUN over `items` in interleaved chunks, checkpointing each finished chunk
# to `partial_dir` (atomic rename), optionally across `cores` forked workers.
# A restart reuses finished chunks. FUN must return a list; errors inside FUN
# should already be caught and encoded by the caller.
.run_chunked <- function(items, FUN, cores = 1L, chunk_size = 5L,
                         partial_dir = NULL, progress_file = NULL,
                         label = function(r) "") {
    if (!length(items)) return(list())
    nchunk <- max(1L, ceiling(length(items) / chunk_size))
    # chunks hold POSITIONS into `items`, interleaved so that expensive genes
    # (long cis windows) are spread across chunks
    chunks <- split(seq_along(items), rep_len(seq_len(nchunk), length(items)))
    if (!is.null(partial_dir))
        dir.create(partial_dir, recursive = TRUE, showWarnings = FALSE)

    run_chunk <- function(ci) {
        .set_blas_threads(1L)
        pf <- if (!is.null(partial_dir))
            file.path(partial_dir, sprintf("chunk_%04d.rds", ci))
        if (!is.null(pf) && file.exists(pf)) return(readRDS(pf))
        out <- lapply(chunks[[ci]], function(pos) {
            t0 <- proc.time()[["elapsed"]]
            r <- FUN(items[[pos]])
            if (!is.null(progress_file))
                cat(sprintf("%s\tchunk %d\t%s\t%.1fs\n",
                            format(Sys.time(), "%H:%M:%S"), ci, label(r),
                            proc.time()[["elapsed"]] - t0),
                    file = progress_file, append = TRUE)
            r
        })
        if (!is.null(pf)) .save_atomic(out, pf)
        out
    }

    res <- if (cores > 1L && .Platform$OS.type != "windows") {
        parallel::mclapply(seq_along(chunks), run_chunk, mc.cores = cores,
                           mc.preschedule = FALSE)
    } else {
        lapply(seq_along(chunks), run_chunk)
    }
    bad <- vapply(res, function(x) inherits(x, "try-error") || !is.list(x),
                  logical(1))
    if (any(bad))
        stop(sum(bad), " chunk(s) failed: ",
             paste(utils::head(as.character(res[[which(bad)[1]]]), 1)))
    # restore the original item order
    out <- unlist(res, recursive = FALSE)
    out[order(unlist(chunks, use.names = FALSE))]
}


# -----------------------------------------------------------------------------
# storage
# -----------------------------------------------------------------------------

.STAGES <- c("stage1", "nulllock", "screen", "permute", "unlock")

# Canonical file for one stage of one block. The screen stage writes the
# sumstats pair (genes + snps); permute updates the sumstats gene table.
.stage_file <- function(outdir, stage, block, part = NULL) {
    b <- sprintf("block_%03d", as.integer(block))
    switch(stage,
        stage1   = file.path(outdir, "stage1",   paste0(b, ".rds")),
        nulllock = file.path(outdir, "nulllock", paste0(b, ".rds")),
        screen   = file.path(outdir, "sumstats",
                             paste0(b, "_", if (is.null(part)) "genes" else part,
                                    ".rds")),
        permute  = file.path(outdir, "permute",  paste0(b, ".rds")),
        unlock   = file.path(outdir, "unlock",   paste0(b, ".rds")),
        stop("unknown stage '", stage, "'"))
}

.stage_done <- function(outdir, stage, block) {
    if (stage == "screen")
        return(file.exists(.stage_file(outdir, "screen", block, "genes")) &&
               file.exists(.stage_file(outdir, "screen", block, "snps")))
    file.exists(.stage_file(outdir, stage, block))
}

# saveRDS to a temporary name, then rename, so a killed job never leaves a
# half-written file that a restart would mistake for finished output.
.save_atomic <- function(obj, f, compress = TRUE) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(f, ".tmp", Sys.getpid())
    saveRDS(obj, tmp, compress = compress)
    if (!file.rename(tmp, f)) {
        unlink(tmp)
        stop("could not move ", tmp, " to ", f)
    }
    invisible(f)
}

.write_tsv_atomic <- function(df, f) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    tmp <- paste0(f, ".tmp", Sys.getpid())
    utils::write.table(df, tmp, sep = "\t", quote = FALSE, row.names = FALSE,
                       na = "NA")
    file.rename(tmp, f)
    invisible(f)
}

# rbind data frames with differing columns, filling NA. Column order is the
# order of first appearance.
.bind_rows_fill <- function(lst) {
    lst <- Filter(function(d) !is.null(d) && nrow(d) > 0L, lst)
    if (!length(lst)) return(data.frame())
    cols <- unique(unlist(lapply(lst, names)))
    do.call(rbind, lapply(lst, function(d) {
        for (nm in setdiff(cols, names(d))) d[[nm]] <- NA
        d[, cols, drop = FALSE]
    }))
}

.msg <- function(verbose, ...) if (isTRUE(verbose)) message(...)
