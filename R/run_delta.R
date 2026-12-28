# =============================================================================
# run_delta.R -- the staged pipeline, one gene block at a time
#
#   delta_settings()    validated analysis settings (defaults = OneK1K B-cell run)
#   delta_setup()       shard counts by gene block, write config.rds
#   run_delta_block()   run stages for one block, storing every stage's output
#   run_delta()         single-machine convenience: setup + all blocks + collect
#   delta_read()        read any stored intermediate
#   delta_snp_fit()     full joint fit (with covariance) for one gene x variant
#
# RUN DIRECTORY (every stage writes its own output; nothing is held only in
# memory):
#   <outdir>/config.rds                       settings, covariates, annotation,
#                                             genotype spec
#   <outdir>/genes.rds                        gene -> block manifest
#   <outdir>/cell_meta.rds, shards/block_NNN.rds   cell-level input
#   <outdir>/stage1/block_NNN.rds             delta_fit: Theta, V, alpha, ok
#   <outdir>/nulllock/block_NNN.rds           per-gene locked Sigma (+ b, nll)
#   <outdir>/sumstats/block_NNN_snps.rds      nominal per-variant statistics
#   <outdir>/sumstats/block_NNN_genes.rds     gene table: lock summaries,
#                                             nominal lead variants, and
#                                             (after permute) permutation p
#   <outdir>/permute/block_NNN.rds            null min-p distributions
#   <outdir>/unlock/block_NNN.rds             unlocked refits (opt-in)
#   <outdir>/logs/, <outdir>/partial/         progress logs, chunk checkpoints
#
# Each stage is resumable: finished output is skipped unless overwrite = TRUE,
# and re-running a stage deletes that block's downstream outputs, which would
# otherwise be stale.
# =============================================================================


# =============================================================================
# SETTINGS
# =============================================================================

#' Analysis settings for a DELTA run
#'
#' Defaults are the settings of the OneK1K B-cell genome-wide scan: conditional
#' overdispersion with the log size factor as a fixed offset, diagonal Sigma,
#' cis window = gene body +/- 1 Mb, at least 50 usable donors, and adaptive
#' donor permutation (1,000 replicates, extended to 10,000 when fewer than 10
#' null min-p reach the observed dynamic-test min-p).
#'
#' @param sigma Sigma structure for the lock: `"diag"`, `"intercept"`,
#'   `"unstructured"`.
#' @param flank,anchor Cis window (see [cis_window()]).
#' @param min_cells,min_counts Stage 1 donor / donor-gene thresholds.
#' @param min_donors Genes with fewer usable donors are skipped.
#' @param min_maf Optional MAF filter applied within the usable donors.
#' @param free_depth,conditional_iter Stage 1 options (see [delta_stage1()]).
#' @param min_expressing,z_max Optional pruning of donor-gene fits (off).
#' @param adaptive,nperm_first,nperm_max,k_stop,adaptive_test Permutation
#'   scheme (see [delta_permute_adaptive()]).
#' @param resid_z Residualise genotypes on donor covariates before permuting.
#' @param seed Offset added to the per-gene seed (derived from the gene ID).
#' @param save_null Store the null min-p distributions.
#' @param unlock Run the unlocked refit stage by default.
#' @param unlock_p Genes with permutation p (beta-approximated, `unlock_test`)
#'   at or below this are refitted.
#' @param unlock_n_lead Variants per gene to refit.
#' @param unlock_test Test used to select genes and rank variants.
#' @param chunk_genes Genes per checkpoint chunk.
#' @param write_tsv Also write the gene table of each block as TSV.
#' @return An object of class `delta_settings`.
#' @export
delta_settings <- function(sigma = c("diag", "intercept", "unstructured"),
                           flank = 1e6, anchor = c("body", "tss"),
                           min_cells = 20L, min_counts = 5L, min_donors = 50L,
                           min_maf = NULL, free_depth = FALSE,
                           conditional_iter = 1L, min_expressing = 0L,
                           z_max = Inf, adaptive = TRUE, nperm_first = 1000L,
                           nperm_max = 10000L, k_stop = 10L,
                           adaptive_test = c("dyn", "joint", "static"),
                           resid_z = TRUE, seed = 0L, save_null = TRUE,
                           unlock = FALSE, unlock_p = 0.05, unlock_n_lead = 10L,
                           unlock_test = c("dyn", "joint", "static"),
                           chunk_genes = 5L, write_tsv = TRUE) {
    sigma <- match.arg(sigma); anchor <- match.arg(anchor)
    adaptive_test <- match.arg(adaptive_test)
    unlock_test <- match.arg(unlock_test)
    pos_int <- function(x, nm) {
        if (length(x) != 1L || !is.numeric(x) || !is.finite(x) || x < 1 ||
            x != round(x)) stop(nm, " must be a positive integer.")
        as.integer(x)
    }
    if (!is.numeric(flank) || flank < 0) stop("flank must be >= 0.")
    if (!is.null(min_maf) && (min_maf < 0 || min_maf >= 0.5))
        stop("min_maf must be in [0, 0.5).")
    s <- list(sigma = sigma, flank = flank, anchor = anchor,
              min_cells = pos_int(min_cells, "min_cells"),
              min_counts = as.integer(min_counts),
              min_donors = pos_int(min_donors, "min_donors"),
              min_maf = min_maf, free_depth = isTRUE(free_depth),
              conditional_iter = pos_int(conditional_iter, "conditional_iter"),
              min_expressing = as.integer(min_expressing), z_max = z_max,
              adaptive = isTRUE(adaptive),
              nperm_first = pos_int(nperm_first, "nperm_first"),
              nperm_max = pos_int(nperm_max, "nperm_max"),
              k_stop = pos_int(k_stop, "k_stop"),
              adaptive_test = adaptive_test, resid_z = isTRUE(resid_z),
              seed = as.integer(seed), save_null = isTRUE(save_null),
              unlock = isTRUE(unlock), unlock_p = unlock_p,
              unlock_n_lead = pos_int(unlock_n_lead, "unlock_n_lead"),
              unlock_test = unlock_test,
              chunk_genes = pos_int(chunk_genes, "chunk_genes"),
              write_tsv = isTRUE(write_tsv))
    if (s$adaptive && s$nperm_first > s$nperm_max)
        stop("nperm_first must be <= nperm_max when adaptive = TRUE.")
    structure(s, class = "delta_settings")
}

#' @export
print.delta_settings <- function(x, ...) {
    cat("<delta_settings>\n")
    v <- vapply(unclass(x), function(e)
        if (is.null(e)) "NULL" else paste(format(e), collapse = ","),
        character(1))
    for (nm in names(v)) cat(sprintf("  %-17s %s\n", nm, v[[nm]]))
    invisible(x)
}


# =============================================================================
# SETUP
# =============================================================================

#' Set up a DELTA run directory
#'
#' Validates the inputs, orders genes by chromosome and position, writes the
#' cell-level input as one sparse shard per gene block, and stores everything
#' a block needs (settings, donor covariate design, annotation, genotype
#' specification) in `<outdir>/config.rds`. Every later step, including SLURM
#' array tasks, reads its configuration from there.
#'
#' @param x A [delta_input()] covering all genes to test.
#' @param outdir Run directory.
#' @param genotype A PLINK prefix (may contain the literal `{chr}`, replaced by
#'   each gene's chromosome), a [delta_from_plink()] handle, or a
#'   [delta_genotype_matrix()].
#' @param covariates Donor x covariate data frame with donor IDs as rownames
#'   (see [delta_covariates()]), or a prebuilt `delta_covariates`.
#' @param ann Gene annotation with columns `gene_id`, `chr`, `start`, `end`
#'   (optionally `tss`, `strand`).
#' @param settings A [delta_settings()] object.
#' @param keep_interact Covariates allowed to interact with context (default:
#'   all).
#' @param freq_file PLINK `.frq` path or pattern (with `{chr}`); defaults to
#'   `<prefix>.frq`.
#' @param block_size Genes per block. A memory knob: Stage 1 materialises
#'   dense genes x cells matrices for one block at a time (roughly 2 GB for 500
#'   genes over 120k cells).
#' @param overwrite Replace an existing run directory's setup AND all stage
#'   outputs.
#' @return The run directory, invisibly.
#' @export
delta_setup <- function(x, outdir, genotype, covariates, ann,
                        settings = delta_settings(), keep_interact = NULL,
                        freq_file = NULL, block_size = 500L,
                        overwrite = FALSE) {
    stopifnot(inherits(x, "delta_input"), inherits(settings, "delta_settings"))
    cfg_file <- file.path(outdir, "config.rds")
    if (file.exists(cfg_file) && !overwrite)
        stop(outdir, " is already set up. Use overwrite = TRUE (which deletes ",
             "all stage outputs) or a new outdir.")
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    if (overwrite)
        unlink(file.path(outdir, c("stage1", "nulllock", "sumstats", "permute",
                                   "unlock", "partial", "logs", "shards",
                                   "slurm")),
               recursive = TRUE)

    # ---- annotation ----
    ann <- as.data.frame(ann, stringsAsFactors = FALSE)
    need <- c("gene_id", "chr", "start", "end")
    if (!all(need %in% names(ann)))
        stop("ann needs columns: ", paste(need, collapse = ", "))
    if (anyDuplicated(ann$gene_id)) stop("duplicate gene_id in ann.")
    ann$chr <- as.character(ann$chr)
    rownames(ann) <- ann$gene_id
    gene_ids <- rownames(x$counts)
    nmiss <- sum(!gene_ids %in% ann$gene_id)
    if (nmiss)
        message(nmiss, " gene(s) absent from ann; they will be reported with ",
                "status 'not_in_ann' and no screen.")
    ann <- ann[intersect(ann$gene_id, gene_ids), , drop = FALSE]

    # ---- covariates ----
    K1 <- x$K + 1L
    dcov <- if (inherits(covariates, "delta_covariates"))
        subset_donors(covariates, x$donors)
    else delta_covariates(covariates, donors = x$donors, K1 = K1,
                          keep_interact = keep_interact)
    if (dcov$K1 != K1)
        stop("covariates built for K1 = ", dcov$K1, ", data have K1 = ", K1, ".")
    if (!is.null(dcov$keep) && !all(dcov$keep) && settings$resid_z)
        message("note: keep_interact restricts interactions; the permutation ",
                "observed statistic is computed on residualised genotypes so ",
                "observed and null remain comparable.")

    # ---- genotype ----
    gspec <- .genotype_spec(genotype, freq_file)
    .check_genotype(gspec, x$donors, ann)

    # ---- shards ----
    .write_shards(x, outdir, block_size = block_size, ann = ann)

    cfg <- list(settings = settings, genotype = gspec, dcov = dcov, ann = ann,
                K = x$K, coord_names = c("intercept", colnames(x$context)),
                donors = x$donors, block_size = as.integer(block_size),
                version = as.character(utils::packageVersion("deltaQTL")),
                created = Sys.time())
    .save_atomic(cfg, cfg_file)
    man <- readRDS(file.path(outdir, "genes.rds"))
    message(sprintf("delta_setup: %d genes in %d block(s) of <= %d, %d donors, K = %d -> %s",
                    nrow(man), length(unique(man$block)), block_size,
                    length(x$donors), x$K, outdir))
    invisible(outdir)
}

.genotype_spec <- function(genotype, freq_file = NULL) {
    if (inherits(genotype, "delta_genotype_matrix"))
        return(list(type = "matrix", object = genotype))
    if (inherits(genotype, "delta_genotype_plink"))
        return(list(type = "plink", prefix = genotype$prefix,
                    freq_file = freq_file))
    if (is.character(genotype) && length(genotype) == 1L)
        return(list(type = "plink", prefix = genotype, freq_file = freq_file))
    stop("genotype must be a PLINK prefix, a delta_from_plink() handle, or a ",
         "delta_genotype_matrix().")
}

.check_genotype <- function(gspec, donors, ann) {
    if (gspec$type == "matrix") {
        miss <- setdiff(donors, gspec$object$donors)
        if (length(miss))
            stop(length(miss), " donor(s) have no genotype (e.g. ",
                 paste(utils::head(miss, 3), collapse = ", "), ").")
        chrs <- unique(gspec$object$snp_info$chr)
        if (nrow(ann) && !any(ann$chr %in% chrs))
            warning("no annotation chromosome matches a genotype chromosome ",
                    "(e.g. '", ann$chr[1], "' vs '", chrs[1], "').")
        return(invisible(TRUE))
    }
    # PLINK: check the .fam of one fileset; cheap and catches ID mismatches
    chr1 <- if (nrow(ann)) ann$chr[1] else "1"
    pref <- gsub("{chr}", chr1, gspec$prefix, fixed = TRUE)
    fam <- paste0(pref, ".fam")
    if (!file.exists(fam)) {
        warning("genotype fileset not found at ", pref, " (checked for chr ",
                chr1, "); genes on missing chromosomes will be reported with ",
                "status 'no_genotype_fileset'.")
        return(invisible(FALSE))
    }
    iid <- utils::read.table(fam, colClasses = "character")[[2]]
    miss <- setdiff(donors, iid)
    if (length(miss))
        stop(length(miss), " donor(s) absent from ", fam, " (e.g. ",
             paste(utils::head(miss, 3), collapse = ", "), ").")
    invisible(TRUE)
}

# genotype getter with a per-process cache. Create it INSIDE the worker: a
# BEDMatrix memory map is not carried safely across fork/serialisation.
.genotype_getter <- function(gspec) {
    if (gspec$type == "matrix") {
        obj <- gspec$object
        return(function(chr) obj)
    }
    cache <- new.env(parent = emptyenv())
    per_chr <- grepl("{chr}", gspec$prefix, fixed = TRUE)
    function(chr) {
        key <- if (per_chr) as.character(chr) else "_single"
        if (!exists(key, envir = cache, inherits = FALSE)) {
            pref <- gsub("{chr}", as.character(chr), gspec$prefix, fixed = TRUE)
            fq <- if (is.null(gspec$freq_file)) NULL
                  else gsub("{chr}", as.character(chr), gspec$freq_file,
                            fixed = TRUE)
            h <- tryCatch(delta_from_plink(pref, freq_file = fq, verbose = FALSE),
                          error = function(e) NULL)
            assign(key, h, envir = cache)
        }
        get(key, envir = cache, inherits = FALSE)
    }
}

# Shared cell metadata once plus one sparse count shard per gene block. Genes
# are ordered by chromosome and position so a block's cis windows normally come
# from one chromosome's genotype file.
.write_shards <- function(x, outdir, block_size = 500L, ann = NULL,
                          compress = "xz") {
    dir.create(file.path(outdir, "shards"), recursive = TRUE,
               showWarnings = FALSE)
    gene_ids <- rownames(x$counts)
    if (!is.null(ann) && nrow(ann)) {
        hit <- match(gene_ids, ann$gene_id)
        chr_lev <- unique(ann$chr)
        ord <- order(match(ann$chr[hit], chr_lev), ann$start[hit],
                     na.last = TRUE)
        gene_ids <- gene_ids[ord]
    }
    blk <- ceiling(seq_along(gene_ids) / block_size)
    saveRDS(list(cell_meta = x$cell_meta, context = x$context,
                 offset = x$offset, donor_col = x$donor_col,
                 cell_covar = x$cell_covar,
                 scale_cell_covar = x$scale_cell_covar, K = x$K,
                 cells = colnames(x$counts)),
            file.path(outdir, "cell_meta.rds"))
    saveRDS(data.frame(gene_id = gene_ids, block = blk,
                       stringsAsFactors = FALSE),
            file.path(outdir, "genes.rds"))
    for (b in sort(unique(blk))) {
        f <- file.path(outdir, "shards", sprintf("block_%03d.rds", b))
        saveRDS(x$counts[gene_ids[blk == b], , drop = FALSE], f,
                compress = compress)
    }
    invisible(outdir)
}

#' Rebuild the delta_input for one gene block
#'
#' @param outdir Run directory.
#' @param block Block number.
#' @param min_cells_per_donor Passed to [delta_input()].
#' @return A `delta_input` for the block's genes.
#' @export
delta_read_shard <- function(outdir, block, min_cells_per_donor = 20L) {
    cm <- readRDS(file.path(outdir, "cell_meta.rds"))
    Y <- readRDS(file.path(outdir, "shards", sprintf("block_%03d.rds", block)))
    stopifnot(identical(colnames(Y), cm$cells))
    suppressMessages(delta_input(
        counts = Y, cell_meta = cm$cell_meta, donor_col = cm$donor_col,
        context = cm$context, offset = cm$offset, cell_covar = cm$cell_covar,
        scale_cell_covar = isTRUE(cm$scale_cell_covar),
        min_cells_per_donor = min_cells_per_donor,
        check_integer = FALSE))     # checked when the shard was written
}

.load_config <- function(outdir) {
    f <- file.path(outdir, "config.rds")
    if (!file.exists(f)) stop("no config at ", f, ". Run delta_setup() first.")
    readRDS(f)
}

.blocks <- function(outdir) {
    gf <- file.path(outdir, "genes.rds")
    if (!file.exists(gf)) stop("no manifest at ", gf, ". Run delta_setup() first.")
    sort(unique(readRDS(gf)$block))
}


# =============================================================================
# ONE BLOCK
# =============================================================================

#' Run the DELTA stages for one gene block
#'
#' Stages, in order: `"stage1"` (per-donor NB fits), `"nulllock"` (Sigma per
#' gene), `"screen"` (nominal cis statistics), `"permute"` (adaptive gene-level
#' permutation p-values, added to the gene table), and the opt-in `"unlock"`.
#' Each stage reads the previous stage's stored output and writes its own, so
#' any stage can be re-run alone. Finished stages are skipped unless
#' `overwrite = TRUE`; re-running a stage deletes this block's downstream
#' outputs.
#'
#' @param block Block number (see `delta_status()`).
#' @param outdir Run directory created by [delta_setup()].
#' @param stages Stages to run; default all four core stages, plus `"unlock"`
#'   if `settings$unlock`.
#' @param cores Forked workers for the per-gene stages within this block
#'   (Stage 1 runs in one process). Bounded by memory, not core count.
#' @param overwrite Recompute stages that already have output.
#' @param verbose Progress messages.
#' @return A data frame with one row per stage: `status` (`done`, `skipped`,
#'   `error`), `elapsed_min`, `message`.
#' @export
run_delta_block <- function(block, outdir, stages = NULL, cores = 1L,
                            overwrite = FALSE, verbose = TRUE) {
    .set_blas_threads(1L)
    cfg <- .load_config(outdir)
    block <- as.integer(block)
    if (!block %in% .blocks(outdir))
        stop("block ", block, " does not exist in ", outdir)
    if (is.null(stages))
        stages <- c("stage1", "nulllock", "screen", "permute",
                    if (isTRUE(cfg$settings$unlock)) "unlock")
    bad <- setdiff(stages, .STAGES)
    if (length(bad)) stop("unknown stage(s): ", paste(bad, collapse = ", "))
    stages <- .STAGES[.STAGES %in% stages]

    runners <- list(stage1 = .run_stage1, nulllock = .run_nulllock,
                    screen = .run_screen, permute = .run_permute,
                    unlock = .run_unlock)
    upstream <- c(nulllock = "stage1", screen = "nulllock", permute = "screen",
                  unlock = "permute")
    rows <- list()
    for (st in stages) {
        t0 <- proc.time()[["elapsed"]]
        if (.stage_done(outdir, st, block) && !overwrite) {
            .msg(verbose, sprintf("block %d: %s already done, skipping", block, st))
            rows[[st]] <- data.frame(block = block, stage = st, status = "skipped",
                                     elapsed_min = 0, message = NA_character_)
            next
        }
        if (st != "stage1" && !.stage_done(outdir, upstream[[st]], block)) {
            rows[[st]] <- data.frame(block = block, stage = st, status = "error",
                                     elapsed_min = 0,
                                     message = paste0("requires stage '",
                                                      upstream[[st]], "'"))
            break
        }
        # stale downstream output always goes; this stage's own chunk
        # checkpoints are kept (resume) unless recomputing from scratch
        .invalidate_downstream(outdir, block, st, verbose,
                               keep_own_partial = !overwrite)
        .msg(verbose, sprintf("block %d: running %s", block, st))
        res <- tryCatch({
            runners[[st]](cfg, outdir, block, cores = cores, verbose = verbose)
            NA_character_
        }, error = function(e) conditionMessage(e))
        el <- (proc.time()[["elapsed"]] - t0) / 60
        rows[[st]] <- data.frame(block = block, stage = st,
                                 status = if (is.na(res)) "done" else "error",
                                 elapsed_min = el, message = res)
        if (!is.na(res)) {
            .msg(verbose, sprintf("block %d: %s FAILED: %s", block, st, res))
            break
        }
        .msg(verbose, sprintf("block %d: %s done in %.1f min", block, st, el))
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

# Delete this block's outputs from stage `st` onward, plus checkpoints.
.invalidate_downstream <- function(outdir, block, st, verbose = TRUE,
                                   keep_own_partial = FALSE) {
    i <- match(st, .STAGES)
    for (s in .STAGES[i:length(.STAGES)]) {
        fs <- if (s == "screen")
            c(.stage_file(outdir, "screen", block, "genes"),
              .stage_file(outdir, "screen", block, "snps"),
              sub("\\.rds$", ".tsv", .stage_file(outdir, "screen", block, "genes")))
        else .stage_file(outdir, s, block)
        if (s != st && any(file.exists(fs)))
            .msg(verbose, sprintf("block %d: removing stale %s output", block, s))
        unlink(fs)
        if (!(s == st && keep_own_partial))
            unlink(.partial_dir(outdir, block, s), recursive = TRUE)
    }
}

.partial_dir <- function(outdir, block, stage)
    file.path(outdir, "partial", sprintf("block_%03d_%s", as.integer(block), stage))

.log_file <- function(outdir, block, stage) {
    dir.create(file.path(outdir, "logs"), showWarnings = FALSE, recursive = TRUE)
    file.path(outdir, "logs", sprintf("block_%03d_%s.log", as.integer(block), stage))
}


# -----------------------------------------------------------------------------
# stage 1
# -----------------------------------------------------------------------------
.run_stage1 <- function(cfg, outdir, block, cores = 1L, verbose = TRUE) {
    s <- cfg$settings
    din <- delta_read_shard(outdir, block, min_cells_per_donor = s$min_cells)
    if (!identical(din$donors, cfg$donors))
        stop("donors in the shard differ from the setup donors.")
    fit <- delta_stage1(din, min_cells = s$min_cells, min_counts = s$min_counts,
                        free_depth = s$free_depth,
                        conditional_iter = s$conditional_iter, block = block,
                        verbose = verbose)
    if (s$min_expressing > 0L || is.finite(s$z_max))
        fit <- delta_prune_fit(fit, nz = delta_expressing(din),
                               min_expressing = s$min_expressing,
                               z_max = s$z_max, verbose = verbose)
    if (!identical(fit$donors, rownames(cfg$dcov$Zmat)))
        stop("Stage 1 donor order differs from the covariate design.")
    .save_atomic(fit, .stage_file(outdir, "stage1", block))
}


# -----------------------------------------------------------------------------
# null lock
# -----------------------------------------------------------------------------
.run_nulllock <- function(cfg, outdir, block, cores = 1L, verbose = TRUE) {
    s <- cfg$settings
    fit <- readRDS(.stage_file(outdir, "stage1", block))
    dcov <- cfg$dcov

    one <- function(g) {
        gid <- fit$gene_ids[g]
        sl <- delta_slice(fit, g)
        row <- data.frame(gene_id = gid, block = block,
                          n_donors = length(sl$donors), status = "ok",
                          message = NA_character_,
                          alpha = stats::median(fit$alpha[, g], na.rm = TRUE),
                          stringsAsFactors = FALSE)
        if (length(sl$donors) < s$min_donors) {
            row$status <- "skipped_min_donors"
            return(list(row = row, lock = NULL))
        }
        Zd <- dcov$Zmat[sl$donor_ids, , drop = FALSE]
        lk <- tryCatch(nulllock_reml(sl$Theta, sl$V, Zd, keep = dcov$keep,
                                     structure = s$sigma),
                       error = function(e) e)
        if (inherits(lk, "error")) {
            row$status <- "lock_error"; row$message <- conditionMessage(lk)
            return(list(row = row, lock = NULL))
        }
        row$conv <- lk$conv
        row$nll <- lk$nll
        ss <- sigma_summary(lk$Sigma, sl$V, fit$Mctx)
        for (nm in names(ss)) row[[nm]] <- unname(ss[nm])
        list(row = row, lock = list(Sigma = lk$Sigma, b = lk$b, conv = lk$conv,
                                    nll = lk$nll, structure = lk$structure,
                                    n_donors = length(sl$donors)))
    }
    res <- .run_chunked(seq_len(fit$G), one, cores = cores,
                        chunk_size = s$chunk_genes,
                        partial_dir = .partial_dir(outdir, block, "nulllock"),
                        progress_file = .log_file(outdir, block, "nulllock"),
                        label = function(r) paste(r$row$gene_id, r$row$status))
    genes <- .bind_rows_fill(lapply(res, `[[`, "row"))
    locks <- lapply(res, `[[`, "lock")
    names(locks) <- fit$gene_ids
    .save_atomic(list(block = block, genes = genes,
                      locks = Filter(Negate(is.null), locks),
                      structure = s$sigma, settings = s),
                 .stage_file(outdir, "nulllock", block))
    unlink(.partial_dir(outdir, block, "nulllock"), recursive = TRUE)
    .msg(verbose, sprintf("  nulllock: %s",
                          paste(names(table(genes$status)), table(genes$status),
                                sep = "=", collapse = ", ")))
}


# -----------------------------------------------------------------------------
# helpers shared by screen / permute / unlock: rebuild one gene's Stage 2 inputs
# -----------------------------------------------------------------------------
.gene_inputs <- function(gid, fit, lock, cfg, get_gt) {
    s <- cfg$settings
    if (!gid %in% rownames(cfg$ann))
        return(list(status = "not_in_ann"))
    w <- cis_window(cfg$ann[gid, ], flank = s$flank, anchor = s$anchor)
    gt <- get_gt(w$chr)
    if (is.null(gt))
        return(list(status = "no_genotype_fileset",
                    message = paste0("chr", w$chr)))
    sl <- delta_slice(fit, gid)
    if (length(sl$donors) != lock$n_donors)
        stop("usable donors for ", gid, " changed since the null lock.")
    Zd <- cfg$dcov$Zmat[sl$donor_ids, , drop = FALSE]
    Gd <- tryCatch(cis_dosage(gt, w$chr, w$start, w$end, donors = sl$donor_ids,
                              min_maf = s$min_maf),
                   error = function(e) e)
    if (inherits(Gd, "error"))
        return(list(status = "cis_error", message = conditionMessage(Gd)))
    if (is.null(Gd) || !ncol(Gd)) return(list(status = "no_cis_variants"))
    list(status = "ok", sl = sl, Zd = Zd, Gd = Gd, window = w,
         W = build_W_list(lock$Sigma, sl$V))
}


# -----------------------------------------------------------------------------
# screen: nominal statistics
# -----------------------------------------------------------------------------
.run_screen <- function(cfg, outdir, block, cores = 1L, verbose = TRUE) {
    s <- cfg$settings
    fit <- readRDS(.stage_file(outdir, "stage1", block))
    nl <- readRDS(.stage_file(outdir, "nulllock", block))
    genes <- nl$genes
    cn <- fit$coord_names
    todo <- which(genes$status == "ok")
    get_gt <- .genotype_getter(cfg$genotype)

    one <- function(i) {
        gid <- genes$gene_id[i]
        add <- list(gene_id = gid, status = "ok", message = NA_character_)
        gi <- tryCatch(.gene_inputs(gid, fit, nl$locks[[gid]], cfg, get_gt),
                       error = function(e) list(status = "cis_error",
                                                message = conditionMessage(e)))
        if (gi$status != "ok") {
            add$status <- gi$status
            if (!is.null(gi$message)) add$message <- gi$message
            return(list(add = as.data.frame(add, stringsAsFactors = FALSE),
                        snps = NULL))
        }
        sc <- tryCatch(delta_stage2(gi$sl$Theta, gi$W, gi$Zd, gi$Gd,
                                    keep = cfg$dcov$keep),
                       error = function(e) e)
        if (inherits(sc, "error")) {
            add$status <- "screen_error"; add$message <- conditionMessage(sc)
            return(list(add = as.data.frame(add, stringsAsFactors = FALSE),
                        snps = NULL))
        }
        Gd <- gi$Gd; si <- attr(Gd, "snp_info")
        add$chr <- as.character(gi$window$chr)
        add$window_start <- gi$window$start
        add$window_end <- gi$window$end
        add$n_snp <- ncol(Gd)
        pnom <- list(dyn = sc$pval_dyn, joint = sc$pval_joint,
                     static = sc$pval_context[1, ])
        for (tt in .TESTS) {
            ld <- which.min(pnom[[tt]])
            add[[paste0("lead_", tt)]] <- if (length(ld)) colnames(Gd)[ld]
                                          else NA_character_
            add[[paste0("min_p_", tt)]] <- if (length(ld)) pnom[[tt]][ld]
                                           else NA_real_
        }
        snp <- data.frame(gene_id = gid, variant_id = colnames(Gd),
                          chr = as.character(si$chr), pos = si$pos,
                          effect_allele = si$effect_allele,
                          other_allele = if (!is.null(si$other_allele))
                              si$other_allele else NA_character_,
                          af = colMeans(Gd) / 2,
                          n_donors = nrow(Gd), stringsAsFactors = FALSE)
        for (k in seq_along(cn)) {
            snp[[paste0("beta_", cn[k])]] <- sc$beta[k, ]
            snp[[paste0("se_", cn[k])]] <- sc$se[k, ]
            snp[[paste0("p_", cn[k])]] <- sc$pval_context[k, ]
        }
        snp$p_joint <- sc$pval_joint
        snp$p_dyn <- sc$pval_dyn
        list(add = as.data.frame(add, stringsAsFactors = FALSE), snps = snp)
    }
    res <- .run_chunked(todo, one, cores = cores, chunk_size = s$chunk_genes,
                        partial_dir = .partial_dir(outdir, block, "screen"),
                        progress_file = .log_file(outdir, block, "screen"),
                        label = function(r) paste(r$add$gene_id, r$add$status,
                                                  "snps", if (is.null(r$snps)) 0
                                                  else nrow(r$snps)))
    adds <- .bind_rows_fill(lapply(res, `[[`, "add"))
    genes <- .merge_gene_cols(genes, adds)
    snps <- .bind_rows_fill(lapply(res, `[[`, "snps"))
    .save_atomic(snps, .stage_file(outdir, "screen", block, "snps"))
    .save_gene_table(genes, outdir, block, s)
    unlink(.partial_dir(outdir, block, "screen"), recursive = TRUE)
    .msg(verbose, sprintf("  screen: %d gene(s) screened, %d variant tests",
                          sum(genes$status == "ok"), nrow(snps)))
}

# Merge per-gene additions into the gene table by gene_id. Columns in `adds`
# replace same-named columns (status/message are updated only for genes in
# `adds`).
.merge_gene_cols <- function(genes, adds) {
    if (!nrow(adds)) return(genes)
    idx <- match(adds$gene_id, genes$gene_id)
    for (nm in setdiff(names(adds), "gene_id")) {
        if (!nm %in% names(genes)) {
            genes[[nm]] <- if (is.character(adds[[nm]])) NA_character_
                           else NA_real_
        }
        genes[[nm]][idx] <- adds[[nm]]
    }
    genes
}

.save_gene_table <- function(genes, outdir, block, s) {
    f <- .stage_file(outdir, "screen", block, "genes")
    .save_atomic(genes, f)
    if (isTRUE(s$write_tsv)) .write_tsv_atomic(genes, sub("\\.rds$", ".tsv", f))
}


# -----------------------------------------------------------------------------
# permute: adaptive gene-level permutation p-values, added to the gene table
# -----------------------------------------------------------------------------
.run_permute <- function(cfg, outdir, block, cores = 1L, verbose = TRUE) {
    s <- cfg$settings
    fit <- readRDS(.stage_file(outdir, "stage1", block))
    nl <- readRDS(.stage_file(outdir, "nulllock", block))
    genes <- readRDS(.stage_file(outdir, "screen", block, "genes"))
    perm_cols <- grep("^(n_perm|p_perm_|beta_a_|beta_b_)", names(genes),
                      value = TRUE)
    genes[perm_cols] <- NULL
    todo <- which(genes$status == "ok" & !is.na(genes$n_snp))
    get_gt <- .genotype_getter(cfg$genotype)

    one <- function(i) {
        gid <- genes$gene_id[i]
        add <- list(gene_id = gid, status = "ok", message = NA_character_)
        gi <- tryCatch(.gene_inputs(gid, fit, nl$locks[[gid]], cfg, get_gt),
                       error = function(e) list(status = "cis_error",
                                                message = conditionMessage(e)))
        if (gi$status == "ok" && ncol(gi$Gd) != genes$n_snp[i])
            gi <- list(status = "permutation_error",
                       message = "cis variants changed since the screen")
        if (gi$status != "ok") {
            add$status <- if (gi$status == "permutation_error") gi$status
                          else paste0("permutation_", gi$status)
            add$message <- if (is.null(gi$message)) NA_character_ else gi$message
            return(list(add = as.data.frame(add, stringsAsFactors = FALSE),
                        null = NULL))
        }
        pa <- tryCatch(delta_permute_adaptive(
            gi$sl$Theta, gi$W, gi$Zd, gi$Gd, keep = cfg$dcov$keep,
            adaptive = s$adaptive, nperm_first = s$nperm_first,
            nperm_max = s$nperm_max, k_stop = s$k_stop,
            adaptive_test = s$adaptive_test, resid_z = s$resid_z,
            seed = .seed_for(gid, s$seed)), error = function(e) e)
        if (inherits(pa, "error")) {
            add$status <- "permutation_error"; add$message <- conditionMessage(pa)
            return(list(add = as.data.frame(add, stringsAsFactors = FALSE),
                        null = NULL))
        }
        add$n_perm <- pa$n_perm
        for (tt in .TESTS) {
            add[[paste0("p_perm_emp_", tt)]] <- unname(pa$p_emp[tt])
            add[[paste0("p_perm_beta_", tt)]] <- unname(pa$p_beta[tt])
            add[[paste0("beta_a_", tt)]] <- unname(pa$beta_shape["a", tt])
            add[[paste0("beta_b_", tt)]] <- unname(pa$beta_shape["b", tt])
        }
        list(add = as.data.frame(add, stringsAsFactors = FALSE),
             null = if (s$save_null) pa$null)
    }
    res <- .run_chunked(todo, one, cores = cores, chunk_size = s$chunk_genes,
                        partial_dir = .partial_dir(outdir, block, "permute"),
                        progress_file = .log_file(outdir, block, "permute"),
                        label = function(r) paste(r$add$gene_id, r$add$status,
                                                  "perm", r$add$n_perm))
    adds <- .bind_rows_fill(lapply(res, `[[`, "add"))
    null <- lapply(res, `[[`, "null")
    names(null) <- genes$gene_id[todo]
    # gene table first, permute file last: the permute file is the "done"
    # marker, so a crash in between re-runs the stage instead of leaving a
    # gene table without permutation columns
    genes <- .merge_gene_cols(genes, adds)
    .save_gene_table(genes, outdir, block, s)
    .save_atomic(list(block = block, perm = adds,
                      null = Filter(Negate(is.null), null), settings = s),
                 .stage_file(outdir, "permute", block))
    unlink(.partial_dir(outdir, block, "permute"), recursive = TRUE)
    .msg(verbose, sprintf("  permute: %d gene(s), median %s permutations",
                          sum(!is.na(adds$n_perm)),
                          format(stats::median(adds$n_perm, na.rm = TRUE))))
}


# -----------------------------------------------------------------------------
# unlock (opt-in): refit lead variants of candidate genes with Sigma unlocked
# -----------------------------------------------------------------------------
.run_unlock <- function(cfg, outdir, block, cores = 1L, verbose = TRUE) {
    s <- cfg$settings
    fit <- readRDS(.stage_file(outdir, "stage1", block))
    nl <- readRDS(.stage_file(outdir, "nulllock", block))
    genes <- readRDS(.stage_file(outdir, "screen", block, "genes"))
    snps <- readRDS(.stage_file(outdir, "screen", block, "snps"))
    pcol <- paste0("p_perm_beta_", s$unlock_test)
    cand <- if (pcol %in% names(genes))
        which(genes$status == "ok" & !is.na(genes[[pcol]]) &
                  genes[[pcol]] <= s$unlock_p) else integer(0)
    rank_col <- paste0("p_", if (s$unlock_test == "static")
        fit$coord_names[1] else s$unlock_test)
    get_gt <- .genotype_getter(cfg$genotype)

    one <- function(i) {
        gid <- genes$gene_id[i]
        gi <- tryCatch(.gene_inputs(gid, fit, nl$locks[[gid]], cfg, get_gt),
                       error = function(e) list(status = "cis_error"))
        if (gi$status != "ok")
            return(data.frame(gene_id = gid, unlock_status = gi$status,
                              stringsAsFactors = FALSE))
        ps <- snps[snps$gene_id == gid, , drop = FALSE]
        p_nom <- ps[[rank_col]][match(colnames(gi$Gd), ps$variant_id)]
        d <- delta_unlock_gene(gi$sl$Theta, gi$sl$V, gi$Zd, gi$Gd, p_nom,
                               keep = cfg$dcov$keep, n_lead = s$unlock_n_lead,
                               structure = s$sigma,
                               Sigma_lock = nl$locks[[gid]]$Sigma)
        if (nrow(d)) cbind(gene_id = gid, d, stringsAsFactors = FALSE) else NULL
    }
    res <- .run_chunked(cand, one, cores = cores, chunk_size = s$chunk_genes,
                        partial_dir = .partial_dir(outdir, block, "unlock"),
                        progress_file = .log_file(outdir, block, "unlock"),
                        label = function(r) if (is.null(r)) "" else r$gene_id[1])
    out <- .bind_rows_fill(res)
    .save_atomic(out, .stage_file(outdir, "unlock", block))
    unlink(.partial_dir(outdir, block, "unlock"), recursive = TRUE)
    .msg(verbose, sprintf("  unlock: %d candidate gene(s), %d variant refits",
                          length(cand), nrow(out)))
}


# =============================================================================
# SINGLE-MACHINE CONVENIENCE
# =============================================================================

#' Run DELTA end to end on one machine
#'
#' Sets up `outdir` (unless it already is), runs every block sequentially
#' (genes within a block on `cores` forked workers), and returns the collected
#' gene table. All intermediate results are stored in `outdir`; re-running
#' resumes where it stopped. For genome-wide runs use [run_delta_parallel()].
#'
#' @inheritParams delta_setup
#' @param cores Forked workers per block.
#' @param stages Stages to run (see [run_delta_block()]).
#' @param verbose Progress messages.
#' @return The gene table from [delta_collect()], invisibly with the per-block
#'   status as attribute `status`.
#' @examples
#' sim <- delta_simulate(n_donors = 40, n_genes = 4, n_snps = 15, seed = 1)
#' out <- file.path(tempdir(), "delta_example")
#' res <- run_delta(sim$input, outdir = out, genotype = sim$genotype,
#'                  covariates = sim$covariates, ann = sim$ann,
#'                  settings = delta_settings(min_donors = 20,
#'                                            nperm_first = 200,
#'                                            nperm_max = 1000),
#'                  overwrite = TRUE, verbose = FALSE)
#' res[, c("gene_id", "status", "min_p_dyn", "p_perm_beta_dyn")]
#' @export
run_delta <- function(x, outdir, genotype, covariates, ann,
                      settings = delta_settings(), keep_interact = NULL,
                      freq_file = NULL, block_size = 500L, cores = 1L,
                      stages = NULL, overwrite = FALSE, verbose = TRUE) {
    cfg_file <- file.path(outdir, "config.rds")
    if (!file.exists(cfg_file) || overwrite) {
        delta_setup(x, outdir, genotype = genotype, covariates = covariates,
                    ann = ann, settings = settings,
                    keep_interact = keep_interact, freq_file = freq_file,
                    block_size = block_size, overwrite = overwrite)
    } else {
        old <- readRDS(cfg_file)$settings
        if (!identical(unclass(old), unclass(settings)))
            stop(outdir, " was set up with different settings. Use ",
                 "overwrite = TRUE to start over, or a new outdir.")
        .msg(verbose, "resuming the run in ", outdir)
    }
    st <- do.call(rbind, lapply(.blocks(outdir), function(b)
        run_delta_block(b, outdir, stages = stages, cores = cores,
                        overwrite = FALSE, verbose = verbose)))
    if (any(st$status == "error")) {
        warning(sum(st$status == "error"), " stage(s) failed; see ",
                "attr(result, 'status').")
    }
    res <- tryCatch(delta_collect(outdir, verbose = verbose),
                    error = function(e) { warning(conditionMessage(e)); NULL })
    attr(res, "status") <- st
    invisible(res)
}


# =============================================================================
# READERS
# =============================================================================

#' Read a stored DELTA intermediate
#'
#' @param outdir Run directory.
#' @param what One of `"config"`, `"stage1"` (a `delta_fit`), `"nulllock"`
#'   (per-gene Sigma), `"genes"` (gene table), `"snps"` (nominal per-variant
#'   statistics), `"permute"` (null distributions), `"unlock"`.
#' @param block Block number (not needed for `"config"`).
#' @return The stored object.
#' @export
delta_read <- function(outdir, what = c("genes", "snps", "stage1", "nulllock",
                                        "permute", "unlock", "config"),
                       block = NULL) {
    what <- match.arg(what)
    if (what == "config") return(.load_config(outdir))
    if (is.null(block)) stop("block must be given.")
    f <- switch(what,
                genes = .stage_file(outdir, "screen", block, "genes"),
                snps = .stage_file(outdir, "screen", block, "snps"),
                .stage_file(outdir, what, block))
    if (!file.exists(f)) stop("no ", what, " output for block ", block, " (", f, ")")
    readRDS(f)
}

#' Full joint fit for one gene x variant from a stored run
#'
#' Rebuilds the Stage 2 inputs of one gene from the stored Stage 1 output and
#' locked Sigma, and refits one variant with its complete K1 x K1 covariance,
#' as needed by [delta_contrast()].
#'
#' @param outdir Run directory.
#' @param gene_id Gene.
#' @param variant_id Variant in the gene's cis window.
#' @param robust Sandwich covariance (recommended for contrasts under the
#'   default diagonal Sigma).
#' @param unlock Use the unlocked (per-SNP REML) Sigma instead of the lock.
#' @return A list as [delta_beta_vcov()], plus `gene_id`, `variant_id`,
#'   `Sigma`.
#' @export
delta_snp_fit <- function(outdir, gene_id, variant_id, robust = FALSE,
                          unlock = FALSE) {
    cfg <- .load_config(outdir)
    man <- readRDS(file.path(outdir, "genes.rds"))
    b <- man$block[match(gene_id, man$gene_id)]
    if (is.na(b)) stop("gene ", gene_id, " is not in this run.")
    fit <- readRDS(.stage_file(outdir, "stage1", b))
    nl <- readRDS(.stage_file(outdir, "nulllock", b))
    lock <- nl$locks[[gene_id]]
    if (is.null(lock)) stop("gene ", gene_id, " has no null lock.")
    gi <- .gene_inputs(gene_id, fit, lock, cfg, .genotype_getter(cfg$genotype))
    if (gi$status != "ok") stop("cannot rebuild inputs: ", gi$status)
    s <- match(variant_id, colnames(gi$Gd))
    if (is.na(s)) stop("variant ", variant_id, " is not in the cis window.")
    g <- gi$Gd[, s]
    Sigma <- lock$Sigma
    if (unlock)
        Sigma <- delta_unlock_snp(gi$sl$Theta, gi$sl$V, gi$Zd, g,
                                  keep = cfg$dcov$keep,
                                  structure = cfg$settings$sigma,
                                  Sigma_init = lock$Sigma)$Sigma
    W <- build_W_list(Sigma, gi$sl$V)
    out <- delta_beta_vcov(gi$sl$Theta, W, gi$Zd, g, keep = cfg$dcov$keep,
                           robust = robust)
    c(out, list(gene_id = gene_id, variant_id = variant_id, Sigma = Sigma,
                unlocked = unlock))
}
