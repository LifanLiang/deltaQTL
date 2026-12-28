# =============================================================================
# run_delta_parallel.R -- genome-wide runs across gene blocks
#
#   run_delta_parallel()   blocks via forked workers (mclapply) or a SLURM
#                          job array (one array task per block)
#   delta_slurm_options()  scheduler settings
#   delta_write_slurm()    write the array script without submitting
#   delta_status()         which stages are finished for which blocks
#   delta_collect()        bind the per-block gene (or variant) tables
#
# DESIGN NOTES
# * Workers write their own output and return only a status row; a worker that
#   dies costs one block, not the run, and a rerun skips finished stages.
# * Genotype handles are opened inside each worker from the stored path.
# * BLAS is pinned to one thread per worker: parallelism is across blocks.
# * Workers are bounded by MEMORY (~2 GB per 500-gene block at 1e5+ cells),
#   not by cores.
# * For a cluster run prefer SLURM: failed blocks are retried independently,
#   memory is accounted per task, and --array=...%N throttles concurrency.
# =============================================================================


#' Run DELTA over gene blocks in parallel
#'
#' Requires a run directory created by [delta_setup()]. With
#' `backend = "mclapply"` blocks run on forked workers of this R session; with
#' `backend = "slurm"` a job-array script with one task per block is written to
#' `<outdir>/slurm/` and (if `submit = TRUE` and `sbatch` is available)
#' submitted. Either way every stage's output is stored per block and finished
#' stages are skipped on a rerun.
#'
#' @param outdir Run directory.
#' @param blocks Blocks to run (default all).
#' @param workers Concurrent blocks for `"mclapply"`.
#' @param backend `"mclapply"`, `"slurm"`, or `"sequential"`.
#' @param stages Stages to run (see [run_delta_block()]).
#' @param overwrite Recompute finished stages.
#' @param slurm A [delta_slurm_options()] object (`"slurm"` backend).
#' @param submit Submit the array with `sbatch` (`"slurm"` backend).
#' @param verbose Progress messages.
#' @return For `"mclapply"` / `"sequential"`: a status data frame (one row per
#'   block x stage). For `"slurm"`: the path of the sbatch script, with the
#'   submission output as attribute `sbatch` if submitted.
#' @examples
#' \dontrun{
#' delta_setup(x, outdir = "my_run",
#'             genotype = "genotypes/chr{chr}",
#'             covariates = donor_cov, ann = ann)
#' # one SLURM array task per block, 8 cores per task, at most 20 at once
#' run_delta_parallel("my_run", backend = "slurm",
#'                    slurm = delta_slurm_options(partition = "<partition>",
#'                                                account = "<account>",
#'                                                cpus_per_task = 8,
#'                                                mem = "16G",
#'                                                max_concurrent = 20))
#' delta_status("my_run")
#' genes <- delta_collect("my_run")
#' }
#' @export
run_delta_parallel <- function(outdir, blocks = NULL, workers = 1L,
                               backend = c("mclapply", "slurm", "sequential"),
                               stages = NULL, overwrite = FALSE,
                               slurm = delta_slurm_options(), submit = TRUE,
                               verbose = TRUE) {
    backend <- match.arg(backend)
    avail <- .blocks(outdir)
    if (is.null(blocks)) blocks <- avail
    miss <- setdiff(blocks, avail)
    if (length(miss))
        stop("block(s) ", paste(miss, collapse = ", "), " do not exist; this ",
             "run has blocks ", paste(range(avail), collapse = "-"), ".")

    if (backend == "slurm") {
        sb <- delta_write_slurm(outdir, blocks = blocks, options = slurm,
                                stages = stages, overwrite = overwrite)
        if (submit) {
            if (!nzchar(Sys.which("sbatch"))) {
                message("sbatch not found on this machine. Submit with:\n  sbatch ", sb)
            } else {
                out <- system2("sbatch", sb, stdout = TRUE, stderr = TRUE)
                message(paste(out, collapse = "\n"))
                attr(sb, "sbatch") <- out
            }
        } else message("submit with:\n  sbatch ", sb)
        return(invisible(sb))
    }

    if (backend == "mclapply" && .Platform$OS.type == "windows") {
        warning("mclapply needs fork; running sequentially on Windows.")
        backend <- "sequential"
    }
    .msg(verbose, sprintf("run_delta_parallel: %d block(s), backend '%s', %d worker(s)",
                          length(blocks), backend, workers))
    one <- function(b) tryCatch(
        run_delta_block(b, outdir, stages = stages, cores = 1L,
                        overwrite = overwrite,
                        verbose = verbose && backend == "sequential"),
        error = function(e) data.frame(block = b, stage = NA_character_,
                                       status = "error", elapsed_min = NA_real_,
                                       message = conditionMessage(e)))
    t0 <- proc.time()[["elapsed"]]
    out <- if (backend == "mclapply")
        parallel::mclapply(blocks, one, mc.cores = workers,
                           mc.preschedule = FALSE)
    else lapply(blocks, one)
    # a worker killed by the OS returns a try-error, not a data frame
    bad <- !vapply(out, is.data.frame, logical(1))
    if (any(bad))
        out[bad] <- lapply(which(bad), function(i)
            data.frame(block = blocks[i], stage = NA_character_,
                       status = "worker_died", elapsed_min = NA_real_,
                       message = paste(as.character(out[[i]]), collapse = " ")))
    st <- do.call(rbind, out)
    rownames(st) <- NULL
    if (verbose) {
        message(sprintf("finished %d block(s) in %.1f min", length(blocks),
                        (proc.time()[["elapsed"]] - t0) / 60))
        err <- st[st$status %in% c("error", "worker_died"), , drop = FALSE]
        if (nrow(err))
            message(nrow(err), " failure(s):\n",
                    paste(sprintf("  block %d %s: %s", err$block, err$stage,
                                  err$message), collapse = "\n"))
    }
    invisible(st)
}


#' SLURM options for run_delta_parallel()
#'
#' @param partition,account SLURM partition and account.
#' @param cpus_per_task Cores per array task; used as within-block gene
#'   workers.
#' @param mem Memory per task.
#' @param time Wall time per task.
#' @param max_concurrent Maximum simultaneously running tasks (the array
#'   throttle, `--array=1-n\%N`).
#' @param job_name Job name.
#' @param modules Environment modules to load.
#' @param rscript Rscript executable.
#' @param r_libs Library path to prepend (where deltaQTL is installed).
#' @param extra Extra `#SBATCH` lines, e.g. `"--qos=normal"`.
#' @return An object of class `delta_slurm_options`.
#' @export
delta_slurm_options <- function(partition = NULL, account = NULL,
                                cpus_per_task = 1L, mem = "8G",
                                time = "04:00:00", max_concurrent = NULL,
                                job_name = "deltaQTL", modules = character(),
                                rscript = "Rscript", r_libs = NULL,
                                extra = character()) {
    structure(list(partition = partition, account = account,
                   cpus_per_task = as.integer(cpus_per_task), mem = mem,
                   time = time, max_concurrent = max_concurrent,
                   job_name = job_name, modules = modules, rscript = rscript,
                   r_libs = r_libs, extra = extra),
              class = "delta_slurm_options")
}

#' Write a SLURM job-array script for a DELTA run
#'
#' Writes `<outdir>/slurm/run_block.R` and `<outdir>/slurm/delta_array.sbatch`.
#' Array task i runs block `blocks[i]`, so any subset of blocks (for example
#' the failures of an earlier run) can be resubmitted.
#'
#' @inheritParams run_delta_parallel
#' @param options A [delta_slurm_options()] object.
#' @return Path to the sbatch script.
#' @export
delta_write_slurm <- function(outdir, blocks = NULL,
                              options = delta_slurm_options(), stages = NULL,
                              overwrite = FALSE) {
    stopifnot(inherits(options, "delta_slurm_options"))
    outdir <- normalizePath(outdir, mustWork = TRUE)
    if (is.null(blocks)) blocks <- .blocks(outdir)
    sd <- file.path(outdir, "slurm")
    dir.create(sd, showWarnings = FALSE, recursive = TRUE)
    dir.create(file.path(outdir, "logs"), showWarnings = FALSE)
    rfile <- file.path(sd, "run_block.R")
    sfile <- file.path(sd, "delta_array.sbatch")
    dep <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = "")

    writeLines(c(
        "#!/usr/bin/env Rscript",
        "# generated by deltaQTL::delta_write_slurm()",
        if (!is.null(options$r_libs))
            sprintf(".libPaths(c(%s, .libPaths()))", dep(options$r_libs)),
        sprintf("blocks <- %s", dep(as.integer(blocks))),
        "task <- as.integer(Sys.getenv('SLURM_ARRAY_TASK_ID'))",
        "if (is.na(task) || task < 1L || task > length(blocks))",
        "    stop('bad SLURM_ARRAY_TASK_ID: ', Sys.getenv('SLURM_ARRAY_TASK_ID'))",
        "cores <- as.integer(Sys.getenv('SLURM_CPUS_PER_TASK', '1'))",
        sprintf(paste0("st <- deltaQTL::run_delta_block(blocks[task], outdir = %s, ",
                       "stages = %s, cores = cores, overwrite = %s)"),
                dep(outdir), dep(stages), dep(isTRUE(overwrite))),
        "print(st)",
        "if (any(st$status == 'error')) quit(status = 1L)"),
        rfile)

    arr <- sprintf("1-%d%s", length(blocks),
                   if (!is.null(options$max_concurrent))
                       paste0("%", options$max_concurrent) else "")
    sb <- c("#!/bin/bash",
            "# generated by deltaQTL::delta_write_slurm()",
            sprintf("#SBATCH --job-name=%s", options$job_name),
            sprintf("#SBATCH --array=%s", arr),
            sprintf("#SBATCH --cpus-per-task=%d", options$cpus_per_task),
            sprintf("#SBATCH --mem=%s", options$mem),
            sprintf("#SBATCH --time=%s", options$time),
            if (!is.null(options$partition))
                sprintf("#SBATCH --partition=%s", options$partition),
            if (!is.null(options$account))
                sprintf("#SBATCH --account=%s", options$account),
            sprintf("#SBATCH --output=%s/logs/slurm_%%A_%%a.out", outdir),
            if (length(options$extra)) paste0("#SBATCH ", options$extra),
            "",
            if (length(options$modules))
                paste("module load", options$modules),
            "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1",
            sprintf("%s %s", options$rscript, shQuote(rfile)))
    writeLines(sb, sfile)
    Sys.chmod(c(rfile, sfile), mode = "0755")
    sfile
}


#' Stage completion per block
#'
#' @param outdir Run directory.
#' @return A data frame: block, number of genes, and one logical column per
#'   stage.
#' @export
delta_status <- function(outdir) {
    man <- readRDS(file.path(outdir, "genes.rds"))
    blocks <- sort(unique(man$block))
    st <- data.frame(block = blocks,
                     n_genes = as.integer(table(man$block)[as.character(blocks)]))
    for (s in .STAGES)
        st[[s]] <- vapply(blocks, function(b) .stage_done(outdir, s, b),
                          logical(1))
    st
}


#' Collect per-block results
#'
#' Binds the per-block gene tables (`what = "genes"`) or nominal per-variant
#' tables (`what = "snps"`, large). For genes, adds Benjamini-Hochberg FDR
#' across genes for each permutation test (`fdr_<test>`, computed on the
#' beta-approximated permutation p over genes with status `ok`).
#'
#' @param outdir Run directory.
#' @param what `"genes"` or `"snps"`.
#' @param blocks Blocks to collect (default: all finished).
#' @param fdr Add BH FDR columns (genes only).
#' @param write Write `<outdir>/delta_<what>.tsv.gz`.
#' @param verbose Print a summary.
#' @return A data frame.
#' @export
delta_collect <- function(outdir, what = c("genes", "snps"), blocks = NULL,
                          fdr = TRUE, write = (what[1] == "genes"),
                          verbose = TRUE) {
    what <- match.arg(what)
    all_b <- .blocks(outdir)
    if (is.null(blocks)) blocks <- all_b
    done <- vapply(blocks, function(b) .stage_done(outdir, "screen", b), logical(1))
    if (!any(done)) stop("no block has finished the screen stage yet.")
    if (verbose && any(!done))
        message(sum(!done), " block(s) without screen output skipped: ",
                paste(utils::head(blocks[!done], 10), collapse = ", "),
                if (sum(!done) > 10) ", ...")
    res <- .bind_rows_fill(lapply(blocks[done], function(b)
        readRDS(.stage_file(outdir, "screen", b, what))))
    if (what == "genes" && fdr) {
        ok <- res$status == "ok"
        for (tt in .TESTS) {
            pc <- paste0("p_perm_beta_", tt)
            if (!pc %in% names(res)) next
            q <- rep(NA_real_, nrow(res))
            use <- ok & !is.na(res[[pc]])
            q[use] <- stats::p.adjust(res[[pc]][use], method = "BH")
            res[[paste0("fdr_", tt)]] <- q
        }
    }
    if (verbose && what == "genes") {
        message(sprintf("collected %d gene(s) from %d block(s)", nrow(res),
                        sum(done)))
        tb <- table(res$status)
        message("  status: ", paste(names(tb), tb, sep = " = ", collapse = ", "))
        for (tt in .TESTS) {
            fc <- paste0("fdr_", tt)
            if (fc %in% names(res))
                message(sprintf("  %-6s genes at FDR 5%%: %d", tt,
                                sum(res[[fc]] < 0.05, na.rm = TRUE)))
        }
        if (!"p_perm_beta_dyn" %in% names(res))
            message("  (no permutation columns yet: run the permute stage)")
    }
    if (write) {
        f <- file.path(outdir, sprintf("delta_%s.tsv.gz", what))
        con <- gzfile(f, "w")
        utils::write.table(res, con, sep = "\t", quote = FALSE,
                           row.names = FALSE, na = "NA")
        close(con)
        if (verbose) message("  written to ", f)
    }
    res
}


#' Reshape per-variant statistics to one row per gene x variant x coordinate
#'
#' The stored per-variant table is wide (one row per gene x variant, with
#' `beta_<coord>`, `se_<coord>`, `p_<coord>` columns), which is K1 times
#' smaller than the long layout. This converts a block's table (or a subset)
#' to long format, optionally attaching gene-level columns from the gene table:
#' the locked between-donor variance of each coordinate (`sigma_coord`),
#' optimiser convergence, and the permutation p-values.
#'
#' @param snps Wide per-variant table from `delta_read(outdir, "snps", block)`
#'   or `delta_collect(outdir, "snps")`.
#' @param genes Optional gene table (`delta_read(outdir, "genes", block)` or
#'   `delta_collect(outdir)`).
#' @return A data frame with columns `coordinate`, `beta`, `se`, `z`,
#'   `p_coord`, plus the variant-level columns (`p_joint`, `p_dyn`, `af`, ...)
#'   repeated per coordinate.
#' @examples
#' sim <- delta_simulate(n_donors = 40, n_genes = 2, n_snps = 10, seed = 1)
#' out <- file.path(tempdir(), "delta_long_example")
#' run_delta(sim$input, outdir = out, genotype = sim$genotype,
#'           covariates = sim$covariates, ann = sim$ann,
#'           settings = delta_settings(min_donors = 20, nperm_first = 100,
#'                                     nperm_max = 200),
#'           stages = c("stage1", "nulllock", "screen"), overwrite = TRUE,
#'           verbose = FALSE)
#' head(delta_long(delta_read(out, "snps", 1)))
#' @export
delta_long <- function(snps, genes = NULL) {
    if (!nrow(snps)) return(snps)
    coords <- sub("^beta_", "", grep("^beta_", names(snps), value = TRUE))
    per_coord <- paste0(rep(c("beta_", "se_", "p_"), each = length(coords)),
                        coords)
    base <- setdiff(names(snps), per_coord)
    out <- do.call(rbind, lapply(seq_along(coords), function(j) {
        k <- coords[j]
        d <- snps[, base, drop = FALSE]
        d$.row <- seq_len(nrow(snps)); d$.j <- j
        d$coordinate <- k
        d$beta <- snps[[paste0("beta_", k)]]
        d$se <- snps[[paste0("se_", k)]]
        d$z <- d$beta / d$se
        d$p_coord <- snps[[paste0("p_", k)]]
        d
    }))
    out <- out[order(out$.row, out$.j), , drop = FALSE]
    out$.row <- out$.j <- NULL
    rownames(out) <- NULL
    if (!is.null(genes)) {
        gi <- match(out$gene_id, genes$gene_id)
        out$sigma_coord <- NA_real_
        for (k in coords) {
            sc <- paste0("sigma_", k)
            if (sc %in% names(genes)) {
                w <- out$coordinate == k
                out$sigma_coord[w] <- genes[[sc]][gi[w]]
            }
        }
        for (nm in intersect(c("conv", "n_perm",
                               grep("^p_perm_", names(genes), value = TRUE)),
                             names(genes)))
            out[[nm]] <- genes[[nm]][gi]
    }
    out
}
