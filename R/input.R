# =============================================================================
# input.R -- everything that turns user data into validated DELTA inputs
#
#   expression   delta_from_seurat(), delta_from_sce()
#   context      delta_poly_basis(), delta_size_factors()
#   container    delta_input(), as_donor_data(), delta_expressing()
#   genotype     delta_from_plink(), delta_genotype_matrix(), cis_dosage(),
#                cis_window()
#   covariates   delta_covariates(), as_delta_covariates(), subset_donors()
# =============================================================================


# =============================================================================
# EXPRESSION
# =============================================================================

#' Extract raw counts and cell metadata from a Seurat v4 object
#'
#' Reads the raw `counts` slot of `assay` (never SCT-corrected counts, which are
#' not valid input for a negative-binomial likelihood).
#'
#' @param obj A Seurat (v4) object. v5 objects need `JoinLayers()` first.
#' @param assay Assay holding raw counts.
#' @param donor_col Column of the cell metadata holding donor IDs.
#' @param covar_cols Optional cell-level covariate columns to check for.
#' @param verbose Print a one-line summary.
#' @return A list with `counts` (sparse genes x cells), `cell_meta`,
#'   `donor_col` and `covar_cols`, ready for [delta_input()].
#' @export
delta_from_seurat <- function(obj, assay = "RNA", donor_col,
                              covar_cols = NULL, verbose = TRUE) {
    if (!requireNamespace("Seurat", quietly = TRUE))
        stop("Seurat is not installed. This reader targets Seurat v4 ",
             "(GetAssayData(slot=)); v5 objects need JoinLayers() first.")
    if (missing(donor_col)) stop("donor_col must be given (a column of obj[[]]).")
    da <- tryCatch(Seurat::DefaultAssay(obj), error = function(e) NA_character_)
    if (!is.na(da) && da != assay && verbose)
        message("note: DefaultAssay is '", da, "'; reading '", assay, "' instead.")
    if (assay == "SCT")
        warning("assay='SCT': the SCT counts slot holds corrected counts, not ",
                "raw counts. Stage 1 expects raw counts.")
    counts <- Seurat::GetAssayData(obj, assay = assay, slot = "counts")
    if (!nrow(counts) || !ncol(counts))
        stop("the '", assay, "' counts slot is empty; raw counts are not available.")
    .from_counts_meta(counts, obj[[]], donor_col, covar_cols, verbose,
                      "delta_from_seurat")
}

#' Extract raw counts and cell metadata from a SingleCellExperiment
#'
#' @param sce A `SingleCellExperiment` (or any `SummarizedExperiment`).
#' @param donor_col Column of `colData(sce)` holding donor IDs.
#' @param assay Assay holding RAW counts.
#' @inheritParams delta_from_seurat
#' @return As [delta_from_seurat()].
#' @export
delta_from_sce <- function(sce, donor_col, assay = "counts",
                           covar_cols = NULL, verbose = TRUE) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE))
        stop("SummarizedExperiment is required for delta_from_sce().")
    if (missing(donor_col)) stop("donor_col must be given (a column of colData).")
    if (!assay %in% SummarizedExperiment::assayNames(sce))
        stop("assay '", assay, "' not found. Available: ",
             paste(SummarizedExperiment::assayNames(sce), collapse = ", "))
    counts <- SummarizedExperiment::assay(sce, assay)
    meta <- as.data.frame(SummarizedExperiment::colData(sce))
    if (is.null(colnames(counts)))
        colnames(counts) <- rownames(meta) <- paste0("cell", seq_len(ncol(counts)))
    .from_counts_meta(counts, meta, donor_col, covar_cols, verbose,
                      "delta_from_sce")
}

.from_counts_meta <- function(counts, meta, donor_col, covar_cols, verbose, who) {
    counts <- .as_dgC(counts)
    if (!donor_col %in% colnames(meta))
        stop("donor_col '", donor_col, "' is not a cell metadata column. Available: ",
             paste(utils::head(colnames(meta), 20), collapse = ", "))
    if (!is.null(covar_cols)) {
        miss <- setdiff(covar_cols, colnames(meta))
        if (length(miss)) stop("covar_cols not found: ", paste(miss, collapse = ", "))
    }
    if (!identical(colnames(counts), rownames(meta)))
        stop("cell names of the counts and the cell metadata disagree.")
    if (verbose)
        message(sprintf("%s: %d genes x %d cells, %d donors", who,
                        nrow(counts), ncol(counts),
                        length(unique(as.character(meta[[donor_col]])))))
    list(counts = counts, cell_meta = meta, donor_col = donor_col,
         covar_cols = covar_cols)
}


# any count matrix -> dgCMatrix (double, column-compressed sparse)
.as_dgC <- function(m) {
    if (inherits(m, "dgCMatrix")) return(m)
    if (!inherits(m, "Matrix")) return(Matrix::Matrix(as.matrix(m) + 0,
                                                      sparse = TRUE))
    methods::as(methods::as(methods::as(m, "CsparseMatrix"), "generalMatrix"),
                "dMatrix")
}


# =============================================================================
# CONTEXT BASIS AND OFFSET
# =============================================================================

#' Orthogonal polynomial context basis with unit per-cell SD
#'
#' Builds `stats::poly(t, degree)` on ALL pooled cells (never per donor) and
#' rescales every column to unit SD, so the context coordinates are orthogonal,
#' centred, and on a common scale. On this basis the between-donor covariance
#' `Sigma` is directly interpretable and the context second-moment matrix is the
#' identity. Raw monomials (`t`, `t^2`) are strongly correlated and should not
#' be used instead.
#'
#' @param t Numeric vector, one value per cell (e.g. pseudotime).
#' @param degree Polynomial degree; `K = degree` context coordinates.
#' @param prefix Column name prefix.
#' @return An N x degree matrix with attribute `coefs` (from `poly`).
#' @examples
#' B <- delta_poly_basis(runif(500), degree = 2)
#' round(crossprod(B) / (nrow(B) - 1), 6)
#' @export
delta_poly_basis <- function(t, degree = 2L, prefix = "pt") {
    if (!is.numeric(t) || anyNA(t)) stop("t must be numeric with no NA.")
    P <- stats::poly(t, degree = degree)
    B <- unclass(P)
    B <- sweep(B, 2, apply(B, 2, stats::sd), "/")
    attr(B, "coefs") <- attr(P, "coefs")
    attr(B, "degree") <- NULL
    colnames(B) <- paste0(prefix, "_", seq_len(degree))
    B
}

#' Global size factors from the full transcriptome
#'
#' "Normed sum" size factors: library size divided by its geometric mean over
#' ALL cells. Compute this on the full count matrix, never on the genes being
#' modelled and never per donor (per-donor normalisation pushes donor depth into
#' the intercept coordinate).
#'
#' @param counts Genes x cells count matrix (full transcriptome).
#' @param log Return log size factors, i.e. the Stage 1 offset.
#' @return A numeric vector, one value per cell.
#' @export
delta_size_factors <- function(counts, log = TRUE) {
    ls <- Matrix::colSums(counts)
    if (any(ls <= 0)) stop(sum(ls <= 0), " cell(s) with zero total counts.")
    sf <- ls / exp(mean(base::log(ls)))
    if (log) base::log(sf) else sf
}


# =============================================================================
# CELL-LEVEL INPUT CONTAINER
# =============================================================================

#' Validate cell-level inputs for DELTA
#'
#' Checks that counts are raw integers, that cells align with the metadata,
#' that context and offset have one row per cell, and fixes the donor order
#' (byte order, identical across locales).
#'
#' @param counts Genes x cells RAW count matrix (dense or sparse).
#' @param cell_meta Data frame, one row per cell, rownames = cell names.
#' @param donor_col Column of `cell_meta` with donor IDs.
#' @param context N x K numeric context matrix (see [delta_poly_basis()]).
#' @param offset Length-N offset, `log` size factor (see [delta_size_factors()]).
#' @param cell_covar Optional names of cell-level covariate columns.
#' @param scale_cell_covar Centre and scale cell covariates over all cells.
#'   Strongly recommended: unscaled covariates place the Stage 1 intercept at a
#'   cell that does not exist (zero genes detected) and wreck the conditioning of
#'   the per-donor Gram matrix.
#' @param min_cells_per_donor Donors below this are reported (Stage 1 skips
#'   them).
#' @param check_integer Refuse non-integer counts.
#' @return An object of class `delta_input`.
#' @export
delta_input <- function(counts, cell_meta, donor_col, context, offset,
                        cell_covar = NULL, scale_cell_covar = TRUE,
                        min_cells_per_donor = 20L, check_integer = TRUE) {
    counts <- .as_dgC(counts)
    N <- ncol(counts); G <- nrow(counts)
    if (is.null(rownames(counts))) stop("counts needs gene IDs as rownames.")
    if (anyDuplicated(rownames(counts))) stop("duplicate gene IDs in counts.")
    if (nrow(cell_meta) != N)
        stop("cell_meta has ", nrow(cell_meta), " rows but counts has ", N,
             " columns.")
    if (!is.null(colnames(counts)) &&
        !identical(rownames(cell_meta), colnames(counts)))
        stop("rownames(cell_meta) and colnames(counts) disagree. Reorder first.")
    if (!donor_col %in% colnames(cell_meta))
        stop("donor_col '", donor_col, "' not found in cell_meta.")

    if (check_integer && length(counts@x)) {
        if (any(abs(counts@x - round(counts@x)) > 1e-8))
            stop("counts are not integers. Stage 1 fits a negative binomial and ",
                 "needs RAW counts -- normalised, log-transformed or ",
                 "SCT-corrected values give plausible-looking but invalid ",
                 "results.")
        if (max(counts@x) <= 1)
            warning("maximum count is <= 1; this does not look like raw counts.")
    }

    context <- as.matrix(context)
    if (nrow(context) != N)
        stop("context has ", nrow(context), " rows; expected ", N, ".")
    if (!is.numeric(context) || anyNA(context))
        stop("context must be numeric with no NA.")
    if (is.null(colnames(context)))
        colnames(context) <- paste0("context_", seq_len(ncol(context)))
    colnames(context) <- make.names(colnames(context), unique = TRUE)
    if ("intercept" %in% colnames(context))
        stop("'intercept' is reserved for the baseline coordinate; rename ",
             "that context column.")

    offset <- as.numeric(offset)
    if (length(offset) != N)
        stop("offset has length ", length(offset), "; expected ", N, ".")
    if (!all(is.finite(offset))) stop("offset contains non-finite values.")

    Z <- NULL
    if (!is.null(cell_covar)) {
        miss <- setdiff(cell_covar, colnames(cell_meta))
        if (length(miss))
            stop("cell_covar not in cell_meta: ", paste(miss, collapse = ", "))
        Z <- as.matrix(cell_meta[, cell_covar, drop = FALSE])
        storage.mode(Z) <- "double"
        if (anyNA(Z)) stop("cell_covar columns contain NA.")
        if (scale_cell_covar) {
            Z <- scale(Z)
            attr(Z, "scaled:center") <- attr(Z, "scaled:scale") <- NULL
        } else {
            sds <- apply(Z, 2, stats::sd)
            if (any(sds > 10))
                warning("cell covariate(s) with SD > 10: ",
                        paste(colnames(Z)[sds > 10], collapse = ", "),
                        ". Use scale_cell_covar = TRUE.")
        }
    }

    # byte order (method = "radix") so donor order does not depend on locale
    dchar <- as.character(cell_meta[[donor_col]])
    if (anyNA(dchar)) stop("donor_col contains NA.")
    donor <- factor(dchar, levels = sort(unique(dchar), method = "radix"))
    tab <- table(donor)
    nlow <- sum(tab < min_cells_per_donor)
    if (nlow)
        message(sprintf("%d donor(s) below min_cells_per_donor=%d will yield no ",
                        nlow, min_cells_per_donor), "Stage 1 fit")

    structure(list(counts = counts, cell_meta = cell_meta, donor = donor,
                   context = context, offset = offset, Z = Z,
                   donor_col = donor_col, cell_covar = cell_covar,
                   scale_cell_covar = scale_cell_covar,
                   K = ncol(context), N = N, G = G, donors = levels(donor)),
              class = "delta_input")
}

#' @export
print.delta_input <- function(x, ...) {
    cat("<delta_input>\n")
    cat(sprintf("  %d genes x %d cells, %d donors (median %.0f cells/donor)\n",
                x$G, x$N, length(x$donors), stats::median(table(x$donor))))
    cat(sprintf("  contexts (K = %d): %s\n", x$K,
                paste(colnames(x$context), collapse = ", ")))
    cat(sprintf("  cell covariates: %s%s\n",
                if (is.null(x$cell_covar)) "none"
                else paste(x$cell_covar, collapse = ", "),
                if (!is.null(x$cell_covar) && isTRUE(x$scale_cell_covar))
                    " (scaled)" else ""))
    cat(sprintf("  offset: mean %.3f, range [%.3f, %.3f]\n",
                mean(x$offset), min(x$offset), max(x$offset)))
    invisible(x)
}

#' Split a delta_input into the per-donor list Stage 1 consumes
#'
#' @param x A `delta_input`.
#' @param genes Optional gene IDs (or indices) to keep.
#' @return A named list over donors, each with `Y` (genes x cells), `X`
#'   (cells x K1, column 1 all ones), `Z` and `s` (size factor, not its log).
#' @keywords internal
#' @export
as_donor_data <- function(x, genes = NULL) {
    stopifnot(inherits(x, "delta_input"))
    Y <- if (is.null(genes)) x$counts else x$counts[genes, , drop = FALSE]
    idx <- split(seq_len(x$N), x$donor)
    dd <- lapply(idx, function(ii) list(
        Y = as.matrix(Y[, ii, drop = FALSE]),
        X = cbind(1, x$context[ii, , drop = FALSE]),
        Z = if (is.null(x$Z)) NULL else x$Z[ii, , drop = FALSE],
        s = exp(x$offset[ii])))
    names(dd) <- names(idx)
    dd
}

#' Cells with non-zero expression, per gene per donor
#'
#' @param x A `delta_input`.
#' @return Genes x donors integer-valued matrix.
#' @export
delta_expressing <- function(x) {
    stopifnot(inherits(x, "delta_input"))
    idx <- split(seq_len(x$N), x$donor)
    out <- vapply(idx, function(ii)
        Matrix::rowSums(x$counts[, ii, drop = FALSE] > 0), numeric(x$G))
    out <- matrix(out, nrow = x$G)
    dimnames(out) <- list(rownames(x$counts), names(idx))
    out
}


# =============================================================================
# GENOTYPE
# =============================================================================

#' Lazy PLINK genotype handle with verified allele orientation
#'
#' The `.bed` is memory-mapped through BEDMatrix; dosages are read per cis
#' window only. Because readers differ in which allele they count, the counted
#' allele is VERIFIED against a PLINK `--freq` file and flipped if necessary,
#' so `dosage[d, s]` always counts `snp_info$effect_allele[s]` (the `.bim` A1).
#'
#' @param prefix PLINK fileset prefix (`.bed/.bim/.fam`).
#' @param freq_file PLINK `.frq` file; defaults to `<prefix>.frq`. Create it
#'   with `plink --bfile <prefix> --keep-allele-order --freq --out <prefix>`.
#' @param verbose Report the orientation check.
#' @return An object of class `delta_genotype_plink`.
#' @export
delta_from_plink <- function(prefix, freq_file = NULL, verbose = TRUE) {
    if (!requireNamespace("BEDMatrix", quietly = TRUE))
        stop("BEDMatrix is required for PLINK input: install.packages('BEDMatrix'). ",
             "Alternatively use delta_genotype_matrix() with an in-memory dosage ",
             "matrix.")
    bed <- paste0(prefix, ".bed"); bim <- paste0(prefix, ".bim")
    fam <- paste0(prefix, ".fam")
    for (f in c(bed, bim, fam)) if (!file.exists(f)) stop("missing file: ", f)

    bimd <- utils::read.table(bim, stringsAsFactors = FALSE,
                              col.names = c("chr", "variant_id", "cm", "pos",
                                            "a1", "a2"),
                              colClasses = c("character", "character", "numeric",
                                             "numeric", "character", "character"))
    famd <- utils::read.table(fam, stringsAsFactors = FALSE,
                              col.names = c("fid", "iid", "pat", "mat", "sex",
                                            "pheno"),
                              colClasses = "character")
    if (anyDuplicated(famd$iid)) stop("duplicate IIDs in ", fam)
    if (anyDuplicated(bimd$variant_id))
        stop("duplicate variant IDs in ", bim, "; make them unique first.")

    bm <- BEDMatrix::BEDMatrix(bed, n = nrow(famd), p = nrow(bimd),
                               simple_names = FALSE)
    # key donors by IID and variants by the .bim ID, never by composite labels
    rownames(bm) <- famd$iid
    colnames(bm) <- bimd$variant_id

    snp_info <- data.frame(
        variant_id = bimd$variant_id, chr = as.character(bimd$chr),
        pos = bimd$pos, effect_allele = bimd$a1, other_allele = bimd$a2,
        maf = NA_real_, stringsAsFactors = FALSE)

    if (is.null(freq_file)) {
        cand <- paste0(prefix, ".frq")
        if (file.exists(cand)) freq_file <- cand
    }
    flip <- NA
    if (!is.null(freq_file) && file.exists(freq_file)) {
        frq <- utils::read.table(freq_file, header = TRUE, stringsAsFactors = FALSE)
        hit <- match(snp_info$variant_id, frq$SNP)
        snp_info$maf <- frq$MAF[hit]
        agree <- !is.na(hit) & frq$A1[hit] == snp_info$effect_allele
        probe <- which(agree & snp_info$maf > 0.05 & snp_info$maf < 0.40)
        if (length(probe) >= 20L) {
            probe <- probe[seq_len(min(200L, length(probe)))]
            d <- bm[, probe, drop = FALSE]
            f_obs <- colMeans(d, na.rm = TRUE) / 2
            f_a1 <- snp_info$maf[probe]
            err_a1 <- mean(abs(f_obs - f_a1), na.rm = TRUE)
            err_a2 <- mean(abs(f_obs - (1 - f_a1)), na.rm = TRUE)
            flip <- err_a2 < err_a1
            if (min(err_a1, err_a2) > 0.02)
                warning("allele-frequency check is ambiguous (best mean |error| = ",
                        signif(min(err_a1, err_a2), 2),
                        "). Verify the .frq matches this fileset.")
            if (verbose)
                message(sprintf("delta_from_plink: dosages count %s (|err| A1 %.4f vs A2 %.4f)",
                                if (isTRUE(flip)) "A2 -> flipping to A1" else "A1",
                                err_a1, err_a2))
        }
    }
    if (is.na(flip))
        stop("cannot verify allele orientation without a PLINK --freq file ",
             "(with >= 20 variants of MAF 0.05-0.40).\n",
             "  plink --bfile ", prefix, " --keep-allele-order --freq --out ",
             prefix, "\nGuessing the counted allele is how sign errors reach ",
             "fine-mapping.")
    structure(list(bm = bm, snp_info = snp_info, donors = famd$iid,
                   flip = flip, prefix = prefix),
              class = c("delta_genotype_plink", "delta_genotype"))
}

#' In-memory genotype dosage matrix
#'
#' @param G Donors x variants dosage matrix with donor IDs as rownames and
#'   variant IDs as colnames, counting `snp_info$effect_allele`.
#' @param snp_info Data frame with at least `variant_id`, `chr`, `pos`,
#'   `effect_allele`.
#' @return An object of class `delta_genotype_matrix`.
#' @export
delta_genotype_matrix <- function(G, snp_info) {
    stopifnot(is.matrix(G), !is.null(rownames(G)), !is.null(colnames(G)),
              is.data.frame(snp_info),
              all(c("variant_id", "chr", "pos", "effect_allele") %in%
                      names(snp_info)))
    if (!identical(colnames(G), snp_info$variant_id)) {
        hit <- match(colnames(G), snp_info$variant_id)
        if (anyNA(hit)) stop("colnames(G) not all present in snp_info$variant_id")
        snp_info <- snp_info[hit, , drop = FALSE]
    }
    snp_info$chr <- as.character(snp_info$chr)
    storage.mode(G) <- "double"
    structure(list(G = G, snp_info = snp_info, donors = rownames(G)),
              class = c("delta_genotype_matrix", "delta_genotype"))
}

#' Donor x variant dosages for one cis window
#'
#' Rows are returned in the order of `donors` (aligned by NAME), columns count
#' `snp_info$effect_allele`. Missing dosages are mean-imputed explicitly, and
#' variants monomorphic in the donor subset are dropped (they make the Schur
#' solve singular).
#'
#' @param gt A `delta_genotype` object.
#' @param chr,start,end Window.
#' @param donors Donor IDs, in the order required.
#' @param impute `"mean"` or `"none"` (error on missing dosages).
#' @param min_maf Optional MAF filter applied in the donor subset.
#' @param drop_monomorphic Drop zero-variance variants.
#' @return A numeric matrix with attribute `snp_info`.
#' @export
cis_dosage <- function(gt, chr, start, end, donors, impute = c("mean", "none"),
                       min_maf = NULL, drop_monomorphic = TRUE)
    UseMethod("cis_dosage")

#' @export
cis_dosage.delta_genotype_plink <- function(gt, chr, start, end, donors,
                                            impute = c("mean", "none"),
                                            min_maf = NULL,
                                            drop_monomorphic = TRUE) {
    si <- gt$snp_info
    w <- which(si$chr == as.character(chr) & si$pos >= start & si$pos <= end)
    if (!length(w))
        return(structure(matrix(0, length(donors), 0),
                         snp_info = si[0, , drop = FALSE]))
    G <- gt$bm[, w, drop = FALSE]
    storage.mode(G) <- "double"
    .cis_finalise(G, si[w, , drop = FALSE], donors, impute, min_maf,
                  drop_monomorphic, flip = gt$flip)
}

#' @export
cis_dosage.delta_genotype_matrix <- function(gt, chr, start, end, donors,
                                             impute = c("mean", "none"),
                                             min_maf = NULL,
                                             drop_monomorphic = TRUE) {
    si <- gt$snp_info
    w <- which(si$chr == as.character(chr) & si$pos >= start & si$pos <= end)
    if (!length(w))
        return(structure(matrix(0, length(donors), 0),
                         snp_info = si[0, , drop = FALSE]))
    .cis_finalise(gt$G[, w, drop = FALSE], si[w, , drop = FALSE], donors,
                  impute, min_maf, drop_monomorphic, flip = FALSE)
}

.cis_finalise <- function(G, si, donors, impute, min_maf, drop_monomorphic,
                          flip = FALSE) {
    impute <- match.arg(impute, c("mean", "none"))
    if (isTRUE(flip)) G <- 2 - G
    miss <- setdiff(donors, rownames(G))
    if (length(miss))
        stop(length(miss), " donors absent from the genotype data (e.g. ",
             paste(utils::head(miss, 3), collapse = ", "),
             "). Reconcile donor IDs first.")
    G <- G[donors, , drop = FALSE]          # align by NAME, never position
    nmiss <- colSums(is.na(G))
    if (any(nmiss > 0)) {
        if (impute == "none")
            stop(sum(nmiss), " missing dosages across ", sum(nmiss > 0),
                 " SNPs. Use impute = 'mean' to fill them explicitly.")
        for (j in which(nmiss > 0))
            G[is.na(G[, j]), j] <- mean(G[, j], na.rm = TRUE)
    }
    if (!is.null(min_maf) && ncol(G)) {
        f <- colMeans(G) / 2
        keep <- pmin(f, 1 - f) >= min_maf
        G <- G[, keep, drop = FALSE]; si <- si[keep, , drop = FALSE]
    }
    if (drop_monomorphic && ncol(G)) {
        keep <- apply(G, 2, stats::sd) > 1e-8
        G <- G[, keep, drop = FALSE]; si <- si[keep, , drop = FALSE]
    }
    attr(G, "snp_info") <- si
    G
}

#' Cis window for one gene
#'
#' @param ann_row One row of the gene annotation (`chr`, `start`, `end`, and
#'   optionally `tss` / `strand`).
#' @param flank Window half-width in bp.
#' @param anchor `"body"` (gene body +/- flank, the default analysis setting)
#'   or `"tss"`.
#' @return `list(chr, start, end)`.
#' @export
cis_window <- function(ann_row, flank = 1e6, anchor = c("body", "tss")) {
    anchor <- match.arg(anchor)
    if (anchor == "tss") {
        tss <- if (!is.null(ann_row$tss)) ann_row$tss else
            if (identical(ann_row$strand, "+")) ann_row$start else ann_row$end
        list(chr = ann_row$chr, start = tss - flank, end = tss + flank)
    } else {
        list(chr = ann_row$chr, start = ann_row$start - flank,
             end = ann_row$end + flank)
    }
}


# =============================================================================
# DONOR COVARIATES -> Zmat + keep
# =============================================================================

#' Donor covariate design for Stage 2
#'
#' Builds the donor x q nuisance design `Zmat` (intercept first) and the
#' `keep` mask over its q * K1 coefficients. Layout: covariate j and coordinate
#' k occupy index (j - 1) * K1 + k, with coordinate 1 the intercept. By default
#' every covariate interacts with every context coordinate; `keep_interact`
#' restricts interactions to the named covariates (others keep a main effect
#' only).
#'
#' Note: the permutation test residualises genotypes on `Zmat`; this leaves the
#' observed statistic unchanged only when every covariate interacts with every
#' coordinate (`keep_interact = NULL`), which is the recommended default.
#'
#' @param covariates Donor x covariate data frame with donor IDs as rownames;
#'   numeric columns only (encode factors yourself).
#' @param donors Donor IDs, in Stage 1 order.
#' @param K1 Number of Stage 1 coordinates (K + 1).
#' @param keep_interact Covariates allowed to interact with context.
#' @param scale_numeric Centre and scale covariates.
#' @param add_intercept Prepend an intercept column.
#' @return An object of class `delta_covariates`.
#' @export
delta_covariates <- function(covariates, donors, K1, keep_interact = NULL,
                             scale_numeric = TRUE, add_intercept = TRUE) {
    if (is.function(covariates))
        stop("`covariates` is a function, not a table (an object named `cov` ",
             "that was never created resolves to stats::cov).")
    if (!is.data.frame(covariates) && !is.matrix(covariates))
        stop("covariates must be a data.frame or matrix; got ",
             class(covariates)[1], ".")
    covariates <- as.data.frame(covariates)
    if (is.null(rownames(covariates)) ||
        all(rownames(covariates) == seq_len(nrow(covariates))))
        stop("the covariate table needs donor IDs as rownames.")
    miss <- setdiff(donors, rownames(covariates))
    if (length(miss))
        stop(length(miss), " donor(s) missing from the covariate table (e.g. ",
             paste(utils::head(miss, 3), collapse = ", "),
             "). This is usually a donor-ID namespace mismatch.")
    covariates <- covariates[donors, , drop = FALSE]
    num <- vapply(covariates, is.numeric, logical(1))
    if (!all(num))
        stop("non-numeric covariate(s): ",
             paste(names(covariates)[!num], collapse = ", "),
             ". Encode factors as numeric columns so the coding is explicit.")
    Z <- as.matrix(covariates); storage.mode(Z) <- "double"
    if (anyNA(Z)) stop("covariate table contains NA.")
    if (scale_numeric && ncol(Z)) {
        v <- apply(Z, 2, stats::sd)
        const <- v < 1e-12
        if (any(!const)) Z[, !const] <- scale(Z[, !const, drop = FALSE])
        if (any(const))
            message("constant covariate column(s) left unscaled: ",
                    paste(colnames(Z)[const], collapse = ", "))
    }
    if (add_intercept) Z <- cbind(intercept = 1, Z)
    rownames(Z) <- donors
    as_delta_covariates(Z, K1, keep_interact = keep_interact)
}

#' Wrap an existing nuisance design as delta_covariates
#'
#' Use when a validated `Zmat` (intercept column present, already scaled)
#' should be reused exactly, without re-scaling.
#'
#' @param Zmat Donor x q matrix with donor IDs as rownames.
#' @param K1 Number of Stage 1 coordinates.
#' @param keep_interact Covariates allowed to interact with context.
#' @param intercept_col Name of the intercept column.
#' @return An object of class `delta_covariates`.
#' @export
as_delta_covariates <- function(Zmat, K1, keep_interact = NULL,
                                intercept_col = "intercept") {
    Zmat <- as.matrix(Zmat); storage.mode(Zmat) <- "double"
    if (is.null(rownames(Zmat))) stop("Zmat needs donor IDs as rownames.")
    if (!all(is.finite(Zmat))) stop("Zmat contains non-finite values.")
    r <- qr(Zmat)$rank
    if (r < ncol(Zmat))
        stop("covariate design is rank deficient (rank ", r, " of ", ncol(Zmat),
             " columns). Drop collinear covariates.")
    if (is.null(colnames(Zmat)))
        colnames(Zmat) <- c(intercept_col,
                            paste0("cov", seq_len(ncol(Zmat) - 1L)))
    q <- ncol(Zmat)
    keep <- rep(TRUE, q * K1)
    if (!is.null(keep_interact)) {
        bad <- setdiff(keep_interact, colnames(Zmat))
        if (length(bad))
            stop("keep_interact not in covariates: ", paste(bad, collapse = ", "))
        for (j in seq_len(q)) {
            nm <- colnames(Zmat)[j]
            if (identical(nm, intercept_col) || nm %in% keep_interact) next
            if (K1 >= 2L) keep[(j - 1L) * K1 + 1L + seq_len(K1 - 1L)] <- FALSE
        }
    }
    structure(list(Zmat = Zmat, keep = keep, K1 = K1, q = q,
                   keep_interact = keep_interact),
              class = "delta_covariates")
}

#' @export
print.delta_covariates <- function(x, ...) {
    cat("<delta_covariates>\n")
    cat(sprintf("  %d donors x %d covariates, K1 = %d\n",
                nrow(x$Zmat), x$q, x$K1))
    cat(sprintf("  nuisance coefficients estimated: %d of %d\n",
                sum(x$keep), length(x$keep)))
    cat(sprintf("  interacting with context: %s\n",
                if (is.null(x$keep_interact)) "all"
                else paste(x$keep_interact, collapse = ", ")))
    invisible(x)
}

#' Subset a delta_covariates object to a donor set, by name
#' @param x A `delta_covariates`.
#' @param donors Donor IDs.
#' @return The subset object.
#' @export
subset_donors <- function(x, donors) {
    stopifnot(inherits(x, "delta_covariates"))
    miss <- setdiff(donors, rownames(x$Zmat))
    if (length(miss))
        stop(length(miss), " donor(s) absent from the covariate design (e.g. ",
             paste(utils::head(miss, 3), collapse = ", "), ").")
    x$Zmat <- x$Zmat[donors, , drop = FALSE]
    x
}
