# =============================================================================
# stage1.R -- per-donor negative-binomial extraction (glmGamPoi)
#
# MODEL, within donor d, cells i, one gene:
#     y_i ~ NB(mu_i, alpha_g)
#     log mu_i = log s_i + sum_{k=0..K} X_ik Theta_dk + Z_i xi_d
#   X_i0 = 1 (intercept coordinate), X_i1..X_iK the context basis.
#   V_d = [ (Xtil' diag(omega) Xtil)^{-1} ]_{1:K1, 1:K1},
#   omega_i = mu_i / (1 + alpha mu_i).
#   By Frisch-Waugh the sub-block already absorbs the cell covariates Z.
#
# OVERDISPERSION: "conditional" (the only estimator).
#   One alpha per gene from ALL cells, with the mean FIXED at the per-donor
#   Stage 1 fits, so donor slope variance is not absorbed into alpha and then
#   counted a second time in Sigma. Plain MLE (no Cox-Reid: the block-diagonal
#   mean model is too wide for glmGamPoi's adjustment), with a first-order
#   df correction N / (N - sum_d p_d). No shrinkage, so the estimate for a gene
#   does not depend on which other genes share its block.
#
#   The pass-1 fit needs a starting alpha. That start is the pooled estimate
#   (donor baselines in the offset, common context slope), used ONLY as the
#   initial value and then replaced. It is retained, not replaced by something
#   simpler, because the conditional MLE conditions on the pass-1 fitted means:
#   changing the start changes the result, and this start is what the OneK1K
#   B-cell scan was run with. The pooled estimate is no longer offered as a
#   final estimator -- it double counts slope variance and was conservative.
# =============================================================================


#' Stage 1: per-donor negative-binomial extraction
#'
#' Fits, within every donor, a negative-binomial GLM of each gene on the
#' context basis (glmGamPoi), with the overdispersion estimated by the
#' conditional scheme (one alpha per gene, mean fixed at the per-donor fits).
#' Returns the donor-level sufficient statistics consumed by Stage 2.
#'
#' @param x A [delta_input()].
#' @param genes Optional gene IDs to fit (default: all).
#' @param alpha Optional per-gene overdispersion to use INSTEAD of estimating
#'   it: a scalar, a length-G vector, or a donors x genes matrix. Intended for
#'   simulation oracles and sensitivity checks.
#' @param min_cells Donors with fewer cells get no fit.
#' @param min_counts Donor-gene pairs with fewer total counts get no fit.
#' @param free_depth Append a centred log size factor column so the depth
#'   exponent is estimated (diagnostic; default `FALSE` = offset coefficient
#'   fixed at 1).
#' @param conditional_iter Number of conditional-dispersion refits.
#' @param block Block label stored with the result.
#' @param verbose Progress messages.
#' @return An object of class `delta_fit`: `Theta` (K1 x D x G), `V` (list over
#'   donors of K1 x K1 x G arrays), `alpha` (D x G), `ok` (D x G usable
#'   donor-gene fits), `n_cells`, `Mctx` (context second-moment matrix),
#'   `donors`, `gene_ids`, `coord_names`, `settings`.
#' @examples
#' sim <- delta_simulate(n_donors = 30, n_genes = 3, seed = 1)
#' fit <- delta_stage1(sim$input, verbose = FALSE)
#' fit
#' @export
delta_stage1 <- function(x, genes = NULL, alpha = NULL, min_cells = 20L,
                         min_counts = 5L, free_depth = FALSE,
                         conditional_iter = 1L, block = NA_integer_,
                         verbose = TRUE) {
    stopifnot(inherits(x, "delta_input"))
    if (!is.null(genes) && is.numeric(genes)) genes <- rownames(x$counts)[genes]
    gene_ids <- if (is.null(genes)) rownames(x$counts) else genes
    dd <- as_donor_data(x, genes)

    s1 <- .stage1_core(dd, K = x$K, alpha = alpha, min_cells = min_cells,
                       min_counts = min_counts, free_depth = free_depth,
                       conditional_iter = conditional_iter, verbose = verbose)

    # Second-moment matrix of the cell-level design, for the PVE of the random
    # slope. Identity on a rescaled orthogonal-polynomial basis; computed so any
    # user-supplied basis is handled.
    Xc <- cbind(1, x$context)
    Mctx <- crossprod(Xc) / nrow(Xc)
    coord <- c("intercept", colnames(x$context))
    dimnames(Mctx) <- list(coord, coord)
    dimnames(s1$Theta) <- list(coord, names(dd), gene_ids)
    dimnames(s1$alpha) <- dimnames(s1$ok) <- list(names(dd), gene_ids)

    s1$donors <- names(dd)
    s1$gene_ids <- gene_ids
    s1$coord_names <- coord
    s1$n_cells <- vapply(dd, function(z) ncol(z$Y), integer(1))
    s1$Mctx <- Mctx
    s1$block <- block
    s1$settings <- list(dispersion = s1$dispersion, min_cells = min_cells,
                        min_counts = min_counts, free_depth = free_depth,
                        conditional_iter = conditional_iter, K = x$K,
                        cell_covar = x$cell_covar,
                        scale_cell_covar = x$scale_cell_covar)
    class(s1) <- "delta_fit"
    s1
}


# -----------------------------------------------------------------------------
# core algorithm (operates on the per-donor list)
# -----------------------------------------------------------------------------
.stage1_core <- function(donor_data, K, alpha = NULL, min_cells = 20L,
                         min_counts = 5L, free_depth = FALSE,
                         conditional_iter = 1L, verbose = TRUE) {
    D <- length(donor_data); K1 <- K + 1L; G <- nrow(donor_data[[1]]$Y)
    Theta <- array(NA_real_, dim = c(K1, D, G))
    Vlist <- vector("list", D)
    alpha_m <- matrix(NA_real_, D, G)
    ok <- matrix(FALSE, D, G)

    # centre of log(size factor) computed GLOBALLY: per-donor centring would put
    # donor depth back into the intercept coordinate
    logs_center <- if (free_depth)
        mean(unlist(lapply(donor_data, function(dd) log(dd$s)))) else NA_real_

    design_d <- function(dd) {
        Xtil <- if (is.null(dd$Z)) dd$X else cbind(dd$X, dd$Z)
        depth_col <- NA_integer_
        if (free_depth) {
            ls <- log(dd$s) - logs_center
            # a donor at near-constant depth carries no information on xi and
            # would make the Gram matrix singular: skip the column for it only
            if (stats::sd(ls) > 1e-8) {
                Xtil <- cbind(Xtil, log_s = ls)
                depth_col <- ncol(Xtil)
            }
        }
        stopifnot(ncol(Xtil) >= K1,
                  isTRUE(all.equal(unname(dd$X[, 1]), rep(1, nrow(dd$X)))))
        attr(Xtil, "depth_col") <- depth_col
        Xtil
    }

    fit_one <- function(d, alpha_use) {
        dd <- donor_data[[d]]
        if (ncol(dd$Y) < min_cells) return(NULL)
        Xtil <- design_d(dd)
        f <- glmGamPoi::glm_gp(
            as.matrix(dd$Y), design = Xtil, size_factors = FALSE,
            offset = log(dd$s), overdispersion = alpha_use,
            overdispersion_shrinkage = FALSE, do_cox_reid_adjustment = TRUE,
            verbose = FALSE)
        list(Beta = f$Beta, Mu = f$Mu, alpha = f$overdispersions,
             Xtil = Xtil, p = ncol(Xtil), depth_col = attr(Xtil, "depth_col"))
    }

    if (is.null(alpha)) {
        scheme <- "conditional"
        a0 <- .init_dispersion(donor_data, K = K, verbose = verbose)
        if (length(a0) != G)
            stop("initial dispersion has ", length(a0), " values for ", G,
                 " genes.")
    } else {
        scheme <- "fixed"
        a0 <- alpha
    }

    pass <- vector("list", D)
    for (d in seq_len(D)) {
        if (verbose && d %% 50 == 0) message("  stage1 pass1: donor ", d, "/", D)
        pass[[d]] <- fit_one(d, .alpha_for_donor(a0, d, G))
        if (!is.null(pass[[d]])) alpha_m[d, ] <- pass[[d]]$alpha
    }

    if (scheme == "conditional") {
        a_prev <- a0
        for (it in seq_len(max(1L, conditional_iter))) {
            a_new <- .conditional_dispersion(donor_data, pass, verbose = verbose)
            a_new[!is.finite(a_new)] <- a_prev[!is.finite(a_new)]
            if (verbose)
                message(sprintf("  conditional iter %d: median |change| %.1f%%",
                                it, 100 * stats::median(
                                    abs(a_new - a_prev) / pmax(a_prev, 1e-8))))
            for (d in seq_len(D)) {
                pass[[d]] <- fit_one(d, a_new)
                if (!is.null(pass[[d]])) alpha_m[d, ] <- a_new
            }
            a_prev <- a_new
        }
    }

    # xi_d g: departure of the depth exponent from 1 (diagnostic only; already
    # partialled out of Theta and V)
    xi_depth <- matrix(NA_real_, D, G)
    for (d in seq_len(D)) {
        f <- pass[[d]]
        Varr <- array(NA_real_, dim = c(K1, K1, G))
        if (is.null(f)) { Vlist[[d]] <- Varr; next }
        p <- f$p
        Gfl <- (f$Mu / (1 + f$alpha * f$Mu)) %*% .row_outer(f$Xtil)  # G x p^2
        tot <- rowSums(donor_data[[d]]$Y)
        dcol <- f$depth_col
        for (g in seq_len(G)) {
            if (tot[g] < min_counts) next
            Gi <- .safe_solve(matrix(Gfl[g, ], p, p))
            if (is.null(Gi)) next
            Vg <- Gi[seq_len(K1), seq_len(K1), drop = FALSE]
            if (any(!is.finite(Vg)) || min(diag(Vg)) <= 0) next
            Theta[, d, g] <- f$Beta[g, seq_len(K1)]
            Varr[, , g] <- (Vg + t(Vg)) / 2
            ok[d, g] <- TRUE
            if (!is.na(dcol)) xi_depth[d, g] <- f$Beta[g, dcol]
        }
        Vlist[[d]] <- Varr
    }

    list(Theta = Theta, V = Vlist, alpha = alpha_m, ok = ok,
         xi_depth = xi_depth, free_depth = free_depth,
         logs_center = logs_center, K1 = K1, D = D, G = G,
         dispersion = scheme, backend = "glmGamPoi")
}

# alpha may be: length 1, length G (shared across donors), or a D x G matrix.
.alpha_for_donor <- function(a, d, G) {
    if (is.null(a)) return(NULL)
    if (is.matrix(a)) return(as.numeric(a[d, ]))
    if (length(a) == 1L) return(rep(as.numeric(a), G))
    if (length(a) == G) return(as.numeric(a))
    stop("alpha must be length 1, length G, or a D x G matrix.")
}


# -----------------------------------------------------------------------------
# Initial dispersion (pass-1 start only; never the final estimate)
# -----------------------------------------------------------------------------
# One alpha per gene from all cells at once, donor baselines absorbed as a
# per-donor per-gene OFFSET (p stays K + 1 instead of ~980 donor dummies).
# A first-order df correction accounts for the D donor means the offset treats
# as known. Memory: G x N dense counts and offset -- shrink the block if needed.
.init_dispersion <- function(donor_data, K, df_correct = TRUE, pseudo = 0.5,
                             verbose = TRUE) {
    D <- length(donor_data)
    G <- nrow(donor_data[[1]]$Y)
    nd <- vapply(donor_data, function(dd) ncol(dd$Y), integer(1))
    N <- sum(nd)
    Y <- do.call(cbind, lapply(donor_data, `[[`, "Y"))
    ctx <- do.call(rbind, lapply(donor_data, function(dd)
        dd$X[, 2:(K + 1L), drop = FALSE]))
    sv <- unlist(lapply(donor_data, `[[`, "s"), use.names = FALSE)
    stopifnot(ncol(Y) == N, nrow(ctx) == N, length(sv) == N)

    # the pseudo-count keeps log() finite for a donor with no counts for a gene
    rate <- vapply(donor_data, function(dd)
        (rowSums(dd$Y) + pseudo) / (sum(dd$s) + 2 * pseudo), numeric(G))
    rate <- matrix(rate, nrow = G)
    didx <- rep.int(seq_len(D), nd)
    off <- log(rate[, didx, drop = FALSE]) + rep(log(sv), each = G)
    dim(off) <- c(G, N)
    if (any(!is.finite(off))) stop("non-finite offset; check size factors.")

    cd <- as.data.frame(ctx)
    names(cd) <- paste0("ctx", seq_len(K))
    form <- stats::as.formula(paste("~", paste(names(cd), collapse = " + ")))
    .msg(verbose, sprintf("  initial dispersion: %d genes x %d cells", G, N))
    f <- glmGamPoi::glm_gp(Y, design = form, col_data = cd, offset = off,
                           size_factors = FALSE, overdispersion = TRUE,
                           overdispersion_shrinkage = FALSE, verbose = FALSE)
    a <- f$overdispersions
    if (df_correct) {
        den <- N - (K + 1L) - D
        if (den <= 0) warning("too few cells for the donor-mean df correction.")
        else a <- a * (N - (K + 1L)) / den
    }
    a[!is.finite(a) | a < 0] <- 0
    names(a) <- rownames(Y)
    a
}

# -----------------------------------------------------------------------------
# Conditional overdispersion: one alpha per gene, mean fixed at the per-donor
# Stage 1 fits (see the file header).
# -----------------------------------------------------------------------------
.conditional_dispersion <- function(donor_data, pass, df_correct = TRUE,
                                    verbose = TRUE) {
    use <- which(!vapply(pass, is.null, logical(1)))
    if (!length(use)) stop("no donor fits to condition on.")
    G <- nrow(donor_data[[use[1]]]$Y)
    Y <- do.call(cbind, lapply(use, function(d) donor_data[[d]]$Y))
    Mu <- do.call(cbind, lapply(use, function(d) pass[[d]]$Mu))
    if (!identical(dim(Y), dim(Mu)))
        stop("fitted means and counts disagree in shape.")
    Mu[!is.finite(Mu) | Mu < 1e-10] <- 1e-10
    a <- glmGamPoi::overdispersion_mle(Y, Mu, model_matrix = NULL,
                                       do_cox_reid_adjustment = FALSE)$estimate
    N <- ncol(Y)
    p_eff <- sum(vapply(use, function(d) pass[[d]]$p, numeric(1)))
    if (df_correct) {
        if (N - p_eff <= 0) warning("too few cells for the df correction; skipped")
        else a <- a * N / (N - p_eff)
    }
    a[!is.finite(a) | a < 0] <- 0
    .msg(verbose, sprintf(
        "  conditional alpha: %d genes, %d cells, %d donors | median %.4f, IQR [%.4f, %.4f]",
        G, N, length(use), stats::median(a), stats::quantile(a, .25),
        stats::quantile(a, .75)))
    a
}


# =============================================================================
# delta_fit methods and per-gene access
# =============================================================================

#' @export
print.delta_fit <- function(x, ...) {
    cat("<delta_fit>\n")
    cat(sprintf("  %d coordinates (%s) x %d donors x %d genes%s\n", x$K1,
                paste(x$coord_names, collapse = ", "), x$D, x$G,
                if (!is.na(x$block)) sprintf("  [block %d]", x$block) else ""))
    cat(sprintf("  overdispersion: %s\n", x$dispersion))
    cat(sprintf("  usable donor-gene fits: %.1f%%\n", 100 * mean(x$ok)))
    invisible(x)
}

#' @export
summary.delta_fit <- function(object, ...) {
    nd <- colSums(object$ok)
    al <- object$alpha[object$ok]
    cat("<delta_fit> summary\n")
    cat(sprintf("  coordinates : %d  |  donors : %d  |  genes : %d\n",
                object$K1, object$D, object$G))
    cat(sprintf("  usable fits : %.1f%% of donor-gene pairs\n",
                100 * mean(object$ok)))
    cat(sprintf("  donors/gene : median %.0f, range [%d, %d]\n",
                stats::median(nd), min(nd), max(nd)))
    if (length(al))
        cat(sprintf("  overdispersion: median %.3f, IQR [%.3f, %.3f]\n",
                    stats::median(al, na.rm = TRUE),
                    stats::quantile(al, 0.25, na.rm = TRUE),
                    stats::quantile(al, 0.75, na.rm = TRUE)))
    lowa <- sum(apply(object$alpha, 2, stats::median, na.rm = TRUE) < 1e-3,
                na.rm = TRUE)
    if (lowa)
        cat(sprintf("  genes with alpha < 1e-3: %d (Sigma/PVE for these may ",
                    lowa), "absorb cell-level overdispersion)\n", sep = "")
    invisible(list(donors_per_gene = nd, ok_frac = mean(object$ok)))
}

#' Stage 1 statistics for one gene
#'
#' @param fit A `delta_fit`.
#' @param g Gene ID or index.
#' @return A list with `Theta` (K1 x usable donors, donor names as colnames),
#'   `V` (named list of K1 x K1), `donors` (indices), `donor_ids`, `gene_id`.
#' @export
delta_slice <- function(fit, g) {
    if (is.character(g)) g <- match(g, fit$gene_ids)
    if (is.na(g)) stop("gene not found in fit$gene_ids")
    keep <- which(fit$ok[, g])
    Theta <- matrix(fit$Theta[, keep, g], nrow = fit$K1)
    ids <- fit$donors[keep]
    dimnames(Theta) <- list(fit$coord_names, ids)
    V <- lapply(keep, function(d) {
        v <- fit$V[[d]][, , g]
        dimnames(v) <- list(fit$coord_names, fit$coord_names)
        v
    })
    names(V) <- ids
    list(Theta = Theta, V = V, donors = keep, donor_ids = ids,
         gene_id = fit$gene_ids[g])
}

#' Mark implausible donor-gene fits unusable
#'
#' Optional. Marks donor-gene pairs with too few expressing cells, or with
#' implausible precision (`|Theta|/SE > z_max`), as unusable. The gene itself
#' is kept. All criteria are OFF by default: on OneK1K chr22 every large-Theta
#' fit also had a large V, so GLS already down-weighted it.
#'
#' @param fit A `delta_fit`.
#' @param nz Genes x donors matrix of expressing-cell counts
#'   ([delta_expressing()]).
#' @param min_expressing Minimum expressing cells per donor-gene pair.
#' @param z_max,theta_max,v_max Backstop thresholds.
#' @param verbose Report what was removed.
#' @return The `delta_fit` with `ok` updated and a `pruned` matrix added.
#' @export
delta_prune_fit <- function(fit, nz = NULL, min_expressing = 0L, z_max = Inf,
                            theta_max = Inf, v_max = Inf, verbose = TRUE) {
    stopifnot(inherits(fit, "delta_fit"))
    D <- fit$D; G <- fit$G
    bad_theta <- bad_v <- bad_nz <- matrix(FALSE, D, G)
    if (!is.null(nz)) {
        if (!identical(dim(nz), c(G, D)))
            stop("nz must be genes x donors (", G, " x ", D, ").")
        bad_nz <- t(nz < min_expressing) & fit$ok
    }
    for (d in seq_len(D)) {
        Vd <- fit$V[[d]]
        for (g in seq_len(G)) {
            if (!fit$ok[d, g]) next
            th <- fit$Theta[, d, g]; vv <- diag(Vd[, , g])
            if (!all(is.finite(th)) || !all(is.finite(vv)) || min(vv) <= 0) {
                bad_v[d, g] <- TRUE; next
            }
            if (max(abs(th)) > theta_max) bad_theta[d, g] <- TRUE
            if (max(vv) > v_max) bad_v[d, g] <- TRUE
            if (is.finite(z_max) && max(abs(th) / sqrt(vv)) > z_max)
                bad_theta[d, g] <- TRUE
        }
    }
    bad <- bad_theta | bad_v | bad_nz
    fit$ok <- fit$ok & !bad
    fit$pruned <- bad
    if (verbose && any(bad))
        message(sprintf("delta_prune_fit: removed %d donor-gene fit(s) (%.3f%%)",
                        sum(bad), 100 * mean(bad)))
    fit
}
