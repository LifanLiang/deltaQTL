# =============================================================================
# nulllock.R -- REML for Sigma under the no-genotype null, closed form
#
#   Theta_d ~ MVN(X_d b, Sigma + V_d),   X_d = t(kronecker(z_d, I_K1)[keep, ])
#
# The marginal is Gaussian, so b is profiled out exactly and the restricted
# log-likelihood has a closed form (src/delta_kernels.cpp):
#   -2 logL_R = sum_d log|Sigma + V_d| + log|A| + sum_d r_d' W_d r_d + const
# No automatic differentiation or Laplace integral is needed. The objective
# (including the 2*pi constant) equals the RTMB objective of the original
# reference implementation, so nll values and LRTs stay comparable.
#
# Sigma is estimated ONCE per gene and then locked: the cis screen and every
# permutation replicate reuse W_d = (Sigma + V_d)^{-1}.
# =============================================================================


# -----------------------------------------------------------------------------
# Sigma parameterisations
# A spec is list(name, npar, init(Sigma0) -> par, unpack(par) -> Sigma).
# -----------------------------------------------------------------------------
.sigma_spec <- function(structure = c("diag", "intercept", "unstructured"), K1) {
    structure <- match.arg(structure)

    # donor random INTERCEPT only: context slopes are given zero biological
    # variance. Used as the miscalibrated comparator and for the LRT of slope
    # variance; coordinate 1 is the intercept.
    if (structure == "intercept") {
        return(list(
            name = "intercept", npar = 1L,
            init = function(S0) log(max(S0[1, 1], 1e-6)),
            unpack = function(par) {
                S <- matrix(0, K1, K1); S[1, 1] <- exp(par[1]); S
            }))
    }
    # DEFAULT: every coordinate gets its own biological variance; no biological
    # cross-coordinate covariance. W_d is still not diagonal, because V_d carries
    # the sampling correlation between coordinates.
    if (structure == "diag") {
        return(list(
            name = "diag", npar = as.integer(K1),
            init = function(S0) log(pmax(diag(S0), 1e-6)),
            unpack = function(par) {
                S <- matrix(0, K1, K1); diag(S) <- exp(par[seq_len(K1)]); S
            }))
    }
    # unstructured via log-Cholesky; needed for well-calibrated contrast tests
    list(
        name = "unstructured", npar = as.integer(K1 * (K1 + 1) / 2),
        init = function(S0) {
            L <- t(chol(psd_project(S0)))
            out <- numeric(K1 * (K1 + 1) / 2); idx <- 1L
            for (j in seq_len(K1)) for (i in j:K1) {
                out[idx] <- if (i == j) log(L[i, j]) else L[i, j]
                idx <- idx + 1L
            }
            out
        },
        unpack = function(par) {
            L <- matrix(0, K1, K1); idx <- 1L
            for (j in seq_len(K1)) for (i in j:K1) {
                L[i, j] <- if (i == j) exp(par[idx]) else par[idx]
                idx <- idx + 1L
            }
            L %*% t(L)
        })
}


# -----------------------------------------------------------------------------
# Guard against a diverged Stage 1 fit reaching Stage 2
# -----------------------------------------------------------------------------
# A diverged fit has an implausible magnitude AND false precision; a large z
# alone is legitimate for highly expressed genes (ribosomal proteins), so both
# are required.
.check_stage1 <- function(Theta_g, V_list, z_max = 50, theta_floor = 50,
                          what = "Stage 2") {
    if (!all(is.finite(Theta_g)))
        stop(what, ": Theta contains non-finite values. Subset to usable donors ",
             "(fit$ok) before calling.")
    se <- vapply(V_list, function(V) {
        if (!all(is.finite(V))) return(rep(NA_real_, nrow(Theta_g)))
        d <- diag(V)
        if (min(d) <= 0) return(rep(NA_real_, nrow(Theta_g)))
        sqrt(d)
    }, numeric(nrow(Theta_g)))
    se <- matrix(se, nrow = nrow(Theta_g))
    if (anyNA(se))
        stop(what, ": V_d is non-finite or has a non-positive diagonal for ",
             sum(apply(is.na(se), 2, any)), " donor(s).")
    z <- abs(Theta_g) / se
    bad <- abs(Theta_g) > theta_floor & z > z_max
    if (any(bad)) {
        k <- which(bad, arr.ind = TRUE)[1, ]
        stop(what, ": donor ", k[2], " coordinate ", k[1], " has |Theta| = ",
             signif(abs(Theta_g[k[1], k[2]]), 4), " with |Theta|/SE = ",
             signif(z[k[1], k[2]], 4), " -- a diverged Stage 1 fit (", sum(bad),
             " such donor-coordinate pair(s)).")
    }
    invisible(TRUE)
}


#' Null lock: REML estimate of the between-donor covariance Sigma
#'
#' Estimates Sigma for one gene under the no-genotype null by maximising the
#' closed-form restricted likelihood (C++ objective; analytic gradient for the
#' diagonal structure). The warm start is the residual covariance after an OLS
#' sweep of Theta on the nuisance design, minus the median sampling covariance.
#' Extra starts are tried only if the first optimum fails a KKT check.
#'
#' @param Theta_g K1 x D Stage 1 estimates (usable donors only).
#' @param V_list Length-D list of K1 x K1 sampling covariances.
#' @param Zmat D x q nuisance design (intercept first).
#' @param keep Logical mask over the q * K1 nuisance coefficients.
#' @param structure `"diag"` (default), `"intercept"`, or `"unstructured"`.
#' @param Sigma_init Optional starting Sigma.
#' @param lower,upper Bounds for the log-scale variance parameters.
#' @param retry Try extra starts when the first optimum looks suspect.
#' @param check_stage1 Refuse diverged Stage 1 fits.
#' @param check_grad Compare the analytic gradient with finite differences.
#' @param control Passed to [stats::nlminb()].
#' @return A list with `Sigma`, `b` (GLS nuisance estimate), `bcov`,
#'   `structure`, `npar`, `conv` (nlminb code), `nll`, `message`.
#' @export
nulllock_reml <- function(Theta_g, V_list, Zmat, keep = NULL,
                          structure = c("diag", "intercept", "unstructured"),
                          Sigma_init = NULL, lower = -20, upper = 20,
                          retry = TRUE, check_stage1 = TRUE, check_grad = FALSE,
                          control = list(iter.max = 1000L, eval.max = 2000L,
                                         rel.tol = 1e-10)) {
    structure <- match.arg(structure)
    K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
    stopifnot(ncol(Theta_g) == nrow(Zmat), length(V_list) == D)
    .check_donor_align(Theta_g, Zmat, what = "nulllock_reml")
    if (check_stage1) .check_stage1(Theta_g, V_list, what = "nulllock_reml")
    ki <- .keep_index(q, K1, keep)
    Vc <- .V_cube(V_list)
    spec <- .sigma_spec(structure, K1)
    Th <- unname(Theta_g); Zm <- unname(Zmat)

    if (is.null(Sigma_init)) {
        # MEDIAN of V, not mean: one donor with diag(V) ~ 1e12 (about 1 in 1e4
        # donor-gene fits, harmless to GLS itself) would drag a mean to ~1e9
        Vbar <- apply(Vc, c(1, 2), stats::median)
        TT <- t(Th)
        S0 <- tryCatch({
            R <- TT - Zm %*% qr.solve(Zm, TT)
            crossprod(R) / max(1, D - q) - Vbar
        }, error = function(e) stats::var(TT) - Vbar)
        Sigma_init <- psd_project(S0 + diag(1e-8, K1))
    }

    obj <- function(par) {
        S <- tryCatch(spec$unpack(par), error = function(e) NULL)
        if (is.null(S) || !all(is.finite(S))) return(1e12)
        v <- reml_nll_cpp(S, Th, Vc, Zm, ki$cov_idx, ki$coord_idx)
        if (!is.finite(v)) 1e12 else v
    }

    # analytic gradient (diagonal Sigma only); finite differences stop early
    # near the variance floor because the difference becomes one-sided
    grd <- NULL
    if (spec$name == "diag") {
        grd <- function(par) {
            r <- reml_diag_obj_grad_cpp(par, Th, Vc, Zm, ki$cov_idx, ki$coord_idx)
            if (!isTRUE(r$ok)) return(rep(0, length(par)))
            as.numeric(r$grad)
        }
        if (isTRUE(check_grad)) {
            p0 <- spec$init(Sigma_init)
            fd <- vapply(seq_along(p0), function(i) {
                h <- 1e-5 * max(1, abs(p0[i])); pp <- pm <- p0
                pp[i] <- pp[i] + h; pm[i] <- pm[i] - h
                (obj(pp) - obj(pm)) / (2 * h)
            }, numeric(1))
            rel <- max(abs(grd(p0) - fd) / pmax(abs(fd), 1))
            if (rel > 1e-3) {
                warning("analytic gradient disagrees with finite differences ",
                        "(max rel ", signif(rel, 3), "); falling back to FD.")
                grd <- NULL
            }
        }
    }

    run <- function(init) {
        p0 <- spec$init(init)
        lo <- rep(-Inf, length(p0)); up <- rep(Inf, length(p0))
        if (spec$name == "unstructured") {
            idx <- 1L
            for (j in seq_len(K1)) for (i in j:K1) {
                if (i == j) { lo[idx] <- lower; up[idx] <- upper }
                idx <- idx + 1L
            }
        } else {
            lo[] <- lower; up[] <- upper
        }
        if (is.null(grd))
            stats::nlminb(p0, obj, lower = lo, upper = up, control = control)
        else
            stats::nlminb(p0, obj, gradient = grd, lower = lo, upper = up,
                          control = control)
    }

    opt <- tryCatch(run(Sigma_init), error = function(e) NULL)

    # At a lower bound KKT requires gradient >= 0; a variance AT the bound is
    # usually the right answer (most genes have a genuinely zero slope
    # variance), so only a KKT violation triggers the extra starts.
    suspect <- function(o) {
        if (is.null(o) || !is.finite(o$objective)) return(TRUE)
        if (!identical(as.integer(o$convergence), 0L)) return(TRUE)
        if (is.null(grd)) return(FALSE)
        g0 <- tryCatch(grd(o$par), error = function(e) NULL)
        if (is.null(g0) || !all(is.finite(g0))) return(TRUE)
        atlo <- abs(o$par - lower) < 1e-6
        athi <- abs(o$par - upper) < 1e-6
        free <- !atlo & !athi
        tol_g <- 1e-4 * max(1, abs(o$objective))
        any(abs(g0[free]) > tol_g) || any(g0[atlo] < -tol_g) ||
            any(g0[athi] > tol_g)
    }
    if (retry && suspect(opt)) {
        alts <- list(psd_project(diag(pmax(diag(Sigma_init), 1e-6), K1)),
                     psd_project(diag(mean(diag(Sigma_init)) + 1e-4, K1)),
                     psd_project(diag(1e-4, K1)))
        for (S0 in alts) {
            o <- tryCatch(run(S0), error = function(e) NULL)
            if (is.null(o) || !is.finite(o$objective)) next
            if (is.null(opt) || o$objective < opt$objective - 1e-10) opt <- o
        }
    }
    if (is.null(opt)) stop("closed-form REML failed to start.")

    Sigma <- as.matrix(spec$unpack(opt$par))
    dimnames(Sigma) <- list(rownames(Theta_g), rownames(Theta_g))
    ft <- reml_fit_cpp(Sigma, Th, Vc, Zm, ki$cov_idx, ki$coord_idx)
    list(Sigma = Sigma,
         b = if (isTRUE(ft$ok)) as.numeric(ft$b) else rep(NA_real_, ki$nb),
         bcov = if (isTRUE(ft$ok)) ft$bcov else NULL,
         structure = spec$name, npar = spec$npar,
         conv = as.integer(opt$convergence), nll = opt$objective,
         message = opt$message)
}

#' Locked precision weights
#'
#' @param Sigma K1 x K1 between-donor covariance.
#' @param V_list List of K1 x K1 sampling covariances.
#' @return List of W_d = (Sigma + V_d)^{-1}.
#' @export
build_W_list <- function(Sigma, V_list)
    lapply(V_list, function(Vd) .safe_solve(Sigma + Vd))


#' Summaries of a locked Sigma
#'
#' * `sigma_<coord>`: diagonal of Sigma.
#' * `pve_slope`: share of between-donor expression variance not due to the
#'   baseline, `1 - Sigma_11 M_11 / tr(Sigma M)`, with `M` the context
#'   second-moment matrix. `NA` when every variance sits at the floor.
#' * `pve_<coord>`: per-slope share of `tr(Sigma M)`.
#' * `ratio_<coord>`: `Sigma_kk * sum_d V_dk^-2 / sum_d V_dk^-1`. The
#'   intercept-only model's test-statistic inflation for that slope is
#'   `1 + ratio` (it depends on slope variance relative to SAMPLING variance,
#'   which PVE does not capture).
#'
#' @param Sigma Locked Sigma.
#' @param V_list Sampling covariances of the usable donors.
#' @param M Context second-moment matrix (`fit$Mctx`); identity if `NULL`.
#' @return Named numeric vector.
#' @export
sigma_summary <- function(Sigma, V_list, M = NULL) {
    S <- as.matrix(Sigma); k1 <- nrow(S)
    cn <- rownames(S); if (is.null(cn)) cn <- paste0("coord", seq_len(k1))
    if (is.null(M) || !identical(dim(M), dim(S))) M <- diag(k1)
    M <- unname(as.matrix(M)); S0 <- unname(S)
    fl <- diag(S0) < 1e-8
    tr <- sum(diag(S0 %*% M))
    out <- c(pve_slope = if (all(fl) || !(tr > 0)) NA_real_
             else 1 - S0[1, 1] * M[1, 1] / tr)
    for (k in seq_len(k1)[-1]) {
        vk <- vapply(V_list, function(v) v[k, k], numeric(1))
        vk <- vk[is.finite(vk) & vk > 0]
        out[paste0("pve_", cn[k])] <- if (tr > 0)
            (S0[k, , drop = FALSE] %*% M[, k, drop = FALSE])[1, 1] / tr
            else NA_real_
        out[paste0("ratio_", cn[k])] <- if (length(vk) && !fl[k])
            S0[k, k] * sum(vk^-2) / sum(vk^-1) else 0
    }
    out[paste0("sigma_", cn)] <- diag(S0)
    out
}
