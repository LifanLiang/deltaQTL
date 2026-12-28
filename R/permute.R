# =============================================================================
# permute.R -- gene-level permutation p-values under the null lock
#
# Donor -> genotype permutation of the WHOLE cis window (LD preserved). Under
# the lock, Sigma needs no re-estimation: W_d, Zmat and Theta are untouched by
# a genotype permutation, so the SNP-independent blocks are built once and only
# the three GEMMs and per-SNP solves are repeated (src/delta_kernels.cpp).
#
# Genotypes are residualised on Zmat before permuting, so permuting does not
# destroy the real genotype <-> covariate correlation. With every covariate
# interacting with every coordinate (the default keep), the GLS statistic is
# invariant to that residualisation, so the observed statistic is unchanged.
# The observed statistic used for the permutation p-value is computed from the
# SAME residualised genotypes (identity permutation), so observed and null are
# computed identically whatever `keep` is.
#
# Gene-level statistic: min p over the cis window, per test. Reported as an
# empirical p, (1 + #null <= obs) / (1 + B), and a FastQTL-style p from a beta
# distribution fitted to the null min-p.
#
# ADAPTIVE (default): nperm_first replicates; if fewer than k_stop null min-p
# values reach the observed one for `adaptive_test`, extend to nperm_max. Genes
# that stop early have p > ~k_stop / nperm_first and are already well estimated.
# =============================================================================

.TESTS <- c("dyn", "joint", "static")

.resid_genotype <- function(Gmat, Zmat) {
    G <- as.matrix(Gmat)
    G - Zmat %*% solve(crossprod(Zmat), crossprod(Zmat, G))
}


#' Permutation replicates of the cis screen
#'
#' Runs `nperm` donor -> genotype permutations of the whole cis window and
#' returns, per replicate, the minimum p over variants for every coordinate,
#' the joint test and the dynamic test, plus calibration diagnostics
#' (per-replicate rejection rates at `alphas` and a KS test of p-values at one
#' random probe SNP per replicate).
#'
#' Permutations are generated in R from `seed` with the caller's RNG state
#' restored afterwards, so a run is exactly reproducible.
#'
#' @inheritParams delta_stage2
#' @param nperm Number of replicates.
#' @param alphas Levels for the rejection-rate diagnostic.
#' @param resid_z Residualise genotypes on `Zmat` before permuting.
#' @param seed Integer seed (`NULL`: use the current RNG stream).
#' @return A list with `min_p` ((K1 + 2) x nperm: coordinates, joint, dyn),
#'   `typeI`, `se`, `ks_p`, `nperm`, `alphas`.
#' @export
delta_permute <- function(Theta_g, W_list, Zmat, Gmat, keep = NULL,
                          nperm = 1000L, alphas = 0.05, resid_z = TRUE,
                          seed = NULL) {
    K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
    stopifnot(nrow(Gmat) == D)
    ki <- .keep_index(q, K1, keep)
    G <- if (resid_z) .resid_genotype(Gmat, Zmat) else as.matrix(Gmat)
    G <- unname(G)

    draw <- function() {
        perms <- t(vapply(seq_len(nperm), function(b) sample.int(D), integer(D)))
        probe <- sample.int(ncol(G), nperm, replace = TRUE)
        list(perms = perms, probe = probe)
    }
    rp <- if (is.null(seed)) draw() else .with_seed(seed, draw())
    perms <- matrix(rp$perms, nrow = nperm)

    r <- permute_cpp(unname(Theta_g), .V_cube(W_list), unname(Zmat),
                     ki$cov_idx, ki$coord_idx, G, perms, as.numeric(alphas),
                     as.integer(rp$probe))

    cn <- rownames(Theta_g)
    if (length(cn) != K1) cn <- paste0("coord", seq_len(K1))
    cn <- c(cn, "joint")
    rate <- array(NA_real_, c(K1 + 1L, length(alphas), nperm))
    for (b in seq_len(nperm)) for (a in seq_along(alphas))
        rate[, a, b] <- r$rej[, a, b] / pmax(r$ntest[, b], 1L)
    typeI <- apply(rate, c(1, 2), mean)
    se <- apply(rate, c(1, 2), function(v) stats::sd(v) / sqrt(length(v)))
    typeI <- matrix(typeI, nrow = K1 + 1L); se <- matrix(se, nrow = K1 + 1L)
    dimnames(typeI) <- dimnames(se) <- list(cn, paste0("alpha_", alphas))
    ks <- vapply(seq_len(K1 + 1L), function(i) {
        p <- r$p_probe[i, ]; p <- p[is.finite(p)]
        if (length(p) > 20L)
            suppressWarnings(stats::ks.test(p, "punif")$p.value) else NA_real_
    }, numeric(1))
    names(ks) <- cn
    min_p <- r$min_p
    rownames(min_p) <- cn
    min_p <- rbind(min_p, dyn = as.numeric(r$min_p_dyn))
    list(min_p = min_p, typeI = typeI, se = se, ks_p = ks, nperm = nperm,
         alphas = alphas)
}

# null min-p per reported test: dyn, joint, static (= coordinate 1)
.null_tests <- function(min_p) {
    rbind(dyn = min_p["dyn", ], joint = min_p["joint", ], static = min_p[1, ])
}

# observed gene-level min p per test from a screen result
.observed_tests <- function(sc) {
    p <- list(dyn = sc$pval_dyn, joint = sc$pval_joint,
              static = sc$pval_context[1, ])
    vapply(p, function(x) suppressWarnings(min(x, na.rm = TRUE)), numeric(1))
}

# FastQTL-style beta fit to the null min-p (method of moments start, MLE).
.beta_fit <- function(null) {
    x <- null[is.finite(null) & null > 0 & null < 1]
    if (length(x) < 50L) return(c(a = NA_real_, b = NA_real_))
    m <- mean(x); v <- stats::var(x); k <- m * (1 - m) / v - 1
    a0 <- max(m * k, 1e-3); b0 <- max((1 - m) * k, 1e-3)
    o <- tryCatch(stats::optim(log(c(a0, b0)), function(q)
        -sum(stats::dbeta(x, exp(q[1]), exp(q[2]), log = TRUE))),
        error = function(e) NULL)
    ab <- if (is.null(o)) c(a0, b0) else exp(o$par)
    c(a = ab[1], b = ab[2])
}


#' Adaptive gene-level permutation p-values
#'
#' Runs [delta_permute()] for `nperm_first` replicates and, when fewer than
#' `k_stop` null minimum p-values for `adaptive_test` reach the observed one,
#' extends to `nperm_max` with an independent seed. Reports, for every test in
#' `dyn`, `joint`, `static`: the observed min p, the empirical permutation p
#' and the beta-approximated p.
#'
#' @inheritParams delta_permute
#' @param adaptive Use the adaptive scheme; `FALSE` runs `nperm_max` directly.
#' @param nperm_first,nperm_max Replicates in the first stage and in total.
#' @param k_stop Exceedance count at which the first stage is enough.
#' @param adaptive_test Test that drives the stopping rule.
#' @param seed Integer seed for the first stage; the extension uses `seed + 1`.
#' @return A list with `observed`, `p_emp`, `p_beta` (named by test),
#'   `beta_shape` (2 x tests), `n_perm`, `null` (tests x n_perm min-p matrix).
#' @export
delta_permute_adaptive <- function(Theta_g, W_list, Zmat, Gmat, keep = NULL,
                                   adaptive = TRUE, nperm_first = 1000L,
                                   nperm_max = 10000L, k_stop = 10L,
                                   adaptive_test = c("dyn", "joint", "static"),
                                   resid_z = TRUE, seed = 1L) {
    adaptive_test <- match.arg(adaptive_test)
    G_used <- if (resid_z) .resid_genotype(Gmat, Zmat) else as.matrix(Gmat)
    dimnames(G_used) <- dimnames(Gmat)
    obs <- .observed_tests(delta_stage2(Theta_g, W_list, Zmat, G_used, keep))

    B1 <- if (adaptive) min(nperm_first, nperm_max) else nperm_max
    # G_used is already residualised: resid_z = FALSE avoids doing it twice
    pm <- delta_permute(Theta_g, W_list, Zmat, G_used, keep = keep, nperm = B1,
                        resid_z = FALSE, seed = seed)
    nm <- .null_tests(pm$min_p)
    if (adaptive && B1 < nperm_max &&
        sum(nm[adaptive_test, ] <= obs[adaptive_test]) < k_stop) {
        pm2 <- delta_permute(Theta_g, W_list, Zmat, G_used, keep = keep,
                             nperm = nperm_max - B1, resid_z = FALSE,
                             seed = seed + 1L)
        nm <- cbind(nm, .null_tests(pm2$min_p))
    }
    B <- ncol(nm)
    p_emp <- vapply(.TESTS, function(tt)
        (1 + sum(nm[tt, ] <= obs[[tt]])) / (1 + B), numeric(1))
    shape <- vapply(.TESTS, function(tt) .beta_fit(nm[tt, ]), numeric(2))
    rownames(shape) <- c("a", "b")
    p_beta <- vapply(.TESTS, function(tt) {
        if (is.finite(shape["a", tt]))
            stats::pbeta(obs[[tt]], shape["a", tt], shape["b", tt])
        else NA_real_
    }, numeric(1))
    list(observed = obs, p_emp = p_emp, p_beta = p_beta, beta_shape = shape,
         n_perm = B, null = nm)
}
