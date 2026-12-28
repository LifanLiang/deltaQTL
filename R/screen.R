# =============================================================================
# screen.R -- Stage 2 GLS cis screen under the locked Sigma
#
#   S_bb    = sum_d (z_d z_d') kron W_d          (SNP-independent)
#   t_b     = sum_d  z_d kron (W_d Theta_d)      (SNP-independent)
#   S_bg(s) = sum_d G_ds ( z_d kron W_d )        GEMM 1
#   S_gg(s) = sum_d G_ds^2 W_d                   GEMM 2
#   t_g(s)  = sum_d G_ds  W_d Theta_d            GEMM 3
#   Prec    = S_gg - S_bg' S_bb^{-1} S_bg        Frisch-Waugh in the W metric
#
# Tests per SNP, all from one joint GLS fit of the K1 genotype coefficients:
#   dyn     slope coordinates 2..K1 jointly (K1-1 df), main effect free
#           -> the dynamic-eQTL test (primary)
#   joint   all K1 coordinates (K1 df)        -> any genetic effect
#   static  coordinate 1 alone, slopes free   -> main-effect eQTL
#           (the genotype effect at the centre of the context basis)
# =============================================================================


#' Stage 2: GLS cis screen under the locked Sigma
#'
#' Closed-form joint GLS of the K1 genotype coefficients for every variant in
#' the cis window, with the donor covariates profiled out (C++ kernel).
#' Algebraically identical to fitting [delta_beta_vcov()] separately per SNP.
#'
#' @param Theta_g K1 x D Stage 1 estimates (usable donors, named).
#' @param W_list Locked precision weights from [build_W_list()].
#' @param Zmat D x q nuisance design, rows aligned with `Theta_g`.
#' @param Gmat D x S cis dosage matrix (see [cis_dosage()]).
#' @param keep Nuisance coefficient mask.
#' @param check_stage1 Refuse non-finite Theta.
#' @return A list with `beta`, `se`, `Z` (K1 x S), `chisq`, `pval_joint`,
#'   `chisq_dyn`, `pval_dyn`, `pval_context` (K1 x S per-coordinate Wald).
#' @export
delta_stage2 <- function(Theta_g, W_list, Zmat, Gmat, keep = NULL,
                         check_stage1 = TRUE) {
    K1 <- nrow(Theta_g); q <- ncol(Zmat)
    stopifnot(ncol(Theta_g) == nrow(Zmat), nrow(Gmat) == nrow(Zmat),
              length(W_list) == ncol(Theta_g))
    .check_donor_align(Theta_g, Zmat, Gmat, what = "delta_stage2")
    if (check_stage1 && !all(is.finite(Theta_g)))
        stop("delta_stage2: Theta contains non-finite values.")
    ki <- .keep_index(q, K1, keep)
    G <- as.matrix(Gmat)
    r <- screen_cpp(unname(Theta_g), .V_cube(W_list), unname(Zmat),
                    ki$cov_idx, ki$coord_idx, unname(G))
    dn <- list(rownames(Theta_g), colnames(G))
    beta <- r$beta; se <- r$se
    dimnames(beta) <- dimnames(se) <- dn
    Z <- beta / se
    chisq <- as.numeric(r$chisq)
    dyn <- if (is.null(r$dyn)) rep(NA_real_, ncol(G)) else as.numeric(r$dyn)
    list(beta = beta, se = se, Z = Z, chisq = chisq,
         pval_joint = stats::pchisq(chisq, df = K1, lower.tail = FALSE),
         chisq_dyn = dyn,
         pval_dyn = if (K1 >= 2)
             stats::pchisq(dyn, df = K1 - 1L, lower.tail = FALSE) else dyn,
         pval_context = 2 * stats::pnorm(-abs(Z)))
}


#' Full joint GLS for one SNP, with the complete covariance
#'
#' R reference implementation: returns the K1 genotype coefficients and their
#' full K1 x K1 covariance (needed for contrasts), optionally a sandwich
#' covariance that stays valid when the working Sigma is misspecified (e.g. a
#' diagonal Sigma fitted to correlated truth).
#'
#' @param Theta_g,W_list,Zmat,keep As in [delta_stage2()].
#' @param g_vec Length-D genotype dosage.
#' @param robust Sandwich covariance.
#' @return A list with `beta` (named), `Var`, `b` (nuisance), `robust`.
#' @export
delta_beta_vcov <- function(Theta_g, W_list, Zmat, g_vec, keep = NULL,
                            robust = FALSE) {
    K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat); I <- diag(K1)
    if (is.null(keep)) keep <- rep(TRUE, q * K1)
    nb <- sum(keep); P <- nb + K1
    XD <- .Xd_list(Zmat, K1, keep)
    A <- matrix(0, P, P); rhs <- numeric(P); Ad_list <- vector("list", D)
    for (d in seq_len(D)) {
        Ad <- cbind(XD[[d]], g_vec[d] * I); Ad_list[[d]] <- Ad
        AW <- crossprod(Ad, W_list[[d]])
        A <- A + AW %*% Ad
        rhs <- rhs + as.numeric(AW %*% Theta_g[, d])
    }
    Ai <- .safe_solve(A)
    if (is.null(Ai)) return(NULL)
    coefs <- as.numeric(Ai %*% rhs); sel <- (nb + 1):P
    Vfull <- Ai
    if (robust) {
        B <- matrix(0, P, P)
        for (d in seq_len(D)) {
            e <- Theta_g[, d] - as.numeric(Ad_list[[d]] %*% coefs)
            sc <- as.numeric(crossprod(Ad_list[[d]], W_list[[d]] %*% e))
            B <- B + tcrossprod(sc)
        }
        Vfull <- Ai %*% B %*% Ai
    }
    beta <- coefs[sel]; Var <- Vfull[sel, sel, drop = FALSE]
    cn <- rownames(Theta_g)
    if (!is.null(cn)) { names(beta) <- cn; dimnames(Var) <- list(cn, cn) }
    list(beta = beta, Var = Var, b = coefs[seq_len(nb)], robust = robust)
}


#' Contrast of two genotype coefficients
#'
#' Tests `beta_j - beta_k` using the full covariance from [delta_beta_vcov()]
#' or [delta_snp_fit()]. The covariance between coordinates is modelled only to
#' the extent Sigma models it: with the default diagonal Sigma, use
#' `robust = TRUE` when fitting, or an unstructured Sigma, before relying on
#' contrast p-values.
#'
#' @param fit Output of [delta_beta_vcov()] or [delta_snp_fit()].
#' @param j,k Coordinate names or indices.
#' @return Named vector `est`, `se`, `z`, `p`.
#' @export
delta_contrast <- function(fit, j, k) {
    est <- fit$beta[j] - fit$beta[k]
    v <- fit$Var[j, j] + fit$Var[k, k] - 2 * fit$Var[j, k]
    if (!is.finite(v) || v <= 0)
        return(c(est = unname(est), se = NA, z = NA, p = NA))
    se <- sqrt(v); z <- est / se
    c(est = unname(est), se = se, z = unname(z),
      p = unname(2 * stats::pnorm(-abs(z))))
}
