# =============================================================================
# unlock.R -- per-SNP refit of Sigma jointly with the genotype effects
#
# The null lock estimates Sigma with gamma = 0. For a causal SNP, the genotype
# injects donor-varying slope variance (gamma^2 Var(G)) that the null model
# cannot explain, so it is absorbed into Sigma and SE(gamma) is conservative
# ("self-absorption"). The loss compounds for pleiotropic, multi-context
# architectures. Unlocking re-estimates Sigma by REML WITH the genotype in the
# mean model, at one SNP at a time, which matches a one-stage LMM's SE.
#
# Closed form: the unlocked model
#     Theta_d ~ MVN(X_d b + g_d beta, Sigma + V_d)
# is the null-lock model with the genotype appended to Zmat as a covariate that
# loads every coordinate. Its restricted likelihood is therefore exactly
# reml_nll_cpp() on the augmented design (same objective as the original RTMB
# implementation, which integrated out both b and beta), and nulllock_reml()
# is reused unchanged. Point estimates and SEs are then the closed-form GLS
# quantities at the REML Sigma (the lme4 / glmmTMB convention).
#
# STATUS. This is the second pass of the planned two-pass architecture (lock-
# screen genome-wide, then unlock lead candidates). It is OPT-IN: the default
# pipeline is the null lock with adaptive permutation. The unlocked statistics
# are stored alongside the locked ones; no gene-level p-value is derived from
# them, because how to calibrate a selected-then-unlocked statistic is not yet
# settled.
# =============================================================================


#' Unlocked two-stage fit at one SNP
#'
#' Re-estimates Sigma by REML jointly with the nuisance and genotype effects
#' for a single variant, then reports the GLS genotype coefficients at that
#' Sigma.
#'
#' @inheritParams nulllock_reml
#' @param g_vec Length-D genotype dosage of the variant.
#' @param Sigma_init Optional start (e.g. the locked Sigma).
#' @return A list with `beta`, `se`, `Var`, `pval_context`, `pval_joint`,
#'   `pval_dyn`, `Sigma` (unlocked), `conv`, `nll`.
#' @export
delta_unlock_snp <- function(Theta_g, V_list, Zmat, g_vec, keep = NULL,
                             structure = c("diag", "intercept", "unstructured"),
                             Sigma_init = NULL) {
    structure <- match.arg(structure)
    K1 <- nrow(Theta_g); q <- ncol(Zmat)
    if (is.null(keep)) keep <- rep(TRUE, q * K1)
    if (stats::sd(g_vec) < 1e-8) stop("genotype is monomorphic in these donors.")
    Zaug <- cbind(Zmat, .genotype = as.numeric(g_vec))
    if (qr(Zaug)$rank < ncol(Zaug))
        stop("genotype is collinear with the donor covariates.")
    keep_aug <- c(keep, rep(TRUE, K1))

    nl <- nulllock_reml(Theta_g, V_list, Zaug, keep = keep_aug,
                        structure = structure, Sigma_init = Sigma_init)
    W <- build_W_list(nl$Sigma, V_list)
    fit <- delta_beta_vcov(Theta_g, W, Zmat, g_vec, keep = keep)
    if (is.null(fit)) stop("GLS at the unlocked Sigma is singular.")

    se <- sqrt(pmax(diag(fit$Var), 0))
    z <- fit$beta / se
    Prec <- .safe_solve(fit$Var)
    chisq <- if (is.null(Prec)) NA_real_
             else as.numeric(t(fit$beta) %*% Prec %*% fit$beta)
    dyn <- NA_real_
    if (K1 >= 2) {
        Vs <- fit$Var[-1, -1, drop = FALSE]; Vsi <- .safe_solve(Vs)
        if (!is.null(Vsi)) {
            bs <- fit$beta[-1]
            dyn <- as.numeric(t(bs) %*% Vsi %*% bs)
        }
    }
    list(beta = fit$beta, se = se, Var = fit$Var,
         pval_context = 2 * stats::pnorm(-abs(z)),
         pval_joint = stats::pchisq(chisq, df = K1, lower.tail = FALSE),
         pval_dyn = if (K1 >= 2)
             stats::pchisq(dyn, df = K1 - 1L, lower.tail = FALSE) else NA_real_,
         Sigma = nl$Sigma, conv = nl$conv, nll = nl$nll)
}


#' Unlocked refit of the lead variants of one gene
#'
#' Refits the `n_lead` variants with the smallest nominal p for `test`.
#'
#' @inheritParams delta_unlock_snp
#' @param Gmat D x S cis dosage.
#' @param p_nominal Length-S nominal p-values used to rank variants.
#' @param n_lead Number of variants to refit.
#' @param Sigma_lock Locked Sigma (warm start).
#' @return A data frame, one row per refitted variant.
#' @export
delta_unlock_gene <- function(Theta_g, V_list, Zmat, Gmat, p_nominal,
                              keep = NULL, n_lead = 10L, structure = "diag",
                              Sigma_lock = NULL) {
    ord <- order(p_nominal, na.last = NA)
    ord <- ord[seq_len(min(n_lead, length(ord)))]
    cn <- rownames(Theta_g)
    rows <- lapply(ord, function(s) {
        r <- tryCatch(delta_unlock_snp(Theta_g, V_list, Zmat, Gmat[, s],
                                       keep = keep, structure = structure,
                                       Sigma_init = Sigma_lock),
                      error = function(e) e)
        d <- data.frame(variant_id = colnames(Gmat)[s],
                        p_nominal = p_nominal[s], stringsAsFactors = FALSE)
        if (inherits(r, "error")) {
            d$unlock_status <- "error"; d$unlock_message <- conditionMessage(r)
            return(d)
        }
        d$unlock_status <- "ok"; d$unlock_message <- NA_character_
        for (k in seq_along(cn)) {
            d[[paste0("beta_", cn[k], "_unlocked")]] <- r$beta[k]
            d[[paste0("se_", cn[k], "_unlocked")]] <- r$se[k]
            d[[paste0("p_", cn[k], "_unlocked")]] <- r$pval_context[k]
        }
        d$p_joint_unlocked <- r$pval_joint
        d$p_dyn_unlocked <- r$pval_dyn
        for (k in seq_along(cn))
            d[[paste0("sigma_", cn[k], "_unlocked")]] <- r$Sigma[k, k]
        d$conv_unlocked <- r$conv
        d
    })
    .bind_rows_fill(rows)
}
