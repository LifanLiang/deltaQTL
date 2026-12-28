test_that("GEMM/Schur screen equals per-SNP joint GLS", {
    s <- sim_stage2(D = 80, beta = c(0.3, 0.2, 0))
    keep <- c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)
    lk <- nulllock_reml(s$Theta, s$V, s$Z, keep = keep)
    W <- build_W_list(lk$Sigma, s$V)
    sc <- delta_stage2(s$Theta, W, s$Z, s$G, keep = keep)
    for (j in seq_len(ncol(s$G))) {
        mf <- delta_beta_vcov(s$Theta, W, s$Z, s$G[, j], keep = keep)
        expect_equal(unname(sc$beta[, j]), unname(mf$beta), tolerance = 1e-8)
        expect_equal(unname(sc$se[, j]^2), unname(diag(mf$Var)), tolerance = 1e-8)
    }
    expect_identical(rownames(sc$beta), rownames(s$Theta))
    expect_identical(colnames(sc$beta), colnames(s$G))
})

test_that("with every covariate interacting, the screen ignores genotype residualisation", {
    s <- sim_stage2(D = 80)
    W <- build_W_list(nulllock_reml(s$Theta, s$V, s$Z)$Sigma, s$V)
    a <- delta_stage2(s$Theta, W, s$Z, s$G)
    Gr <- deltaQTL:::.resid_genotype(s$G, s$Z); dimnames(Gr) <- dimnames(s$G)
    b <- delta_stage2(s$Theta, W, s$Z, Gr)
    expect_equal(a$pval_dyn, b$pval_dyn, tolerance = 1e-10)
    expect_equal(a$pval_joint, b$pval_joint, tolerance = 1e-10)
})

test_that("contrast uses the full covariance", {
    s <- sim_stage2(D = 80, beta = c(0, 0.4, 0))
    W <- build_W_list(nulllock_reml(s$Theta, s$V, s$Z)$Sigma, s$V)
    f <- delta_beta_vcov(s$Theta, W, s$Z, s$G[, 1])
    ct <- delta_contrast(f, "pt_1", "pt_2")
    v <- f$Var["pt_1", "pt_1"] + f$Var["pt_2", "pt_2"] - 2 * f$Var["pt_1", "pt_2"]
    expect_equal(unname(ct["se"]), sqrt(v))
    fr <- delta_beta_vcov(s$Theta, W, s$Z, s$G[, 1], robust = TRUE)
    expect_true(isTRUE(fr$robust))
})
