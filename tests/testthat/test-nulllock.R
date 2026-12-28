test_that("closed-form REML objective matches a brute-force implementation", {
    s <- sim_stage2(D = 60, q = 2)
    keep <- c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)   # covariate: main effect only
    Sg <- diag(c(0.2, 0.05, 0.01))
    ki <- deltaQTL:::.keep_index(2, 3, keep)
    v_cpp <- deltaQTL:::reml_nll_cpp(Sg, unname(s$Theta), deltaQTL:::.V_cube(s$V),
                                     unname(s$Z), ki$cov_idx, ki$coord_idx)
    expect_equal(v_cpp, as.numeric(reml_nll_R(Sg, s$Theta, s$V, s$Z, keep)),
                 tolerance = 1e-10)
})

test_that("analytic gradient agrees with finite differences", {
    s <- sim_stage2(D = 60)
    expect_silent(nulllock_reml(s$Theta, s$V, s$Z, structure = "diag",
                                check_grad = TRUE))
})

test_that("null lock recovers Sigma and supports all structures", {
    s <- sim_stage2(D = 600, Sigma = diag(c(0.3, 0.1, 0.05)), seed = 3)
    lk <- nulllock_reml(s$Theta, s$V, s$Z)
    expect_equal(unname(diag(lk$Sigma)), c(0.3, 0.1, 0.05), tolerance = 0.25)
    expect_identical(dimnames(lk$Sigma), list(rownames(s$Theta), rownames(s$Theta)))
    li <- nulllock_reml(s$Theta, s$V, s$Z, structure = "intercept")
    expect_equal(sum(li$Sigma[-1, -1]), 0)
    lu <- nulllock_reml(s$Theta, s$V, s$Z, structure = "unstructured")
    expect_true(lu$nll <= lk$nll + 1e-6)        # nested: diag within unstructured
})

test_that("misaligned donors are refused", {
    s <- sim_stage2(D = 40)
    Zbad <- s$Z[rev(rownames(s$Z)), ]
    expect_error(nulllock_reml(s$Theta, s$V, Zbad), "ORDER")
})
