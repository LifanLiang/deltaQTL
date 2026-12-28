test_that("permutations are reproducible and leave the caller's RNG alone", {
    s <- sim_stage2(D = 60)
    W <- build_W_list(nulllock_reml(s$Theta, s$V, s$Z)$Sigma, s$V)
    set.seed(99); before <- runif(1); set.seed(99)
    a <- delta_permute(s$Theta, W, s$Z, s$G, nperm = 50, seed = 5)
    after <- runif(1)
    expect_identical(before, after)
    b <- delta_permute(s$Theta, W, s$Z, s$G, nperm = 50, seed = 5)
    expect_identical(a$min_p, b$min_p)
    expect_identical(rownames(a$min_p), c(rownames(s$Theta), "joint", "dyn"))
})

test_that("adaptive scheme stops on null genes and extends on strong signals", {
    sn <- sim_stage2(D = 80, seed = 2)
    W <- build_W_list(nulllock_reml(sn$Theta, sn$V, sn$Z)$Sigma, sn$V)
    pn <- delta_permute_adaptive(sn$Theta, W, sn$Z, sn$G, nperm_first = 100,
                                 nperm_max = 400, seed = 1)
    ss <- sim_stage2(D = 80, beta = c(0.6, 0.6, 0.4), seed = 2)
    Ws <- build_W_list(nulllock_reml(ss$Theta, ss$V, ss$Z)$Sigma, ss$V)
    ps <- delta_permute_adaptive(ss$Theta, Ws, ss$Z, ss$G, nperm_first = 100,
                                 nperm_max = 400, seed = 1)
    expect_equal(ps$n_perm, 400)
    expect_equal(unname(ps$p_emp["dyn"]), 1 / 401)
    # empirical p formula
    expect_equal(unname(pn$p_emp["joint"]),
                 (1 + sum(pn$null["joint", ] <= pn$observed["joint"])) / (1 + pn$n_perm))
    expect_true(all(c("dyn", "joint", "static") %in% names(pn$p_beta)))
})
