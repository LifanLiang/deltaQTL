test_that("unlocked REML equals brute-force REML on the augmented design", {
    s <- sim_stage2(D = 60, q = 1, beta = c(0.3, 0.3, 0), seed = 4)
    Z <- s$Z[, 1, drop = FALSE]; g <- s$G[, 1]
    un <- delta_unlock_snp(s$Theta, s$V, Z, g, structure = "diag")
    Zaug <- cbind(Z, g)
    bf <- optim(log(diag(un$Sigma)) + 0.3, function(lv)
        reml_nll_R(diag(exp(lv)), s$Theta, s$V, Zaug, rep(TRUE, 6)),
        method = "BFGS", control = list(reltol = 1e-12))
    expect_equal(un$nll, bf$value, tolerance = 1e-6)
})

test_that("unlocked SE matches a one-stage LMM; locked SE is conservative", {
    skip_if_not_installed("lme4")
    skip_on_cran()
    set.seed(7)
    D <- 60; G <- rbinom(D, 2, 0.3)
    Sig <- diag(c(0.8, 0.6, 0.6))
    ratio_u <- ratio_l <- numeric(4)
    for (i in 1:4) {
        Th <- matrix(NA, 3, D); V <- vector("list", D); cl <- vector("list", D)
        for (d in 1:D) {
            n <- 200; x1 <- rnorm(n); x2 <- rnorm(n)
            re <- MASS::mvrnorm(1, rep(0, 3), Sig)
            y <- 0.5 * G[d] + re[1] + (1 + re[2]) * x1 +
                (0.5 + 0.5 * G[d] + re[3]) * x2 + rnorm(n)
            f <- lm(y ~ x1 + x2); Th[, d] <- coef(f); V[[d]] <- unname(vcov(f))
            cl[[d]] <- data.frame(y, x1, x2, G = G[d], donor = d)
        }
        dimnames(Th) <- list(c("intercept", "x1", "x2"), paste0("D", 1:D))
        names(V) <- colnames(Th)
        Z <- matrix(1, D, 1, dimnames = list(colnames(Th), "intercept"))
        lk <- nulllock_reml(Th, V, Z, structure = "unstructured")
        lse <- sqrt(delta_beta_vcov(Th, build_W_list(lk$Sigma, V), Z, G)$Var[3, 3])
        un <- delta_unlock_snp(Th, V, Z, G, structure = "unstructured")
        dat <- do.call(rbind, cl); dat$donor <- factor(dat$donor)
        m <- suppressWarnings(suppressMessages(lme4::lmer(
            y ~ G * (x1 + x2) + (1 + x1 + x2 | donor), dat,
            control = lme4::lmerControl(calc.derivs = FALSE))))
        se_lmer <- summary(m)$coefficients["G:x2", "Std. Error"]
        ratio_u[i] <- un$se[3] / se_lmer; ratio_l[i] <- lse / se_lmer
    }
    expect_equal(mean(ratio_u), 1, tolerance = 0.02)
    expect_gt(mean(ratio_l), mean(ratio_u))
})
