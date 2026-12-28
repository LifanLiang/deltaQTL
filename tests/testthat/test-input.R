test_that("delta_input refuses non-integer counts and orders donors by byte", {
    m <- matrix(c(1.5, 2, 3, 4), 1, dimnames = list("g1", paste0("c", 1:4)))
    meta <- data.frame(donor = c("b", "a", "B", "a"), row.names = paste0("c", 1:4))
    ctx <- matrix(rnorm(4), 4)
    expect_error(delta_input(m, meta, "donor", ctx, rep(0, 4)), "not integers")
    m[1, 1] <- 1
    x <- suppressMessages(delta_input(m, meta, "donor", ctx, rep(0, 4)))
    expect_identical(x$donors, c("B", "a", "b"))
})

test_that("context basis is orthonormal with unit SD", {
    B <- delta_poly_basis(runif(1000), degree = 3)
    expect_equal(unname(cov(B)), diag(3), tolerance = 1e-10)
    expect_equal(unname(colMeans(B)), rep(0, 3), tolerance = 1e-10)
})

test_that("covariates align by donor name and fail loudly on mismatches", {
    cv <- data.frame(age = c(30, 40, 50), row.names = c("a", "b", "c"))
    dc <- delta_covariates(cv, donors = c("c", "a", "b"), K1 = 3)
    expect_identical(rownames(dc$Zmat), c("c", "a", "b"))
    expect_error(delta_covariates(cv, donors = c("a", "z"), K1 = 3), "missing")
    dk <- delta_covariates(cbind(cv, pc = c(1, 0, 2)), c("a", "b", "c"), K1 = 3,
                           keep_interact = "pc")
    expect_identical(dk$keep, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, TRUE))
})

test_that("cis_dosage aligns by name and drops monomorphic variants", {
    G <- matrix(c(0, 1, 2, 1, 1, 1), 3, dimnames = list(c("a", "b", "c"), c("v1", "v2")))
    si <- data.frame(variant_id = c("v1", "v2"), chr = "1", pos = c(100, 200),
                     effect_allele = "A")
    gt <- delta_genotype_matrix(G, si)
    d <- cis_dosage(gt, "1", 0, 1000, donors = c("c", "a", "b"))
    expect_identical(colnames(d), "v1")
    expect_identical(unname(d[, 1]), c(2, 0, 1))
    expect_error(cis_dosage(gt, "1", 0, 1000, donors = c("a", "zz")), "absent")
})

test_that("PLINK reader verifies and corrects allele orientation", {
    skip_if_not_installed("BEDMatrix")
    set.seed(1)
    n <- 40; p <- 30
    a1 <- matrix(rbinom(n * p, 2, 0.2), n, p)          # copies of A1 (minor)
    pre <- file.path(tempdir(), "toy")
    code <- c(`2` = 0L, `1` = 2L, `0` = 3L)            # PLINK 2-bit codes for A1 count
    con <- file(paste0(pre, ".bed"), "wb")
    writeBin(as.raw(c(0x6c, 0x1b, 0x01)), con)
    for (j in 1:p) {
        cj <- code[as.character(a1[, j])]
        nb <- ceiling(n / 4); by <- integer(nb)
        for (i in seq_len(n)) {
            k <- (i - 1) %/% 4 + 1; sh <- 2 * ((i - 1) %% 4)
            by[k] <- by[k] + cj[i] * 2^sh
        }
        writeBin(as.raw(by), con)
    }
    close(con)
    ids <- sprintf("I%02d", 1:n)
    write.table(data.frame(ids, ids, 0, 0, 1, -9), paste0(pre, ".fam"),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(data.frame(1, paste0("v", 1:p), 0, 1000 * (1:p), "A", "G"),
                paste0(pre, ".bim"), quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(data.frame(CHR = 1, SNP = paste0("v", 1:p), A1 = "A", A2 = "G",
                           MAF = colMeans(a1) / 2, NCHROBS = 2 * n),
                paste0(pre, ".frq"), quote = FALSE, row.names = FALSE)
    gt <- suppressMessages(delta_from_plink(pre))
    d <- cis_dosage(gt, "1", 0, 1e6, donors = rev(ids))
    expect_equal(as.vector(d), as.vector(a1[n:1, ]))
    expect_true(is.logical(gt$flip) && !is.na(gt$flip))   # orientation verified
})
