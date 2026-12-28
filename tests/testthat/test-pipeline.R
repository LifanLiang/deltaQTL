sim <- delta_simulate(n_donors = 40, n_cells = 60, n_genes = 4, n_snps = 12,
                      n_causal = 1, seed = 2)
st <- delta_settings(min_donors = 20, nperm_first = 100, nperm_max = 400,
                     unlock_p = 1, unlock_n_lead = 2)

test_that("run_delta stores every intermediate and adds permutation p", {
    out <- file.path(tempdir(), "pipe1")
    res <- run_delta(sim$input, outdir = out, genotype = sim$genotype,
                     covariates = sim$covariates, ann = sim$ann, settings = st,
                     block_size = 2, overwrite = TRUE, verbose = FALSE)
    expect_true(all(attr(res, "status")$status == "done"))
    for (b in 1:2) {
        expect_s3_class(delta_read(out, "stage1", b), "delta_fit")
        expect_true(length(delta_read(out, "nulllock", b)$locks) > 0)
        expect_true(nrow(delta_read(out, "snps", b)) > 0)
        expect_true(length(delta_read(out, "permute", b)$null) > 0)
    }
    expect_true(all(c("p_perm_beta_dyn", "p_perm_emp_dyn", "n_perm", "fdr_dyn",
                      "sigma_intercept", "lead_dyn") %in% names(res)))
    expect_equal(nrow(res), 4)
    expect_true(file.exists(file.path(out, "delta_genes.tsv.gz")))
})

test_that("stages resume, and overwriting a stage removes stale downstream output", {
    out <- file.path(tempdir(), "pipe2")
    suppressMessages(delta_setup(sim$input, out, genotype = sim$genotype,
                                 covariates = sim$covariates, ann = sim$ann,
                                 settings = st, block_size = 4, overwrite = TRUE))
    a <- run_delta_block(1, out, verbose = FALSE)
    expect_true(all(a$status == "done"))
    b <- run_delta_block(1, out, verbose = FALSE)
    expect_true(all(b$status == "skipped"))
    c1 <- run_delta_block(1, out, stages = "nulllock", overwrite = TRUE, verbose = FALSE)
    expect_identical(c1$status, "done")
    s <- delta_status(out)
    expect_true(s$nulllock[1] && !s$screen[1] && !s$permute[1])
    d <- run_delta_block(1, out, stages = "permute", verbose = FALSE)
    expect_identical(d$status, "error")                  # needs the screen first
    e <- run_delta_block(1, out, verbose = FALSE)
    expect_identical(e$status, c("skipped", "skipped", "done", "done"))
})

test_that("unlock stage, single-SNP refit and contrast work from stored output", {
    out <- file.path(tempdir(), "pipe3")
    suppressMessages(delta_setup(sim$input, out, genotype = sim$genotype,
                                 covariates = sim$covariates, ann = sim$ann,
                                 settings = st, overwrite = TRUE))
    r <- run_delta_block(1, out, stages = c("stage1", "nulllock", "screen",
                                            "permute", "unlock"), verbose = FALSE)
    expect_true(all(r$status == "done"))
    u <- delta_read(out, "unlock", 1)
    expect_true(all(c("p_dyn_unlocked", "sigma_pt_1_unlocked") %in% names(u)))
    g <- delta_read(out, "genes", 1)
    f <- delta_snp_fit(out, g$gene_id[1], g$lead_dyn[1], robust = TRUE)
    expect_equal(dim(f$Var), c(3L, 3L))
    expect_named(delta_contrast(f, "pt_1", "pt_2"), c("est", "se", "z", "p"))
})

test_that("SLURM array script is written with one task per block", {
    out <- file.path(tempdir(), "pipe4")
    suppressMessages(delta_setup(sim$input, out, genotype = sim$genotype,
                                 covariates = sim$covariates, ann = sim$ann,
                                 settings = st, block_size = 1, overwrite = TRUE))
    sb <- run_delta_parallel(out, backend = "slurm", submit = FALSE,
                             slurm = delta_slurm_options(partition = "standard",
                                                         account = "mylab",
                                                         max_concurrent = 2))
    txt <- readLines(sb)
    expect_true(any(grepl("--array=1-4%2", txt, fixed = TRUE)))
    expect_true(any(grepl("--account=mylab", txt, fixed = TRUE)))
    expect_true(file.exists(file.path(out, "slurm", "run_block.R")))
})

test_that("mclapply backend runs blocks in parallel", {
    skip_on_os("windows")
    out <- file.path(tempdir(), "pipe5")
    suppressMessages(delta_setup(sim$input, out, genotype = sim$genotype,
                                 covariates = sim$covariates, ann = sim$ann,
                                 settings = st, block_size = 2, overwrite = TRUE))
    s <- run_delta_parallel(out, workers = 2, verbose = FALSE)
    expect_true(all(s$status == "done"))
    expect_true(all(delta_status(out)$permute))
})

test_that("delta_long reshapes without losing information", {
    out <- file.path(tempdir(), "pipe1")             # from the first test
    w <- delta_read(out, "snps", 1); g <- delta_read(out, "genes", 1)
    l <- delta_long(w, g)
    expect_equal(nrow(l), 3 * nrow(w))
    expect_identical(unique(l$coordinate), c("intercept", "pt_1", "pt_2"))
    i <- which(l$coordinate == "pt_1")
    expect_equal(l$beta[i], w$beta_pt_1)
    expect_equal(l$p_coord[i], w$p_pt_1)
    expect_equal(l$sigma_coord[i], g$sigma_pt_1[match(w$gene_id, g$gene_id)])
    expect_true("p_perm_beta_dyn" %in% names(l))
})
