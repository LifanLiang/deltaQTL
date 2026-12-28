# =============================================================================
# simulate.R -- small negative-binomial dataset for examples and tests
# =============================================================================

#' Simulate a small single-cell eQTL dataset
#'
#' Cells carry a pseudotime `t ~ U(0, 1)` expanded into a unit-SD orthogonal
#' polynomial basis ([delta_poly_basis()]). For each donor and gene,
#' `log mu = log s + m_g + x' (omega_g + b_d + G_d * effect)`, with donor random
#' effects `b_d ~ N(0, diag(sigma))` on every coordinate (intercept and
#' slopes). The first `n_causal` genes have a causal variant (the first variant
#' of their window) with main effect `beta` and slope effects `gamma`.
#'
#' @param n_donors,n_cells Donors and mean cells per donor.
#' @param n_genes,n_snps Genes and variants per cis window.
#' @param degree Context basis degree (K).
#' @param n_causal Number of causal genes.
#' @param beta,gamma Main and per-slope genotype effects (log scale).
#' @param sigma Between-donor variances, intercept then slopes.
#' @param alpha NB overdispersion.
#' @param maf Minor allele frequency.
#' @param seed Seed (the caller's RNG state is restored afterwards).
#' @return A list with `input` ([delta_input()]), `genotype`
#'   ([delta_genotype_matrix()]), `covariates` (donor table), `ann`, and
#'   `truth`.
#' @examples
#' sim <- delta_simulate(n_donors = 30, n_genes = 3, seed = 1)
#' sim$input
#' @export
delta_simulate <- function(n_donors = 60L, n_cells = 80L, n_genes = 8L,
                           n_snps = 25L, degree = 2L, n_causal = 2L,
                           beta = 0.3, gamma = c(0.35, 0), sigma = NULL,
                           alpha = 0.2, maf = 0.3, seed = 1L) {
    K <- as.integer(degree); K1 <- K + 1L
    if (length(gamma) != K) gamma <- rep_len(gamma, K)
    if (is.null(sigma)) sigma <- c(0.15, rep(0.03, K))
    stopifnot(length(sigma) == K1, n_causal <= n_genes)
    .with_seed(seed, {
        donors <- sprintf("D%03d", seq_len(n_donors))
        nc <- pmax(20L, stats::rpois(n_donors, n_cells))
        N <- sum(nc)
        donor <- rep(donors, nc)
        t <- stats::runif(N)
        X <- delta_poly_basis(t, degree = K)
        s <- exp(stats::rnorm(N, 0, 0.3))
        pct_mt <- stats::rnorm(N, 5, 1)

        # genotype: independent variants, gene g's window on chr 1
        gpos <- 5e6 * seq_len(n_genes)
        snp_info <- do.call(rbind, lapply(seq_len(n_genes), function(g)
            data.frame(variant_id = sprintf("rs%d_%d", g, seq_len(n_snps)),
                       chr = "1",
                       pos = gpos[g] + round(seq(-4e5, 4e5,
                                                 length.out = n_snps)),
                       effect_allele = "A", other_allele = "G",
                       stringsAsFactors = FALSE)))
        Gm <- matrix(stats::rbinom(n_donors * nrow(snp_info), 2, maf),
                     n_donors, nrow(snp_info),
                     dimnames = list(donors, snp_info$variant_id))

        Y <- matrix(0L, n_genes, N)
        didx <- rep(seq_len(n_donors), nc)
        Xf <- cbind(1, X)
        for (g in seq_len(n_genes)) {
            m_g <- log(stats::runif(1, 0.5, 4))
            omega <- c(0, stats::rnorm(K, 0, 0.3))
            b <- sapply(sqrt(sigma), function(sd) stats::rnorm(n_donors, 0, sd))
            b <- matrix(b, n_donors)
            eff <- if (g <= n_causal) c(beta, gamma) else rep(0, K1)
            gc <- Gm[, sprintf("rs%d_1", g)]
            Th <- matrix(omega, n_donors, K1, byrow = TRUE) + b +
                outer(gc, eff)
            eta <- log(s) + m_g + rowSums(Xf * Th[didx, , drop = FALSE])
            Y[g, ] <- stats::rnbinom(N, size = 1 / alpha, mu = exp(eta))
        }
        gene_ids <- sprintf("GENE%02d", seq_len(n_genes))
        cells <- sprintf("cell%06d", seq_len(N))
        dimnames(Y) <- list(gene_ids, cells)
        cell_meta <- data.frame(donor = donor, pct_mt = pct_mt, t = t,
                                row.names = cells)
        cov <- data.frame(age = stats::rnorm(n_donors, 50, 10),
                          sex = stats::rbinom(n_donors, 1, 0.5),
                          genoPC1 = stats::rnorm(n_donors),
                          row.names = donors)
        ann <- data.frame(gene_id = gene_ids, chr = "1", start = gpos,
                          end = gpos + 2e4, stringsAsFactors = FALSE)
        input <- suppressMessages(delta_input(
            Y, cell_meta, donor_col = "donor", context = X, offset = log(s),
            cell_covar = "pct_mt"))
        list(input = input,
             genotype = delta_genotype_matrix(Gm, snp_info),
             covariates = cov, ann = ann,
             truth = list(causal_genes = gene_ids[seq_len(n_causal)],
                          causal_snps = sprintf("rs%d_1", seq_len(n_causal)),
                          beta = beta, gamma = gamma, sigma = sigma,
                          alpha = alpha))
    })
}
