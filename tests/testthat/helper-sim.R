# Synthetic Stage 2 inputs drawn directly from the Stage 2 model:
#   Theta_d ~ MVN(X_d b + g_d beta, Sigma + V_d)
sim_stage2 <- function(D = 120, K1 = 3, q = 2, S = 15, beta = c(0, 0, 0),
                       Sigma = diag(c(0.3, 0.1, 0.05)), seed = 1) {
    set.seed(seed)
    ids <- sprintf("D%03d", seq_len(D))
    Z <- matrix(1, D, 1, dimnames = list(NULL, "intercept"))
    if (q > 1)
        Z <- cbind(Z, matrix(rnorm(D * (q - 1)), D, q - 1,
                             dimnames = list(NULL, paste0("c", seq_len(q - 1)))))
    rownames(Z) <- ids
    G <- matrix(rbinom(D * S, 2, 0.3), D, S, dimnames = list(ids, paste0("s", seq_len(S))))
    B <- matrix(rnorm(q * K1, 0, 0.3), K1, q)
    V <- lapply(seq_len(D), function(d) {
        A <- matrix(rnorm(K1 * K1, 0, 0.2), K1); crossprod(A) / 5 + diag(0.02, K1)
    })
    Th <- vapply(seq_len(D), function(d)
        as.numeric(B %*% Z[d, ] + G[d, 1] * beta +
                   MASS::mvrnorm(1, rep(0, K1), Sigma + V[[d]])), numeric(K1))
    dimnames(Th) <- list(c("intercept", paste0("pt_", seq_len(K1 - 1))), ids)
    names(V) <- ids
    list(Theta = Th, V = V, Z = Z, G = G)
}

# brute-force restricted negative log-likelihood, independent of the C++ code
reml_nll_R <- function(Sigma, Theta, V, Z, keep) {
    K1 <- nrow(Theta); D <- ncol(Theta)
    X <- lapply(seq_len(D), function(d)
        t(kronecker(matrix(Z[d, ], ncol = 1), diag(K1))[keep, , drop = FALSE]))
    W <- lapply(V, function(v) solve(Sigma + v))
    A <- Reduce(`+`, Map(function(x, w) t(x) %*% w %*% x, X, W))
    cc <- Reduce(`+`, Map(function(x, w, d) t(x) %*% w %*% Theta[, d], X, W, seq_len(D)))
    b <- solve(A, cc)
    quad <- sum(mapply(function(x, w, d) { r <- Theta[, d] - x %*% b; t(r) %*% w %*% r },
                       X, W, seq_len(D)))
    ld <- sum(vapply(V, function(v) determinant(Sigma + v)$modulus, 0))
    0.5 * (ld + determinant(A)$modulus + quad + (D * K1 - sum(keep)) * log(2 * pi))
}
