test_that("cached pooled GLS and H0-cached Q calibration match direct R algebra", {
  set.seed(101)
  K <- 15L
  M_snps <- 25L
  A <- matrix(rnorm(K * K), K, K)
  Sigma0 <- crossprod(A) / K + diag(0.5, K)
  cov_vec <- numeric(K * (K + 1L) / 2L)
  idx <- 1L
  for (r in seq_len(K)) {
    for (c in r:K) {
      cov_vec[idx] <- Sigma0[r, c]
      idx <- idx + 1L
    }
  }
  offsets <- rep(0, M_snps)
  scales <- runif(M_snps, 1e-4, 5e-4)
  W <- cbind(1, seq(-1, 1, length.out = K), seq(-1, 1, length.out = K)^2)
  beta <- matrix(rnorm(K * M_snps, sd = 0.02), K, M_snps)

  res <- compute_gls_param_gwas(beta, cov_vec, offsets, W, TRUE, 1e-8, 1L, scales)
  S0inv <- solve(Sigma0)
  WtS0invW_inv <- solve(t(W) %*% S0inv %*% W)
  A_ref <- WtS0invW_inv %*% t(W) %*% S0inv

  for (j in seq_len(M_snps)) {
    th <- as.numeric(A_ref %*% beta[, j])
    se_ref <- sqrt(diag(WtS0invW_inv) * scales[j])
    r <- beta[, j] - as.numeric(W %*% th)
    q_ref <- as.numeric(t(r) %*% S0inv %*% r) / scales[j]
    expect_equal(res$params[, j], th, tolerance = 1e-12)
    expect_equal(res$se[, j], se_ref, tolerance = 1e-12)
    expect_equal(res$Q[j], q_ref, tolerance = 1e-10)
  }

  # General non-proportional Dvar path exercises the H0 = M Sigma0 M' cache
  M_proj <- diag(K) - W %*% solve(crossprod(W)) %*% t(W)
  Dvar <- matrix(runif(K * M_snps, 0.7, 1.3), K, M_snps) * outer(diag(Sigma0), scales)
  Qstat <- runif(M_snps, 10, 30)
  qc <- compute_q_calibration(cov_vec, offsets, Qstat, Dvar, M_proj, K, 1L, scales)
  for (j in seq_len(5L)) {
    d <- Dvar[, j]
    C <- diag(1 / sqrt(d)) %*% M_proj
    B <- C %*% (Sigma0 * scales[j]) %*% t(C)
    B <- 0.5 * (B + t(B))
    ev <- eigen(B, symmetric = TRUE, only.values = TRUE)$values
    ev <- ev[abs(ev) > 1e-8 * max(abs(ev))]
    expect_equal(qc[j, 1], sum(ev), tolerance = 1e-10)
    expect_equal(qc[j, 2], sum(ev^2), tolerance = 1e-10)
  }
})
