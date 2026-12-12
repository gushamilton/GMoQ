test_that("Stage 2 weight builders support opt-in response_mode = 'cdf'", {
  taus <- seq(0.1, 0.9, by = 0.1)
  q_tau <- qnorm(taus, mean = 2.0, sd = 1.5)

  # 1. make_weights_vqtl
  W_vqtl_rif <- make_weights_vqtl(taus, q_tau, mu = 2.0, sd = 1.5)
  W_vqtl_cdf <- make_weights_vqtl(taus, q_tau, mu = 2.0, sd = 1.5, response_mode = "cdf")
  expect_identical(weight_response_mode(W_vqtl_rif), "rif")
  expect_identical(weight_response_mode(W_vqtl_cdf), "cdf")
  f_norm <- dnorm(q_tau, mean = 2.0, sd = 1.5)
  expect_equal(unclass(W_vqtl_cdf), f_norm * unclass(W_vqtl_rif), tolerance = 1e-13,
               ignore_attr = TRUE)

  # 2. make_weights_normal_mixture (no stage1_density needed even with membership!)
  p1 <- 0.45; mu1 <- -1.5; sd1 <- 0.6; mu2 <- 1.8; sd2 <- 0.8
  f_mix <- p1 * dnorm(q_tau, mu1, sd1) + (1 - p1) * dnorm(q_tau, mu2, sd2)
  W_mix_rif <- make_weights_normal_mixture(
    taus, q_tau, p1, mu1, sd1, mu2, sd2,
    include_membership = TRUE, density = "model"
  )
  W_mix_cdf <- make_weights_normal_mixture(
    taus, q_tau, p1, mu1, sd1, mu2, sd2,
    include_membership = TRUE, response_mode = "cdf"
  )
  expect_identical(weight_response_mode(W_mix_rif), "rif")
  expect_identical(weight_response_mode(W_mix_cdf), "cdf")
  expect_equal(W_mix_cdf, f_mix * W_mix_rif, tolerance = 1e-13, ignore_attr = TRUE)

  # 3. make_weights_normal_mixture_vqtl
  W_mv_rif <- make_weights_normal_mixture_vqtl(
    taus, q_tau, p1, mu1, sd1, mu2, sd2, density = "model"
  )
  W_mv_cdf <- make_weights_normal_mixture_vqtl(
    taus, q_tau, p1, mu1, sd1, mu2, sd2, response_mode = "cdf"
  )
  expect_identical(weight_response_mode(W_mv_cdf), "cdf")
  expect_equal(W_mv_cdf, f_mix * W_mv_rif, tolerance = 1e-13, ignore_attr = TRUE)

  # 4. make_weights_generic (dist_pdf may be NULL under response_mode = 'cdf')
  dist_cdf <- function(y, params) pnorm(y, mean = params$mu, sd = params$sd)
  dist_pdf <- function(y, params) dnorm(y, mean = params$mu, sd = params$sd)
  grad_mu  <- function(y, params) -dnorm((y - params$mu) / params$sd) / params$sd
  grad_sd  <- function(y, params) {
    z <- (y - params$mu) / params$sd
    -(z * dnorm(z)) / params$sd
  }
  W_gen_rif <- make_weights_generic(
    taus, q_tau, dist_cdf, dist_pdf,
    params = list(mu = 2.0, sd = 1.5),
    grad_funcs = list(beta_mu = grad_mu, beta_sd = grad_sd)
  )
  W_gen_cdf <- make_weights_generic(
    taus, q_tau, dist_cdf, dist_pdf = NULL,
    params = list(mu = 2.0, sd = 1.5),
    grad_funcs = list(beta_mu = grad_mu, beta_sd = grad_sd),
    response_mode = "cdf"
  )
  expect_identical(weight_response_mode(W_gen_cdf), "cdf")
  expect_equal(W_gen_cdf, f_norm * W_gen_rif, tolerance = 1e-13, ignore_attr = TRUE)
})

test_that("Stage 2 pooled GLS is algebraically identical in CDF and matched RIF space", {
  set.seed(2026)
  taus <- seq(0.1, 0.9, by = 0.1)
  Tt <- length(taus)
  q_tau <- qnorm(taus, mean = 0, sd = 1)
  fhat <- dnorm(q_tau) * exp(seq(-0.2, 0.2, length.out = Tt))  # arbitrary positive scaling

  W_cdf <- make_weights_vqtl(taus, q_tau, mu = 0, sd = 1, response_mode = "cdf")
  W_rif_matched <- W_cdf / fhat

  # Synthetic SPD Sigma_0 in CDF space and matched RIF space
  A <- matrix(rnorm(Tt * Tt), Tt, Tt)
  S0_cdf <- crossprod(A) / Tt + diag(0.05, Tt)
  F_inv <- diag(1 / fhat)
  S0_rif <- F_inv %*% S0_cdf %*% F_inv

  d_resid <- c(250, 400, 600)
  M <- length(d_resid)
  true_theta <- rbind(c(0.15, 0.05), c(-0.10, 0.08), c(0.0, 0.0))
  beta_cdf <- true_theta %*% t(W_cdf) + matrix(rnorm(M * Tt, sd = 0.01), M, Tt)
  beta_rif <- sweep(beta_cdf, 2, fhat, "/")

  se_cdf <- sqrt(outer(1 / d_resid, diag(S0_cdf)))
  se_rif <- sqrt(outer(1 / d_resid, diag(S0_rif)))

  s1_cdf <- list(taus = taus, q_tau = q_tau, Q_slope = t(beta_cdf), SE_tau = t(se_cdf))
  s1_rif <- list(taus = taus, q_tau = q_tau, Q_slope = t(beta_rif), SE_tau = t(se_rif))
  pack_upper <- function(S) {
    K <- nrow(S)
    v <- numeric(K * (K + 1L) / 2L)
    idx <- 1L
    for (r in seq_len(K)) {
      for (c in r:K) {
        v[idx] <- S[r, c]
        idx <- idx + 1L
      }
    }
    v
  }
  cov_cdf <- list(cov_vec = pack_upper(S0_cdf), offsets = rep(0, M), cov_scales = 1 / d_resid)
  cov_rif <- list(cov_vec = pack_upper(S0_rif), offsets = rep(0, M), cov_scales = 1 / d_resid)

  res_cdf <- suppressMessages(param_gwas(
    s1_cdf, transform = "custom_W", transform_args = list(W = W_cdf),
    se_mode = "tau_cov", cov_data = cov_cdf,
    tau_cov_estimator = "gls", gls_ridge = 0, nu = 5000
  ))
  res_rif <- suppressMessages(param_gwas(
    s1_rif, transform = "custom_W", transform_args = list(W = W_rif_matched),
    se_mode = "tau_cov", cov_data = cov_rif,
    tau_cov_estimator = "gls", gls_ridge = 0, nu = 5000
  ))

  expect_equal(res_cdf$theta, res_rif$theta, tolerance = 1e-10)
  expect_equal(res_cdf$SE, res_rif$SE, tolerance = 1e-10)
  expect_equal(res_cdf$Q, res_rif$Q, tolerance = 1e-9)
  expect_equal(res_cdf$Q_pval, res_rif$Q_pval, tolerance = 1e-9)
})

test_that("param_gwas_from_file accepts matched CDF weights and refuses response_mode mismatch", {
  skip_if_not_installed("data.table")
  tmp <- tempfile("gmoq_cdf_s2_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  taus <- c(0.2, 0.5, 0.8)
  Tt <- length(taus)
  q_tau <- qnorm(taus)
  S0 <- diag(c(0.16, 0.25, 0.16)) + 0.05

  write_scan <- function(prefix, response_mode_field) {
    s1_path <- paste0(prefix, ".stage1.tsv.gz")
    con <- gzfile(s1_path, "wt")
    writeLines(paste(
      c("snp_id", "chr", "bp", "effect_allele", "other_allele",
        "beta_tau_0.200", "se_tau_0.200", "beta_tau_0.500", "se_tau_0.500",
        "beta_tau_0.800", "se_tau_0.800", "d_resid"),
      collapse = "\t"
    ), con)
    writeLines(paste(
      c("rs1", "22", "1000", "A", "G",
        "0.04", "0.02", "0.06", "0.025", "0.04", "0.02", "400"),
      collapse = "\t"
    ), con)
    close(con)

    s0_path <- paste0(prefix, ".sigma0.tsv.gz")
    con2 <- gzfile(s0_path, "wt")
    writeLines(paste(c("chr", "tau", "s_0.200", "s_0.500", "s_0.800"), collapse = "\t"), con2)
    for (i in seq_len(Tt)) {
      writeLines(paste(c("ALL", sprintf("%.3f", taus[i]), sprintf("%.17g", S0[i, ])), collapse = "\t"), con2)
    }
    close(con2)

    fp <- if (is.null(response_mode_field)) "fp_rif_1234" else "fp_cdf_5678"
    rm_line <- if (is.null(response_mode_field)) "" else paste0(',\n  "response_mode": "', response_mode_field, '"')
    dm_val <- if (is.null(response_mode_field)) '"silverman_gaussian"' else "null"
    meta_json <- paste0(
      '{\n',
      '  "sigma0_meta_version": 2,\n',
      '  "package_version": "0.9.0",\n',
      '  "estimator": "pooled_influence_covariance",\n',
      '  "phenotype": "Y",\n',
      '  "n_taus": 3,\n',
      '  "taus": [0.2, 0.5, 0.8],\n',
      '  "n_samples": 1000,\n',
      '  "n_covariates": 0,\n',
      '  "covariates": [],\n',
      '  "loco_predictor": null,\n',
      '  "density_method": ', dm_val, ',\n',
      '  "chromosomes": ["ALL"],\n',
      '  "fingerprint": "', fp, '"', rm_line, '\n',
      '}\n'
    )
    writeLines(meta_json, paste0(prefix, ".sigma0.meta.json"))
    cov_json <- paste0(
      '{\n',
      '  "n_taus": 3,\n',
      '  "n_blocks": 100,\n',
      '  "analysis": {\n',
      '    "phenotype": "Y",\n',
      '    "n_samples": 1000,\n',
      '    "n_covariates": 0,\n',
      '    "covariates": [],\n',
      '    "loco_predictor": null,\n',
      '    "density_method": ', dm_val, ',\n',
      '    "fingerprint": "', fp, '"\n',
      '  }\n',
      '}\n'
    )
    writeLines(cov_json, paste0(prefix, ".cov.meta.json"))
    s1_path
  }

  s1_cdf_file <- write_scan(file.path(tmp, "scan_cdf"), "cdf")
  s1_rif_file <- write_scan(file.path(tmp, "scan_rif"), NULL)

  W_cdf <- make_weights_vqtl(taus, q_tau, mu = 0, sd = 1, response_mode = "cdf")
  W_rif <- make_weights_vqtl(taus, q_tau, mu = 0, sd = 1)

  # Matching CDF Stage 1 + CDF W succeeds
  res <- suppressMessages(param_gwas_from_file(
    s1_cdf_file, W_cdf, se_mode = "tau_cov", cov_source = "pooled"
  ))
  expect_true(all(is.finite(res$theta)))

  # Mismatched CDF Stage 1 + RIF W refuses loudly
  expect_error(
    suppressMessages(param_gwas_from_file(
      s1_cdf_file, W_rif, se_mode = "tau_cov", cov_source = "pooled"
    )),
    "Refusing mismatched response_mode"
  )

  # Mismatched RIF Stage 1 + CDF W refuses loudly
  expect_error(
    suppressMessages(param_gwas_from_file(
      s1_rif_file, W_cdf, se_mode = "tau_cov", cov_source = "pooled"
    )),
    "Refusing mismatched response_mode"
  )
})
