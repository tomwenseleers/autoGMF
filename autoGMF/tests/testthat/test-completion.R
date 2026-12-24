test_that("autoGMF natively handles missing entries (NA) for Gaussian, GLM, NMF, sparse, and ordered completion", {
  # 1. Gaussian matrix completion (MCAR 30% missing) + null check
  set.seed(101)
  n <- 60L; p <- 45L; k0 <- 2L
  U0 <- matrix(rnorm(n * k0), n, k0)
  V0 <- matrix(rnorm(p * k0), p, k0)
  M <- U0 %*% t(V0) * 1.4
  Y <- M + matrix(rnorm(n * p, sd = 0.6), n, p)
  mask <- matrix(runif(n * p) < 0.30, n, p)
  Y_na <- Y
  Y_na[mask] <- NA_real_

  fit_g <- gmf(Y_na, family = gaussian(), ic = "prediction", ncores = 1L)
  expect_true(fit_g$has_na)
  expect_equal(fit_g$missing_fraction, mean(mask), tolerance = 1e-12)
  expect_equal(fit_g$k, k0)
  pred_g <- predict(fit_g)
  expect_true(all(is.finite(pred_g)))
  r2_held <- 1 - sum((M[mask] - pred_g[mask])^2) / sum((M[mask] - mean(M[mask]))^2)
  expect_gt(r2_held, 0.90)

  # Pure Gaussian noise with 30% NA should select rank 0
  Y_null <- matrix(rnorm(n * p), n, p)
  Y_null[mask] <- NA_real_
  fit_null <- gmf(Y_null, family = gaussian(), dispersion = 1, ic = "prediction", ncores = 1L)
  expect_equal(fit_null$k, 0L)

  # 2. Correlation PCA (scale = TRUE, center = TRUE) with NA on balanced-SNR scaled columns
  set.seed(106)
  V_bal <- cbind(rep(c(1, -1), length.out = p), rep(c(1, 1, -1, -1), length.out = p))
  U_bal <- matrix(rnorm(n * k0), n, k0)
  M_bal <- U_bal %*% t(V_bal) * 1.0
  Y_bal <- sweep(M_bal + matrix(rnorm(n * p, sd = 0.8), n, p), 2L, seq(1, 10, length.out = p), "*")
  Y_sc <- Y_bal; Y_sc[mask] <- NA_real_
  fit_sc <- gmf(Y_sc, family = gaussian(), center = TRUE, scale = TRUE, ic = "prediction", ncores = 1L)
  expect_equal(fit_sc$k, k0)
  expect_true(all(is.finite(predict(fit_sc))))
  M_bal_sc <- sweep(M_bal, 2L, seq(1, 10, length.out = p), "*")
  expect_gt(cor(M_bal_sc[mask], predict(fit_sc)[mask]), 0.90)

  # 3. Poisson-log GLM-PCA with 25% missing entries
  set.seed(102)
  eta_p <- 1.2 + outer(rnorm(50), rnorm(35)) * 0.6 + outer(rnorm(50), rnorm(35)) * 0.5
  mu_p <- exp(eta_p)
  Y_p <- matrix(rpois(50 * 35, lambda = mu_p), 50, 35)
  mask_p <- matrix(runif(50 * 35) < 0.25, 50, 35)
  Y_p_na <- Y_p; Y_p_na[mask_p] <- NA_real_
  fit_p <- gmf(Y_p_na, family = poisson("log"), ic = "prediction", ncores = 1L)
  expect_equal(fit_p$k, 2L)
  expect_gt(cor(eta_p[mask_p], predict(fit_p, type = "link")[mask_p]), 0.90)

  # 4. Binomial-logit (diploid SNP style, trials = 2) with 30% missing genotypes
  set.seed(103)
  eta_b <- outer(rnorm(60), rnorm(40)) * 0.9
  Y_b <- matrix(rbinom(60 * 40, size = 2L, prob = plogis(eta_b)) / 2, 60, 40)
  mask_b <- matrix(runif(60 * 40) < 0.30, 60, 40)
  Y_b_na <- Y_b; Y_b_na[mask_b] <- NA_real_
  fit_b <- gmf(Y_b_na, family = binomial("logit"), trials = 2L, ic = "prediction", ncores = 1L)
  expect_equal(fit_b$k, 1L)
  expect_gt(cor(plogis(eta_b[mask_b]), predict(fit_b)[mask_b]), 0.85)

  # 5. Poisson-KL NMF (nonnegative = TRUE, identity link) with 25% NA
  set.seed(104)
  Un <- matrix(rexp(45 * 2, rate = 0.5), 45, 2)
  Vn <- matrix(rexp(30 * 2, rate = 0.5), 30, 2)
  Mn <- Un %*% t(Vn) * 5 + 0.5
  Yn <- matrix(rpois(45 * 30, lambda = Mn), 45, 30)
  mask_n <- matrix(runif(45 * 30) < 0.25, 45, 30)
  Yn_na <- Yn; Yn_na[mask_n] <- NA_real_
  fit_n <- gmf(Yn_na, family = poisson("identity"), nonnegative = TRUE, ic = "prediction", ncores = 1L)
  expect_equal(fit_n$k, 2L)
  expect_gt(cor(Mn[mask_n], predict(fit_n)[mask_n]), 0.95)

  # 6. Ordered nonnegative Poisson with 10% missing cells
  set.seed(105)
  nt <- 80L; nc <- 20L
  t1 <- exp(-0.5 * ((seq_len(nt) - 25) / 3)^2)
  t2 <- exp(-0.5 * ((seq_len(nt) - 55) / 3)^2)
  s1 <- c(rep(1, 5), rep(0, nc - 5))
  s2 <- c(rep(0, 10), rep(1, 5), rep(0, nc - 15))
  Mo <- 0.5 + 80 * outer(t1, s1) + 80 * outer(t2, s2)
  Yo <- matrix(rpois(nt * nc, lambda = Mo), nt, nc)
  mask_o <- matrix(runif(nt * nc) < 0.10, nt, nc)
  Yo_na <- Yo; Yo_na[mask_o] <- NA_real_
  fit_o <- gmf(Yo_na, family = poisson("identity"), nonnegative = TRUE, ordered = TRUE,
               radius = 12L, ic = "prediction", ncores = 1L)
  expect_true(fit_o$has_na)
  expect_equal(fit_o$k, 2L)
  expect_gt(cor(Mo[mask_o], predict(fit_o)[mask_o]), 0.95)

  # 7. Reject Inf/NaN and all-NA matrices cleanly
  Y_bad <- Y_na; Y_bad[1, 1] <- Inf
  expect_error(gmf(Y_bad), "finite")
  expect_error(gmf(matrix(NA_real_, 10, 10)), "observed")
})
