test_that("Extended GLRM families (ZIP, ZINB, DM, Student-t, Tobit, Mixed-Type) work in autoGMF", {
  set.seed(42)
  n <- 60; p <- 30
  U_t <- matrix(rnorm(n * 2), n, 2); V_t <- matrix(rnorm(p * 2), p, 2)
  eta_t <- tcrossprod(U_t, V_t)

  # 1. ZINB with 35% dropout and NAs
  mu_z <- exp(1.0 + 0.6 * eta_t)
  Y_zinb <- matrix(rnbinom(n * p, mu = mu_z, size = 2.5), n, p)
  Y_zinb[runif(n * p) < 0.35] <- 0
  Y_zinb[sample.int(n * p, 30)] <- NA
  f_zinb <- gmf(Y_zinb, family = gmf_zinb(), max_rank = 4, ncores = 2)
  expect_s3_class(f_zinb, "autoGMF")
  expect_gte(f_zinb$k, 1L)
  expect_true(!is.null(f_zinb$pi0))

  # 2. ZIP
  Y_zip <- matrix(rpois(n * p, exp(0.8 + 0.5 * eta_t)), n, p)
  Y_zip[runif(n * p) < 0.3] <- 0
  f_zip <- gmf(Y_zip, family = gmf_zip(), max_rank = 4, ncores = 2)
  expect_gte(f_zip$k, 1L)

  # 3. Overdispersed Dirichlet-Multinomial (CRT-Poisson MM)
  A_dm <- exp(0.5 + 0.5 * eta_t)
  Y_dm <- matrix(0, n, p)
  for (i in seq_len(n)) {
    g <- rgamma(p, shape = A_dm[i, ], rate = 1)
    Y_dm[i, ] <- as.numeric(rmultinom(1, 500, g / sum(g)))
  }
  f_dm <- gmf(Y_dm, family = gmf_dm(), max_rank = 4, ncores = 2)
  expect_gte(f_dm$k, 1L)
  expect_true(all(abs(rowSums(f_dm$mu) - 1) < 1e-6))

  # 4. Outlier-robust Student-t
  Y_rob <- 1.5 * eta_t + matrix(rnorm(n * p, sd = 0.5), n, p)
  Y_rob[sample.int(n * p, 50)] <- Y_rob[sample.int(n * p, 50)] + 25
  f_t <- gmf(Y_rob, family = gmf_student_t(df = 4), max_rank = 4, ncores = 2)
  expect_equal(f_t$k, 2L)

  # 5. Left-censored Tobit
  Y_tob <- pmax(1.5 + eta_t + matrix(rnorm(n * p, sd = 0.5), n, p), 0)
  f_tob <- gmf(Y_tob, family = gmf_tobit(lod = 0), max_rank = 4, ncores = 2)
  expect_gte(f_tob$k, 1L)

  # 6. Mixed-type data table (Gaussian + Poisson + Binomial + Ordinal + NAs)
  Y_mix <- cbind(
    1.5 * eta_t[, 1:10] + matrix(rnorm(n * 10, sd = 0.5), n, 10),
    matrix(rpois(n * 10, exp(1.0 + 0.5 * eta_t[, 11:20])), n, 10),
    matrix(rbinom(n * 10, 1, plogis(1.2 * eta_t[, 21:30])), n, 10)
  )
  Y_mix[sample.int(length(Y_mix), 40)] <- NA
  fams <- c(rep(list(gaussian()), 10), rep(list(poisson()), 10), rep(list(binomial()), 10))
  f_mix <- gmf(Y_mix, family = fams, max_rank = 4, ncores = 2)
  expect_gte(f_mix$k, 1L)

  # 7. Simplex / Topic NMF and Archetypal Analysis
  U_s <- matrix(rexp(n * 3), n, 3); U_s <- U_s / rowSums(U_s)
  V_s <- matrix(runif(p * 3, 1, 10), p, 3)
  Y_s <- tcrossprod(U_s, V_s) + matrix(rnorm(n * p, sd = 0.2), n, p)
  f_simp <- gmf(Y_s, simplex = TRUE, nonnegative = TRUE, max_rank = 4, ncores = 2)
  expect_true(all(abs(rowSums(f_simp$U) - 1) < 1e-6))
  f_arch <- gmf(Y_s, archetypal = TRUE, max_rank = 4, ncores = 2)
  expect_true(all(abs(rowSums(f_arch$U) - 1) < 1e-6))
  expect_true(!is.null(f_arch$archetype_weights))

  # 8. Entrywise weights + Poisson count thinning + Gaussian data fission
  W_e <- matrix(runif(n * p, 0.5, 2.0), n, p)
  f_wt <- gmf(1.5 * eta_t + matrix(rnorm(n * p, sd = 0.4), n, p), weights = W_e, max_rank = 4, ncores = 2)
  expect_gte(f_wt$k, 1L)

  Y_p <- matrix(rpois(n * p, exp(1.5 + 0.7 * eta_t)), n, p)
  ct <- confirm_thinning(Y_p, train_frac = 0.5, family = poisson("log"), max_rank = 3, ncores = 2)
  expect_gte(length(ct$confirmed_terms), 1L)

  Y_g <- 2.5 * eta_t + matrix(rnorm(n * p, sd = 1.0), n, p)
  gf <- gmf_fission(Y_g, dispersion = 1.0, max_rank = 3, ncores = 2)
  expect_gte(length(gf$confirmed_terms), 1L)
})
