test_that("Sparse PCA recovers rank, centring, and sparse loadings", {
  set.seed(2026)
  n <- 96L; p <- 240L
  V <- matrix(0, p, 3L)
  V[1:12, 1] <- rep(c(1, -1), 6) / sqrt(12)
  V[13:24, 2] <- rep(c(1, -1), 6) / sqrt(12)
  V[25:36, 3] <- rep(c(1, -1), 6) / sqrt(12)
  U <- matrix(rnorm(n * 3L), n, 3L)
  mu_col <- rnorm(p, sd = 2)
  Y <- rep(mu_col, each = n) + sqrt(3 * sqrt(p / n)) * tcrossprod(U, V) + matrix(rnorm(n * p), n, p)

  fit <- bestrankGMF(Y, sparse = "loadings", center = TRUE, dispersion = 1, max_rank = 6L)
  expect_equal(fit$k, 3L)
  expect_true(all(abs(colMeans(fit$U)) < 1e-8))
  active_vars <- which(rowSums(fit$V != 0) > 0)
  expect_gte(length(intersect(active_vars, 1:36)), 32L)
  expect_lte(length(setdiff(active_vars, 1:36)), 5L)

  fit2 <- bestrankGMF(Y, sparse = c(FALSE, TRUE), center = TRUE, dispersion = 1, max_rank = 6L)
  expect_equal(fit$k, fit2$k)
  expect_equal(fit$gic, fit2$gic, tolerance = 1e-8)

  expect_error(bestrankGMF(Y, sparse = "invalid"))
  expect_error(bestrankGMF(Y, sparse = 1))
  expect_error(bestrankGMF(Y, nonnegative = TRUE, center = TRUE))
})

test_that("Compiled fast paths match portable R reference solver across families", {
  set.seed(42)
  n <- 45L; p <- 35L
  U <- matrix(rnorm(n * 2L), n, 2L)
  V <- matrix(rnorm(p * 2L), p, 2L)
  M <- tcrossprod(U, V)

  # Gaussian nonnegative (closed-form C++ vs R)
  Y_nn <- pmax(4 * tcrossprod(abs(U), abs(V)) + matrix(rnorm(n * p, sd = 0.5), n, p), 0)
  f_c <- bestrankGMF(Y_nn, gaussian(), nonnegative = TRUE, dispersion = 0.25, max_rank = 3L, compiled = TRUE)
  f_r <- bestrankGMF(Y_nn, gaussian(), nonnegative = TRUE, dispersion = 0.25, max_rank = 3L, compiled = FALSE)
  expect_equal(f_c$k, f_r$k)
  expect_equal(f_c$gic, f_r$gic, tolerance = 1e-5)

  # Gaussian sparse loadings (closed-form L0 C++ vs R)
  Vsp <- matrix(0, p, 2L); Vsp[1:8, 1] <- 1; Vsp[9:16, 2] <- -1
  Y_sp <- 2 * tcrossprod(U, Vsp) + matrix(rnorm(n * p), n, p)
  s_c <- bestrankGMF(Y_sp, gaussian(), sparse = "loadings", center = TRUE, dispersion = 1, max_rank = 3L, compiled = TRUE)
  s_r <- bestrankGMF(Y_sp, gaussian(), sparse = "loadings", center = TRUE, dispersion = 1, max_rank = 3L, compiled = FALSE)
  expect_equal(s_c$k, s_r$k)
  expect_equal(s_c$gic, s_r$gic, tolerance = 1e-5)

  # Negative binomial log-link (certified observed Newton C++ vs R Fisher)
  Y_nb <- matrix(rnbinom(n * p, mu = exp(1.2 + 0.35 * M), size = 6), n, p)
  nb_c <- bestrankGMF(Y_nb, gmf_nb(6), max_rank = 3L, compiled = TRUE)
  nb_r <- bestrankGMF(Y_nb, gmf_nb(6), max_rank = 3L, compiled = FALSE)
  expect_equal(nb_c$k, nb_r$k)
  expect_true(all(diff(nb_c$trace$Q[nb_c$trace$accept]) <= 1e-6))
  expect_equal(nb_c$loss, sum(nb_c$family$dev.resids(c(Y_nb), c(predict(nb_c)), rep(1, n * p))), tolerance = 1e-6)
  expect_lt(abs(nb_c$gic - nb_r$gic) / abs(nb_r$gic), 1e-3)

  # Gamma log-link (certified observed Newton C++ vs R Fisher)
  mu_g <- exp(0.5 + 0.25 * M)
  Y_g <- matrix(rgamma(n * p, shape = 25, scale = mu_g / 25), n, p)
  g_c <- bestrankGMF(Y_g, Gamma("log"), dispersion = 0.04, max_rank = 3L, compiled = TRUE)
  g_r <- bestrankGMF(Y_g, Gamma("log"), dispersion = 0.04, max_rank = 3L, compiled = FALSE)
  expect_equal(g_c$k, g_r$k)
  expect_true(all(diff(g_c$trace$Q[g_c$trace$accept]) <= 1e-6))
  expect_equal(g_c$loss, sum(g_c$family$dev.resids(c(Y_g), c(predict(g_c)), rep(1, n * p))) / 0.04, tolerance = 1e-6)
  expect_lt(abs(g_c$gic - g_r$gic) / abs(g_r$gic), 1e-3)
})
