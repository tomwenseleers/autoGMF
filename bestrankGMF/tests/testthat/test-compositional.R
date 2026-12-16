test_that("row_intercept and column_intercept match center aliases identically", {
  set.seed(11)
  n <- 35; p <- 24
  U <- cbind(rnorm(n), rnorm(n))
  V <- cbind(rnorm(p), rnorm(p))
  Y <- outer(rnorm(n, 0, 2), rep(1, p)) + outer(rep(1, n), rnorm(p, 0, 2)) +
    U %*% diag(c(6, 4)) %*% t(V) + matrix(rnorm(n * p, sd = 0.5), n, p)
  rownames(Y) <- paste0("S", seq_len(n))
  colnames(Y) <- paste0("F", seq_len(p))

  f_new <- bestrankGMF(Y, family = gaussian(), column_intercept = TRUE, row_intercept = TRUE, ncores = 1L)
  f_old <- bestrankGMF(Y, family = gaussian(), center = "both", ncores = 1L)
  expect_equal(f_new$k, f_old$k)
  expect_equal(predict(f_new), predict(f_old), tolerance = 1e-10)
  expect_true(f_new$column_intercept)
  expect_true(f_new$row_intercept)
  expect_identical(rownames(f_new$U), rownames(Y))
  expect_identical(rownames(f_new$V), colnames(Y))

  expect_error(
    bestrankGMF(Y, column_intercept = FALSE, center = TRUE, ncores = 1L),
    "Conflicting"
  )
})

test_that("Multinomial / compositional Poisson GMF satisfies Baker exact row-sum and scale invariance", {
  set.seed(21)
  n <- 40; p <- 25
  u1 <- rnorm(n); u2 <- rnorm(n)
  v1 <- rnorm(p); v1 <- v1 - mean(v1)
  v2 <- rnorm(p); v2 <- v2 - mean(v2)
  eta <- outer(log(runif(n, 20, 200)), rep(1, p)) +
    outer(rep(1, n), rnorm(p, -1.0, 0.5)) +
    outer(u1, v1) * 0.65 + outer(u2, v2) * 0.55
  mu <- exp(eta)
  Y <- matrix(rpois(n * p, mu), n, p)
  colnames(Y) <- paste0("OTU", seq_len(p))

  fit <- bestrankGMF(Y, family = poisson("log"),
                     row_intercept = TRUE, column_intercept = TRUE,
                     ic = "prediction", ncores = 1L)
  expect_equal(fit$k, 2L)

  # Exact row-sum conservation (Baker Poisson-Multinomial theorem)
  mu_hat <- predict(fit, type = "response")
  expect_equal(rowSums(mu_hat), rowSums(Y), tolerance = 1e-2)

  # CLR loadings have exact zero column sum
  V_clr <- clr_loadings(fit)
  expect_equal(unname(colSums(V_clr)), rep(0, fit$k), tolerance = 1e-12)
  expect_identical(rownames(V_clr), colnames(Y))

  # Fitted compositions live on simplex
  Pi <- fitted_compositions(fit)
  expect_equal(unname(rowSums(Pi)), rep(1, n), tolerance = 1e-12)
  expect_true(all(Pi >= 0))
})

test_that("coda_transform implements CLR, ILR, ALR, and CAC cleanly", {
  Y <- matrix(c(0, 5, 10, 2,
                1, 0, 8, 12,
                4, 6, 0, 10), nrow = 3, byrow = TRUE)
  colnames(Y) <- paste0("T", 1:4)

  clr_y <- coda_transform(Y, "clr", pseudocount = 0.5)
  expect_equal(unname(rowSums(clr_y)), rep(0, 3), tolerance = 1e-12)

  ilr_y <- coda_transform(Y, "ilr", pseudocount = 0.5)
  expect_equal(dim(ilr_y), c(3L, 3L))
  # ILR is an isometry of CLR: Euclidean distances match identically
  expect_equal(as.numeric(dist(ilr_y)), as.numeric(dist(clr_y)), tolerance = 1e-12)

  cac_y <- coda_transform(Y, "cac")
  expect_equal(unname(rowSums(cac_y)), rep(0, 3), tolerance = 1e-12)

  alr_y <- coda_transform(Y, "alr", pseudocount = 0.5, ref = 4L)
  expect_equal(ncol(alr_y), 3L)
})
