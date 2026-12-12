test_that("matrix-free sparse centring, correlation PCA, and X/Z designs match dense", {
  skip_if_not_installed("RSpectra")
  set.seed(101)
  n <- 140L; p <- 90L
  # Heterogeneous column scales and means
  U0 <- matrix(rnorm(n * 2L), n, 2L)
  V0 <- matrix(rnorm(p * 2L), p, 2L)
  scales_true <- exp(seq(-1.5, 2.5, length.out = p))
  means_true <- rnorm(p, sd = 3)
  Y_dense <- sweep(sweep(3 * tcrossprod(U0, V0) + matrix(rnorm(n * p), n, p), 2, scales_true, "*"), 2, means_true, "+")
  # Make ~75% entries zero so sparse path exercises true sparsity, plus 2 all-zero columns
  mask <- matrix(runif(n * p) < 0.25, n, p)
  Y_dense[!mask] <- 0
  Y_dense[, c(10L, 45L)] <- 0
  Y_sp <- Matrix::Matrix(Y_dense, sparse = TRUE)

  # 1. Covariance PCA (center = TRUE)
  fd <- bestrankGMF(Y_dense, center = TRUE, max_rank = 10L)
  fs <- bestrankGMF(Y_sp,    center = TRUE, max_rank = 10L)
  expect_equal(fs$k, fd$k)
  expect_equal(fs$solver, "RSpectra")
  expect_null(fs$mu)
  expect_equal(fs$dispersion, fd$dispersion, tolerance = 1e-10)
  expect_equal(fs$d, fd$d, tolerance = 1e-6)
  expect_equal(fs$center, fd$center, tolerance = 1e-12)
  expect_equal(predict(fs), predict(fd), tolerance = 1e-6)
  expect_equal(predict(fs, shrink = TRUE), predict(fd, shrink = TRUE), tolerance = 1e-6)

  # 2. Correlation PCA (center = TRUE, scale = TRUE) matches dense & prcomp
  cd <- bestrankGMF(Y_dense, center = TRUE, scale = TRUE, max_rank = 10L)
  cs <- bestrankGMF(Y_sp,    center = TRUE, scale = TRUE, max_rank = 10L)
  expect_equal(cs$k, cd$k)
  expect_equal(cs$solver, "RSpectra")
  expect_equal(cs$dispersion, cd$dispersion, tolerance = 1e-10)
  expect_equal(cs$d, cd$d, tolerance = 1e-6)
  expect_equal(cs$scale, cd$scale, tolerance = 1e-12)
  expect_equal(predict(cs), predict(cd), tolerance = 1e-6)
  expect_equal(predict(cs, shrink = TRUE), predict(cd, shrink = TRUE), tolerance = 1e-6)
  expect_equal(cs$V[c(10L, 45L), , drop = FALSE], matrix(0, 2L, cs$k), tolerance = 1e-10)

  # Verify singular values match exact correlation matrix eigenvalues
  active <- apply(Y_dense, 2, sd) > 0
  pc <- stats::prcomp(Y_dense[, active], center = TRUE, scale. = TRUE)
  expect_equal(cs$d[seq_len(min(5L, length(cs$d)))],
               pc$sdev[seq_len(min(5L, length(cs$d)))] * sqrt(n - 1), tolerance = 1e-6)

  # 3. Uncentred RMS scaling (center = FALSE, scale = TRUE)
  rd <- bestrankGMF(Y_dense, center = FALSE, scale = TRUE, max_rank = 10L)
  rs <- bestrankGMF(Y_sp,    center = FALSE, scale = TRUE, max_rank = 10L)
  expect_equal(rs$k, rd$k)
  expect_equal(rs$d, rd$d, tolerance = 1e-6)
  expect_equal(predict(rs), predict(rd), tolerance = 1e-6)

  # 4. Matrix-free sparse X/Z design projection
  X <- cbind(1, rnorm(n))
  Z <- cbind(1, seq_len(p))
  xd <- bestrankGMF(Y_dense, X = X, Z = Z, max_rank = 10L)
  xs <- bestrankGMF(Y_sp,    X = X, Z = Z, max_rank = 10L)
  expect_equal(xs$k, xd$k)
  expect_equal(xs$solver, "RSpectra")
  expect_equal(xs$dispersion, xd$dispersion, tolerance = 1e-10)
  expect_equal(xs$d, xd$d, tolerance = 1e-6)
  expect_equal(predict(xs), predict(xd), tolerance = 1e-6)
})

test_that("correlation PCA rescues rank recovery under heterogeneous variable scales", {
  set.seed(202)
  n <- 120L; p <- 80L
  # 2 real correlated factors across standardised variables (singular value ~40,
  # well above the ~25.3 GD threshold), while 5 pure-noise columns have 50x
  # larger SD so unscaled covariance PCA is swamped by noise.
  U <- qr.Q(qr(matrix(rnorm(n * 2L), n, 2L)))
  V <- qr.Q(qr(matrix(rnorm(p * 2L), p, 2L)))
  Z_std <- 40 * tcrossprod(U, V) + matrix(rnorm(n * p), n, p)
  col_sd <- c(rep(50, 5L), rep(1, p - 5L))
  Y <- sweep(Z_std, 2, col_sd, "*")

  fit_cor <- bestrankGMF(Y, center = TRUE, scale = TRUE, max_rank = 8L)
  expect_equal(fit_cor$k, 2L)

  # Independent split validation works on standardised scale
  Z_new <- 40 * tcrossprod(U, V) + matrix(rnorm(n * p), n, p)
  Y_new <- sweep(Z_new, 2, col_sd, "*")
  vt <- validate_terms(fit_cor, Y_new)
  expect_equal(nrow(vt), 2L)
  expect_true(all(vt$predictive))

  # Standardised Sparse PCA also works
  V_sp <- matrix(0, p, 2L)
  V_sp[6:17, 1L] <- rep(c(1, -1), 6L) / sqrt(12)
  V_sp[18:29, 2L] <- rep(c(1, -1), 6L) / sqrt(12)
  Y_spca <- sweep(30 * tcrossprod(U, V_sp) + matrix(rnorm(n * p), n, p), 2, col_sd, "*")
  fit_spca <- bestrankGMF(Y_spca, center = TRUE, scale = TRUE, sparse = "loadings", max_rank = 5L)
  expect_equal(fit_spca$k, 2L)
  active <- which(rowSums(fit_spca$V != 0) > 0)
  expect_gte(length(intersect(active, 6:29)), 20L)
  expect_equal(dim(predict(fit_spca)), c(n, p))
})

test_that("large sparse matrix-free correlation PCA avoids densification above 2^31 entries", {
  skip_if_not_installed("RSpectra")
  n <- 94655L; p <- 32738L
  # Rank-1 sparse signal on a 3.1-billion-entry matrix
  i_idx <- rep(seq_len(200L), each = 5L)
  j_idx <- rep(1:5, times = 200L)
  y <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = rep(10, length(i_idx)), dims = c(n, p))
  expect_no_warning(f_c <- bestrankGMF(y, center = TRUE, max_rank = 2L))
  expect_equal(f_c$k, 1L)
  expect_equal(f_c$solver, "RSpectra")
  expect_null(f_c$mu)

  expect_no_warning(f_s <- bestrankGMF(y, center = TRUE, scale = TRUE, max_rank = 2L))
  expect_equal(f_s$k, 1L)
  expect_equal(f_s$solver, "RSpectra")
  expect_null(f_s$mu)
})

test_that("invalid scale = TRUE combinations fail cleanly", {
  set.seed(1)
  y <- matrix(rpois(200, 5), 20, 10)
  expect_error(bestrankGMF(y, poisson(), center = TRUE, scale = TRUE), "Gaussian")
  expect_error(bestrankGMF(y, gaussian(), nonnegative = TRUE, scale = TRUE), "Gaussian")
  expect_error(bestrankGMF(y, gaussian(), ordered = TRUE, nonnegative = TRUE, scale = TRUE), "Gaussian")
  expect_error(bestrankGMF(y, gaussian(), X = matrix(1, 20, 1), scale = TRUE), "Gaussian")
  expect_error(bestrankGMF(y, gaussian(), offset = 1, scale = TRUE), "Gaussian")
})

test_that("OpenMP multithreading gives identical results across ncores", {
  set.seed(303)
  n <- 120L; p <- 90L
  U <- matrix(rnorm(n * 2L), n, 2L)
  V <- matrix(rnorm(p * 2L), p, 2L)
  M <- 0.4 * tcrossprod(U, V)

  # 1. Poisson log-link GMF (1-step monotone Newton fast path)
  Yp <- matrix(rpois(n * p, exp(0.8 + M)), n, p)
  f1 <- bestrankGMF(Yp, poisson(), max_rank = 4L, ncores = 1L)
  f4 <- bestrankGMF(Yp, poisson(), max_rank = 4L, ncores = 4L)
  expect_equal(f4$k, f1$k)
  expect_equal(f4$gic, f1$gic, tolerance = 1e-12)
  expect_equal(predict(f4), predict(f1), tolerance = 1e-12)

  # 2. Probit binomial GMF (general fallback path with pure C++17 erfc)
  Yb <- matrix(rbinom(n * p, 1L, stats::pnorm(M)), n, p)
  b1 <- bestrankGMF(Yb, binomial("probit"), max_rank = 3L, ncores = 1L)
  b4 <- bestrankGMF(Yb, binomial("probit"), max_rank = 3L, ncores = 4L)
  expect_equal(b4$k, b1$k)
  expect_equal(b4$gic, b1$gic, tolerance = 1e-12)
  expect_equal(predict(b4), predict(b1), tolerance = 1e-12)

  # 3. Gaussian Sparse PCA (exact closed-form path)
  Ys <- tcrossprod(U, V) + matrix(rnorm(n * p), n, p)
  s1 <- bestrankGMF(Ys, center = TRUE, sparse = "loadings", dispersion = 1, max_rank = 4L, ncores = 1L)
  s4 <- bestrankGMF(Ys, center = TRUE, sparse = "loadings", dispersion = 1, max_rank = 4L, ncores = 4L)
  expect_equal(s4$k, s1$k)
  expect_equal(s4$V, s1$V, tolerance = 1e-12)

  # 4. Wishart null calibration (exact seed reproducibility across ncores)
  set.seed(99); w1 <- white_edges(80L, 60L, 199L, 1L)
  set.seed(99); w4 <- white_edges(80L, 60L, 199L, 4L)
  expect_identical(w1, w4)

  # 5. Ordered Poisson identity mixture determinism across ncores
  i <- seq_len(120L)
  prof <- cbind(dnorm(i, 30, 3), dnorm(i, 70, 4))
  load <- rbind(c(120, 90, 0, 0, 10, 5), c(0, 0, 95, 110, 15, 0))
  Y_ord <- matrix(rpois(120L * 6L, 0.5 + prof %*% load), 120L, 6L)
  o1 <- bestrankGMF(Y_ord, poisson("identity"), nonnegative = TRUE, ordered = TRUE,
                    radius = 15L, max_rank = 6L, ncores = 1L)
  o4 <- bestrankGMF(Y_ord, poisson("identity"), nonnegative = TRUE, ordered = TRUE,
                    radius = 15L, max_rank = 6L, ncores = 4L)
  expect_equal(o4$k, o1$k)
  expect_equal(o4$gic, o1$gic, tolerance = 1e-12)

  # 6. Default ncores & validation
  expect_gte(f1$ncores, 1L)
  expect_equal(f4$ncores, 4L)
  expect_error(bestrankGMF(Ys, ncores = 0L), "positive integer")
  expect_error(bestrankGMF(Ys, ncores = 1.5), "positive integer")
  expect_error(bestrankGMF(Ys, ncores = NA_integer_), "positive integer")
})
