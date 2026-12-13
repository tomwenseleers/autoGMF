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

test_that("row centring and joint double centring work on dense, sparse, and GLM fits", {
  skip_if_not_installed("RSpectra")
  set.seed(404)
  n <- 100L; p <- 80L
  row_eff <- rnorm(n, sd = 2)
  col_eff <- rnorm(p, sd = 2)
  U <- qr.Q(qr(scale(matrix(rnorm(n * 2L), n, 2L), scale = FALSE)))
  V <- qr.Q(qr(scale(matrix(rnorm(p * 2L), p, 2L), scale = FALSE)))
  Y <- outer(row_eff, rep(1, p)) + outer(rep(1, n), col_eff) +
       40 * tcrossprod(U, V) + matrix(rnorm(n * p), n, p)

  # Column centring equivalence
  f_ct <- bestrankGMF(Y, center = TRUE, dispersion = 1, max_rank = 6L)
  f_cc <- bestrankGMF(Y, center = "columns", dispersion = 1, max_rank = 6L)
  expect_equal(predict(f_cc), predict(f_ct), tolerance = 1e-12)

  # Row centring equivalence (dense & sparse)
  f_r  <- bestrankGMF(Y, center = "rows", dispersion = 1, max_rank = 6L)
  f_rz <- bestrankGMF(Y, Z = matrix(1, p, 1L), dispersion = 1, max_rank = 6L)
  expect_equal(f_r$k, f_rz$k)
  expect_equal(predict(f_r), predict(f_rz), tolerance = 1e-8)

  # Joint column + row (double) centring equivalence (dense & sparse)
  f_b  <- bestrankGMF(Y, center = "both", dispersion = 1, max_rank = 6L)
  f_d  <- bestrankGMF(Y, center = "double", dispersion = 1, max_rank = 6L)
  f_xz <- bestrankGMF(Y, X = matrix(1, n, 1L), Z = matrix(1, p, 1L), dispersion = 1, max_rank = 6L)
  expect_equal(f_b$k, 2L)
  expect_equal(predict(f_b), predict(f_xz), tolerance = 1e-8)
  expect_equal(predict(f_d), predict(f_xz), tolerance = 1e-12)

  # Sparse dgCMatrix matrix-free row & double centring
  Y_sp <- Y; Y_sp[abs(Y_sp) < 1.5] <- 0
  Y_sp <- Matrix::Matrix(Y_sp, sparse = TRUE)
  fs_r <- bestrankGMF(Y_sp, center = "rows", dispersion = 1, max_rank = 6L)
  fd_r <- bestrankGMF(as.matrix(Y_sp), center = "rows", dispersion = 1, max_rank = 6L)
  expect_equal(fs_r$k, fd_r$k)
  expect_equal(predict(fs_r), predict(fd_r), tolerance = 1e-6)

  fs_b <- bestrankGMF(Y_sp, center = "both", dispersion = 1, max_rank = 6L)
  fd_b <- bestrankGMF(as.matrix(Y_sp), center = "both", dispersion = 1, max_rank = 6L)
  expect_equal(fs_b$k, fd_b$k)
  expect_equal(fs_b$solver, "RSpectra")
  expect_equal(predict(fs_b), predict(fd_b), tolerance = 1e-6)

  # Double-centred Poisson GLM-PCA (row + column main effects)
  Y_p <- matrix(rpois(n * p, exp(0.8 + 0.25 * outer(row_eff, rep(1, p)) +
                                 0.25 * outer(rep(1, n), col_eff) +
                                 25 * tcrossprod(U, V))), n, p)
  fp_b <- bestrankGMF(Y_p, poisson("log"), center = "both", max_rank = 4L)
  expect_equal(fp_b$k, 2L)
  expect_equal(dim(fp_b$A), c(p, 1L))
  expect_equal(dim(fp_b$B), c(n, 1L))

  # Invalid center + scale combinations
  expect_error(bestrankGMF(Y, center = "invalid"), "center")
  expect_error(bestrankGMF(Y, center = "both", scale = TRUE), "row centring")
})

test_that("sparse exponential-family GMF and sparse NMF work across noise families", {
  set.seed(505)
  n <- 90L; p <- 70L
  L <- matrix(0, n, 2L); R <- matrix(0, p, 2L)
  L[1:30, 1L] <- runif(30, 1.5, 3.0); L[45:75, 2L] <- runif(31, 1.5, 3.0)
  R[1:25, 1L] <- runif(25, 0.8, 1.6); R[35:60, 2L] <- runif(26, 0.8, 1.6)

  # Sparse Poisson GMF (log link, signed sparse loadings)
  Yp_log <- matrix(rpois(n * p, exp(0.4 + 0.45 * tcrossprod(L, R))), n, p)
  f_sp_gmf <- bestrankGMF(Yp_log, poisson("log"), center = TRUE, sparse = "loadings", max_rank = 4L)
  expect_gte(f_sp_gmf$k, 1L)
  expect_true(any(f_sp_gmf$V == 0))

  # Sparse Poisson-KL NMF (identity link, two-sided sparse nonnegative)
  Yp_id <- matrix(rpois(n * p, 0.5 + 3.0 * tcrossprod(L, R)), n, p)
  f_sp_kl <- bestrankGMF(Yp_id, poisson("identity"), nonnegative = TRUE, sparse = "both",
                         offset = 0.5, max_rank = 4L)
  expect_equal(f_sp_kl$k, 2L)
  expect_true(any(f_sp_kl$U == 0) && any(f_sp_kl$V == 0))

  # Sparse Gamma / Itakura-Saito NMF (identity link, two-sided sparse nonnegative)
  mu_g <- 0.5 + 3.0 * tcrossprod(L, R)
  Yg_id <- matrix(rgamma(n * p, shape = 25, scale = mu_g / 25), n, p)
  f_sp_is <- bestrankGMF(Yg_id, Gamma("identity"), nonnegative = TRUE, sparse = "both",
                         offset = 0.5, dispersion = 0.04, max_rank = 4L)
  expect_equal(f_sp_is$k, 2L)
  expect_true(any(f_sp_is$U == 0) && any(f_sp_is$V == 0))
})
