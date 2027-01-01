test_that("native complex gmf recovers rank, shrinks, and predicts Hermitianly", {
  set.seed(11)
  n <- 36L; p <- 28L
  U <- matrix(complex(real = rnorm(n * 2L), imaginary = rnorm(n * 2L)), n, 2L)
  V <- matrix(complex(real = rnorm(p * 2L), imaginary = rnorm(p * 2L)), p, 2L)
  Y0 <- 4.0 * (U %*% Conj(t(V)))
  Y <- Y0 + matrix(complex(real = rnorm(n * p, 0, 0.35), imaginary = rnorm(n * p, 0, 0.35)), n, p)

  fit <- gmf(Y, ic = "prediction", ncores = 1L)
  expect_s3_class(fit, "autoGMF")
  expect_true(isTRUE(fit$is_complex))
  expect_equal(fit$k, 2L)
  Yhat <- predict(fit)
  expect_true(is.complex(Yhat))
  expect_lt(sqrt(sum(Mod(Yhat - Y0)^2) / sum(Mod(Y0)^2)), 0.12)

  # Canonical phase gauge: largest-magnitude entry in each column of V is real > 0
  for (q in seq_len(fit$k)) {
    jm <- which.max(Mod(fit$V[, q]))
    expect_lt(abs(Im(fit$V[jm, q])), 1e-10)
    expect_gt(Re(fit$V[jm, q]), 0)
  }

  # Split-sample universal inference confirms both complex components
  Y_val <- Y0 + matrix(complex(real = rnorm(n * p, 0, 0.35), imaginary = rnorm(n * p, 0, 0.35)), n, p)
  vt <- validate_terms(fit, Y_val, control = "FWER", alpha = 0.05)
  expect_equal(nrow(vt), 2L)
  expect_true(all(vt$confirmed))
})

test_that("complex EM-SVD completion, mixed real/complex modes, and complex_sparse work", {
  set.seed(22)
  n <- 32L; p <- 24L
  U <- matrix(complex(real = rnorm(n * 2L), imaginary = rnorm(n * 2L)), n, 2L)
  V <- matrix(abs(rnorm(p * 2L)) + 0.5, p, 2L)
  Y0 <- 3.5 * (U %*% t(V))
  Y <- Y0 + matrix(complex(real = rnorm(n * p, 0, 0.25), imaginary = rnorm(n * p, 0, 0.25)), n, p)

  # Missing entries completion
  Y_na <- Y
  Y_na[sample.int(n * p, round(0.35 * n * p))] <- NA_complex_
  fit_na <- gmf(Y_na, ic = "prediction", ncores = 1L)
  expect_equal(fit_na$k, 2L)
  expect_lt(sqrt(sum(Mod(fit_na$mu - Y0)^2) / sum(Mod(Y0)^2)), 0.20)

  # Mixed complex U x real nonnegative V
  fit_mix <- gmf(Y, nonnegative = c(FALSE, TRUE), ic = "prediction", max_rank = 5L, ncores = 1L)
  expect_equal(fit_mix$k, 2L)
  expect_true(all(abs(Im(fit_mix$V)) < 1e-12))
  expect_true(all(Re(fit_mix$V) >= 0))

  # Sparse complex matrix SVD without densification
  re_sp <- Matrix::rsparsematrix(40L, 30L, density = 0.2)
  im_sp <- Matrix::rsparsematrix(40L, 30L, density = 0.2)
  cs <- complex_sparse(re_sp, im_sp)
  expect_equal(dim(cs), c(40L, 30L))
  fit_sp <- gmf(cs, max_rank = 4L, ncores = 1L)
  expect_true(isTRUE(fit_sp$is_complex))
})

test_that("stft_matrix/istft_signal exact round-trip and complex_nmf separation work", {
  set.seed(33)
  fs <- 16000
  tt <- (0:2047) / fs
  s1 <- sin(2 * pi * 1200 * tt) * exp(-((tt - 0.04) / 0.015)^2)
  s2 <- sin(2 * pi * 4200 * tt) * exp(-((tt - 0.08) / 0.015)^2)
  mix <- s1 + s2
  S <- stft_matrix(mix, n_fft = 256L, hop = 64L)
  rec <- istft_signal(S)
  expect_lt(max(abs(rec - mix)), 1e-10)

  cn <- complex_nmf(S, k = 2L, max_iter = 60L, ncores = 1L)
  expect_s3_class(cn, "autoGMF_cnmf")
  expect_equal(cn$k, 2L)
  # Exact mixture conservation: sum of separated complex spectrograms equals S
  S_sum <- cn$sources[[1L]] + cn$sources[[2L]]
  expect_lt(max(Mod(S_sum - S)), 1e-5)
})
