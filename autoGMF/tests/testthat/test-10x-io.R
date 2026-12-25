test_that("read_10x and write_10x work for 10x .mtx.gz directories, .h5 files, and direct gmf(path)", {
  set.seed(101)
  n <- 60L; p <- 40L
  eta <- outer(rnorm(n, 0, 0.7), rnorm(p, 0, 0.7))
  Y <- Matrix::Matrix(matrix(stats::rpois(n * p, exp(-0.4 + eta)), n, p), sparse = TRUE)
  rownames(Y) <- paste0("Cell", seq_len(n))
  colnames(Y) <- paste0("Gene", seq_len(p))

  d10x <- tempfile("gmf_10x_")
  on.exit(unlink(d10x, recursive = TRUE), add = TRUE)
  write_10x(Y, d10x, format = "mtx", gzip = TRUE)
  Y_rt <- read_10x(d10x)
  expect_s4_class(Y_rt, "dgCMatrix")
  expect_equal(dim(Y_rt), c(n, p))
  expect_equal(sum(abs(Y_rt - Y)), 0)
  expect_equal(length(attr(Y_rt, "offset")), n)

  fit <- gmf(d10x, family = stats::poisson(), max_rank = 3L, ncores = 2L)
  expect_s3_class(fit, "autoGMF")
  expect_equal(nrow(fit$U), n)

  if (requireNamespace("rhdf5", quietly = TRUE)) {
    h5_f <- tempfile("gmf_10x_", fileext = ".h5")
    on.exit(unlink(h5_f), add = TRUE)
    write_10x(Y, h5_f, format = "h5")
    Y_h5 <- read_10x(h5_f)
    expect_s4_class(Y_h5, "dgCMatrix")
    expect_equal(dim(Y_h5), c(n, p))
    expect_equal(sum(abs(Y_h5 - Y)), 0)
  }
})
