test_that("sparse SVD handles dimension products above the integer limit", {
  y <- Matrix::sparseMatrix(i=1L, j=1L, x=1, dims=c(94655L,32738L))
  size <- 94655 * 32738
  # The variance pilot sees only one nonzero entry and uses the energy fallback.
  expect_no_warning(z <- bestrankGMF(y, max_rank=0L))
  expect_equal(z$dispersion * size, 1)
  expect_null(z$mu)
  expect_true(is.finite(.weights_sv(size, nrow(y), ncol(y))))
  skip_if_not_installed("RSpectra")
  set.seed(45)
  expect_no_warning(f <- bestrankGMF(y, max_rank=1L))
  expect_equal(f$k, 1)
  expect_null(f$mu)
  h <- size - sum(dim(y))
  expect_equal(f$shrunken$weights, sqrt(h^2-4*size)/size)
})
