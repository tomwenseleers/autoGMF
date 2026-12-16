test_that("ordplot, plot, and autoplot produce valid ggplot2 objects for bestrankGMF", {
  set.seed(31)
  n <- 36; p <- 20
  grp <- factor(rep(c("A", "B", "C"), each = 12))
  U <- cbind(c(rep(-2, 12), rep(0, 12), rep(2, 12)),
             c(rep(1, 12), rep(-2, 12), rep(1, 12)))
  V <- matrix(rnorm(p * 2), p, 2)
  Y <- U %*% t(V) + matrix(rnorm(n * p, sd = 0.4), n, p)
  rownames(Y) <- paste0("Sample", seq_len(n))
  colnames(Y) <- paste0("Var", seq_len(p))

  fit <- bestrankGMF(Y, family = gaussian(), column_intercept = TRUE, ncores = 1L)
  expect_gte(fit$k, 2L)

  p1 <- ordplot(fit, groups = grp, ellipse = TRUE, hull = TRUE, spider = TRUE,
                top_loadings = 6L, repel = FALSE)
  expect_s3_class(p1, "ggplot")

  p2 <- plot(fit, type = "scores", groups = grp)
  expect_s3_class(p2, "ggplot")

  p3 <- ggplot2::autoplot(fit, type = "scree")
  expect_s3_class(p3, "ggplot")

  # Test rank-1 edge case
  Y1 <- outer(rnorm(30, sd = 3), rnorm(15)) + matrix(rnorm(450, sd = 0.5), 30, 15)
  f1 <- bestrankGMF(Y1, family = gaussian(), column_intercept = TRUE, ncores = 1L)
  expect_equal(f1$k, 1L)
  p_one <- ordplot(f1, groups = factor(rep(c("X", "Y"), each = 15)))
  expect_s3_class(p_one, "ggplot")
})
