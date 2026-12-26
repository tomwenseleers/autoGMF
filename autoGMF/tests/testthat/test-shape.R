is_unimodal <- function(v, tol = 1e-6) {
  ap <- which.max(v)
  (ap == 1L || all(diff(v[seq_len(ap)]) >= -tol)) &&
    (ap == length(v) || all(diff(v[ap:length(v)]) <= tol))
}

is_logconcave <- function(v, tol = 1e-5) {
  if (any(v < -1e-9)) return(FALSE)
  nz <- which(v > 0)
  if (!length(nz)) return(TRUE)
  if (any(diff(nz) != 1L)) return(FALSE) # contiguous support
  if (length(nz) <= 2L) return(TRUE)
  all(diff(log(v[nz]), differences = 2L) <= tol)
}

test_that("autoGMF per-mode unimodal and logconcave constraints enforce exact geometry across families", {
  set.seed(42)
  n <- 50L; p <- 16L
  t_grid <- seq_len(n)
  # Two overlapping asymmetric log-concave peaks (Gaussian + skewed EMG-like)
  h1 <- exp(-0.5 * ((t_grid - 16) / 3.5)^2)
  h2 <- ifelse(t_grid >= 26, (t_grid - 25)^2 * exp(-(t_grid - 25) / 3.2), 0)
  h1 <- h1 / max(h1); h2 <- h2 / max(h2)
  v1 <- c(rep(2.5, 6), rep(0.2, 10))
  v2 <- c(rep(0.1, 6), rep(2.2, 6), rep(0.3, 4))
  M <- outer(h1, v1) + outer(h2, v2)

  # 1. Gaussian identity with unimodal mode 1 and unconstrained mode 2
  Yg <- M + matrix(rnorm(n * p, sd = 0.12), n, p)
  fg_uni <- gmf(Yg, family = gaussian(), nonnegative = TRUE,
                shape = c("unimodal", "none"), max_rank = 3L, ncores = 1L)
  expect_equal(fg_uni$k, 2L)
  expect_equal(fg_uni$shape, c("unimodal", "none"))
  for (q in seq_len(fg_uni$k)) expect_true(is_unimodal(fg_uni$U[, q]))
  expect_lt(mean((predict(fg_uni) - M)^2), 0.02)

  # 2. Poisson identity with logconcave mode 1 and unconstrained mode 2
  Yp <- matrix(rpois(n * p, 2 + 25 * M), n, p)
  fp_lc <- gmf(Yp, family = poisson("identity"), nonnegative = TRUE,
               offset = 2, shape = c("logconcave", "none"), max_rank = 3L, ncores = 1L)
  expect_equal(fp_lc$k, 2L)
  expect_equal(fp_lc$shape, c("logconcave", "none"))
  for (q in seq_len(fp_lc$k)) expect_true(is_logconcave(fp_lc$U[, q]))

  # 3. Signed loadings (nonnegative = FALSE) with logconcave positive profiles on mode 1
  vs1 <- c(rep(2, 8), rep(-1.8, 8))
  vs2 <- c(rep(-1.5, 5), rep(2.2, 6), rep(-1.2, 5))
  Ms <- outer(h1, vs1) + outer(h2, vs2)
  Ygs <- Ms + matrix(rnorm(n * p, sd = 0.1), n, p)
  fgs <- gmf(Ygs, family = gaussian(), nonnegative = FALSE,
             shape = c("logconcave", "none"), max_rank = 3L, ncores = 1L)
  expect_equal(fgs$k, 2L)
  for (q in seq_len(fgs$k)) expect_true(is_logconcave(fgs$U[, q]))
  expect_lt(mean((predict(fgs) - Ms)^2), 0.02)

  # 4. Poisson log-link with concave mode 1 (gives log-concave exp(u) on mean scale)
  u_conc <- -0.02 * (t_grid - 25)^2 + 1.2
  v_load <- rnorm(p, sd = 0.5)
  Ypl <- matrix(rpois(n * p, exp(0.8 + outer(u_conc, v_load))), n, p)
  fpl <- gmf(Ypl, family = poisson("log"), shape = c("logconcave", "none"),
             max_rank = 2L, ncores = 1L)
  expect_gte(fpl$k, 1L)
  for (q in seq_len(fpl$k)) {
    expect_true(all(diff(fpl$U[, q], differences = 2L) <= 1e-5))
  }

  # 5. Missing values (NA) work cleanly with shape constraints
  Yg_na <- Yg
  Yg_na[sample.int(length(Yg_na), 60L)] <- NA
  fg_na <- gmf(Yg_na, family = gaussian(), nonnegative = TRUE,
               shape = c("logconcave", "none"), max_rank = 3L, ncores = 1L)
  expect_equal(fg_na$k, 2L)
  for (q in seq_len(fg_na$k)) expect_true(is_logconcave(fg_na$U[, q]))
})

test_that("autoGMF ordered=TRUE supports unimodal and logconcave profile shapes", {
  set.seed(123)
  n <- 90L; p <- 12L
  t_grid <- seq_len(n)
  h1 <- exp(-0.5 * ((t_grid - 25) / 3.0)^2)
  h2 <- ifelse(t_grid >= 50, (t_grid - 49)^1.5 * exp(-(t_grid - 49) / 2.8), 0)
  h1 <- h1 / max(h1); h2 <- h2 / max(h2)
  v1 <- c(rep(40, 5), rep(0, 7))
  v2 <- c(rep(0, 4), rep(35, 5), rep(0, 3))
  mu <- 1.0 + outer(h1, v1) + outer(h2, v2)
  Y <- matrix(rpois(n * p, mu), n, p)

  fo_uni <- gmf(Y, family = poisson("identity"), nonnegative = TRUE,
                ordered = TRUE, radius = 18L, offset = 1.0,
                shape = c("unimodal", "none"), max_rank = 5L, ncores = 1L)
  expect_equal(fo_uni$k, 2L)
  expect_equal(fo_uni$shape, c("unimodal", "none"))
  U_uni <- as.matrix(fo_uni$U)
  for (q in seq_len(fo_uni$k)) expect_true(is_unimodal(U_uni[, q]))

  fo_lc <- gmf(Y, family = poisson("identity"), nonnegative = TRUE,
               ordered = TRUE, radius = 18L, offset = 1.0,
               shape = c("logconcave", "none"), max_rank = 5L, ncores = 1L)
  expect_equal(fo_lc$k, 2L)
  expect_equal(fo_lc$shape, c("logconcave", "none"))
  U_lc <- as.matrix(fo_lc$U)
  for (q in seq_len(fo_lc$k)) expect_true(is_logconcave(U_lc[, q]))
})
