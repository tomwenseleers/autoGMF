test_that("Semi-NMF, box upper bounds, angular decorrelation, and graph Laplacian work", {
  set.seed(11)
  U_s <- matrix(rnorm(60 * 2), 60, 2)
  V_s <- matrix(rexp(40 * 2), 40, 2)
  Y_s <- tcrossprod(U_s, V_s) + matrix(rnorm(60 * 40, sd = 0.25), 60, 40)

  # Semi-NMF: signed U, nonnegative V
  f_semi <- gmf(Y_s, family = gaussian(), nonnegative = c(FALSE, TRUE), max_rank = 4L, ncores = 2L)
  expect_true(min(f_semi$U) < -0.5)
  expect_true(min(f_semi$V) >= 0)
  expect_gt(cor(c(f_semi$mu), c(tcrossprod(U_s, V_s))), 0.98)

  # Box upper bounds
  Y_nn <- Y_s; Y_nn[Y_nn < 0] <- 0
  f_box <- gmf(Y_nn, family = gaussian(), nonnegative = TRUE, upper_bound = c(2.0, 1.5),
               max_rank = 3L, ncores = 2L)
  expect_lte(max(f_box$U), 2.0 + 1e-8)
  expect_lte(max(f_box$V), 1.5 + 1e-8)

  # Angular decorrelation reduces off-diagonal factor cosine similarity
  f_a0 <- gmf(Y_nn, family = gaussian(), nonnegative = TRUE, max_rank = 3L, angular = 0, ncores = 2L)
  f_a1 <- gmf(Y_nn, family = gaussian(), nonnegative = TRUE, max_rank = 3L, angular = 2.0, ncores = 2L)
  off_cos <- function(M) {
    if (ncol(M) < 2L) return(0)
    G <- crossprod(M); d <- sqrt(diag(G)); C <- G / outer(d, d)
    mean(abs(C[upper.tri(C)]))
  }
  expect_lt(off_cos(f_a1$V), off_cos(f_a0$V))

  # Spatial Graph-Laplacian smoothness regularisation (from adjacency matrix W)
  set.seed(22)
  coords <- expand.grid(x = 1:8, y = 1:8)
  D_sp <- as.matrix(dist(coords))
  W_sp <- Matrix::Matrix((D_sp > 0 & D_sp <= 1.05) * 1.0, sparse = TRUE)
  U_sp <- cbind(exp(-((coords$x - 2.5)^2 + (coords$y - 2.5)^2) / 6),
                exp(-((coords$x - 6.5)^2 + (coords$y - 6.5)^2) / 6))
  V_sp <- matrix(rexp(30 * 2), 30, 2)
  Y_true <- tcrossprod(U_sp, V_sp)
  Y_obs <- Y_true + matrix(rnorm(length(Y_true), sd = 1.0), nrow(Y_true), ncol(Y_true))
  Y_obs[Y_obs < 0] <- 0
  fg0 <- gmf(Y_obs, family = gaussian(), nonnegative = TRUE, max_rank = 3L, ncores = 2L)
  fg1 <- gmf(Y_obs, family = gaussian(), nonnegative = TRUE, graph_U = W_sp,
             graph_lambda = c(25.0, 0), max_rank = 3L, ncores = 2L)
  expect_lt(sqrt(mean((fg1$mu - Y_true)^2)), sqrt(mean((fg0$mu - Y_true)^2)))
})

test_that("Tweedie, Huber, auto_family, and project() work cleanly", {
  # Tweedie compound Poisson-Gamma
  set.seed(33)
  n <- 60L; p <- 40L
  mu_t <- exp(0.6 + tcrossprod(matrix(rnorm(n * 2, sd = 0.65), n, 2),
                               matrix(rnorm(p * 2, sd = 0.65), p, 2)))
  pw <- 1.5; phi <- 1.0
  lc <- mu_t^(2 - pw) / (phi * (2 - pw))
  ag <- (2 - pw) / (pw - 1); sg <- phi * (pw - 1) * mu_t^(pw - 1)
  Nc <- rpois(n * p, lc)
  Y_tw <- matrix(ifelse(Nc == 0L, 0, rgamma(n * p, shape = pmax(1, Nc) * ag, scale = sg)), n, p)
  f_tw <- gmf(Y_tw, family = tweedie(1.5, "log"), max_rank = 4L, ncores = 2L)
  expect_equal(f_tw$k, 2L)
  expect_gt(cor(c(f_tw$eta), c(log(mu_t))), 0.90)

  # Convex Huber robust factorisation under gross outliers
  Y_h_true <- tcrossprod(matrix(rnorm(n * 2), n, 2), matrix(rnorm(p * 2), p, 2))
  Y_h <- Y_h_true + matrix(rnorm(n * p, sd = 0.3), n, p)
  oi <- sample(n * p, 50L); Y_h[oi] <- Y_h[oi] + rnorm(50L, sd = 25)
  f_hub <- gmf(Y_h, family = huber(1.345), max_rank = 4L, ncores = 2L)
  expect_equal(f_hub$k, 2L)
  expect_lt(sqrt(mean((f_hub$mu - Y_h_true)^2)), 0.3)

  # Automatic distribution diagnostics
  af_tw <- auto_family(Y_tw, rank = 3L, ncores = 2L)
  expect_s3_class(af_tw, "auto_family")
  expect_true(grepl("tweedie", af_tw$recommended_name))

  # Out-of-sample frozen-loading projection with NA + shuffled column names
  set.seed(55)
  U_tr <- matrix(rexp(70 * 3), 70, 3); V_tr <- matrix(rexp(35 * 3), 35, 3)
  rownames(V_tr) <- paste0("G", 1:35)
  Y_tr <- tcrossprod(U_tr, V_tr) + matrix(rnorm(70 * 35, sd = 0.2), 70, 35)
  Y_tr[Y_tr < 0] <- 0; colnames(Y_tr) <- rownames(V_tr)
  fit_nmf <- gmf(Y_tr, family = gaussian(), nonnegative = TRUE, max_rank = 4L, ncores = 2L)
  U_te <- matrix(rexp(15 * 3), 15, 3); Y_te_true <- tcrossprod(U_te, V_tr)
  Y_te <- Y_te_true + matrix(rnorm(15 * 35, sd = 0.2), 15, 35)
  Y_te[Y_te < 0] <- 0; colnames(Y_te) <- rownames(V_tr)
  Y_te[sample(length(Y_te), 40L)] <- NA_real_
  pr <- project(fit_nmf, Y_te[, sample(35L)], ncores = 2L)
  expect_s3_class(pr, "autoGMF_projection")
  expect_gt(cor(c(pr$mu), c(Y_te_true)), 0.98)
  expect_equal(predict(fit_nmf, newdata = Y_te, type = "scores", ncores = 2L), pr$U, tolerance = 1e-6)
})

test_that("OpenCL GPU backend, CPU fallback, and SLURM/BLAS thread control work", {
  expect_true(is.logical(gpu_available()) && length(gpu_available()) == 1L)
  gi <- gpu_info()
  expect_true(is.list(gi) && is.data.frame(gi$devices) && is.character(gi$setup_hint))

  # CPU vs GPU equivalence on Poisson log-link (or silent fallback if no GPU)
  set.seed(71)
  Y_p <- matrix(rpois(80 * 50, exp(0.4 + tcrossprod(matrix(rnorm(80 * 2, sd = 0.5), 80, 2),
                                                     matrix(rnorm(50 * 2, sd = 0.5), 50, 2)))), 80, 50)
  fc <- gmf(Y_p, family = poisson("log"), max_rank = 3L, sweeps = 3L, ncores = 2L, gpu = FALSE)
  fg <- suppressWarnings(gmf(Y_p, family = poisson("log"), max_rank = 3L, sweeps = 3L, ncores = 2L, gpu = TRUE))
  expect_equal(fc$k, fg$k)
  expect_gt(cor(c(fc$eta), c(fg$eta)), 0.999)

  # SLURM core detection + BLAS runtime thread control restore
  old_s <- Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA_character_)
  old_c <- Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = NA_character_)
  on.exit({
    if (is.na(old_s)) Sys.unsetenv("SLURM_CPUS_PER_TASK") else Sys.setenv(SLURM_CPUS_PER_TASK = old_s)
    if (is.na(old_c)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv(`_R_CHECK_LIMIT_CORES_` = old_c)
  }, add = TRUE)
  Sys.unsetenv("_R_CHECK_LIMIT_CORES_")
  Sys.setenv(SLURM_CPUS_PER_TASK = "6")
  expect_lte(autoGMF:::.hpc_available_cores(), 6L)

  th <- autoGMF:::hpc_threads_cpp(0L, 0L)
  expect_true(is.list(th) && is.character(th$api))
})
