# Reproducible benchmark for:
#   1. Matrix-free sparse centring (center = TRUE) and correlation PCA
#      (center = TRUE, scale = TRUE) using default ncores.
#   2. Heterogeneous-scale correlation PCA vs. covariance PCA (40 replicates).
#   3. OpenMP multi-core scaling (ncores = 1 vs default ncores) across
#      Poisson GMF, Euclidean NMF, Poisson-KL NMF, NB2-NMF (metagene shape),
#      and Sparse PCA, including multi-threaded competitor comparisons.
# Run from the repository root with bestrankGMF, Matrix, RSpectra installed.

suppressPackageStartupMessages({
  library(bestrankGMF)
  library(Matrix)
})

nc_def <- bestrankGMF:::.default_ncores()
cat(sprintf("Machine cores: %d | default ncores: %d\n", parallel::detectCores(), nc_def))

time_one <- function(fn, reps = 3L) {
  start <- Sys.time()
  res <- fn()
  batch <- if (as.numeric(difftime(Sys.time(), start, units = "secs")) < 0.03) 10L else 1L
  ts <- numeric(reps)
  for (r in seq_len(reps)) {
    gc(FALSE)
    start <- Sys.time()
    for (b in seq_len(batch)) res <- fn()
    ts[r] <- as.numeric(difftime(Sys.time(), start, units = "secs")) / batch
  }
  list(seconds = median(ts), k = res)
}

args <- commandArgs(trailingOnly = TRUE)
only_c <- "--partC" %in% args

# ==============================================================================
# Part A: Matrix-free sparse centring & correlation PCA scaling (default ncores)
# ==============================================================================
if (!only_c) {
cat("\n--- Part A: Matrix-free sparse PCA & correlation PCA ---\n")
sizes <- list(
  c(1000L, 1000L, 0.005),
  c(2500L, 2500L, 0.005),
  c(5000L, 5000L, 0.005),
  c(8000L, 8000L, 0.005),
  c(94655L, 32738L, 0.0005)
)

rows_a <- list()
for (idx in seq_along(sizes)) {
  n <- as.integer(sizes[[idx]][1])
  p <- as.integer(sizes[[idx]][2])
  dens <- sizes[[idx]][3]
  set.seed(9100L + idx)
  k0 <- 5L
  nnz <- as.integer(round(as.double(n) * p * dens))
  i_n <- sample.int(n, nnz, replace = TRUE)
  j_n <- sample.int(p, nnz, replace = TRUE)
  Y <- sparseMatrix(i = i_n, j = j_n, x = rnorm(nnz) / sqrt(dens), dims = c(n, p))
  # Add k0 sparse rank-1 blocks with exact algebraic rank k0
  r_sz <- max(20L, min(80L, floor(n / (4L * k0))))
  c_sz <- max(20L, min(80L, floor(p / (4L * k0))))
  for (h in seq_len(k0)) {
    ri <- (h - 1L) * r_sz + seq_len(r_sz)
    ci <- (h - 1L) * c_sz + seq_len(c_sz)
    u <- rnorm(r_sz, mean = 0.8, sd = 0.8); u <- u / sqrt(sum(u^2))
    v <- rnorm(c_sz, mean = 0.8, sd = 0.8); v <- v / sqrt(sum(v^2))
    Y <- Y + sparseMatrix(
      i = rep(ri, times = c_sz),
      j = rep(ci, each = r_sz),
      x = as.numeric(outer(u, v)) * (5.0 * sqrt(max(n, p))),
      dims = c(n, p)
    )
  }
  Y <- as(Y, "dgCMatrix")
  reps <- if (n >= 50000L) 2L else 3L
  sp_mb <- as.numeric(object.size(Y)) / 1024^2
  dn_mb <- as.double(n) * p * 8 / 1024^2

  r_unc <- time_one(function() bestrankGMF(Y, dispersion = 1, max_rank = 15L, ncores = nc_def)$k, reps = reps)
  r_cen <- time_one(function() bestrankGMF(Y, center = TRUE, dispersion = 1, max_rank = 15L, ncores = nc_def)$k, reps = reps)
  r_cor <- time_one(function() bestrankGMF(Y, center = TRUE, scale = TRUE, dispersion = 1, max_rank = 15L, ncores = nc_def)$k, reps = reps)

  rows_a[[length(rows_a) + 1L]] <- data.frame(
    n = n, p = p, nnz = length(Y@x), sparse_mb = round(sp_mb, 2), dense_mb = round(dn_mb, 1),
    ncores = nc_def,
    method = c("sparse_uncentred", "sparse_centred_pca", "sparse_correlation_pca"),
    k = c(r_unc$k, r_cen$k, r_cor$k),
    seconds = c(r_unc$seconds, r_cen$seconds, r_cor$seconds),
    stringsAsFactors = FALSE
  )

  if (n <= 2500L) {
    r_full <- time_one(function() {
      Yd <- base::scale(as.matrix(Y), center = TRUE, scale = TRUE)
      Yd[!is.finite(Yd)] <- 0
      s <- svd(Yd, nu = 0, nv = 0)$d
      sum(s^2 > bestrankGMF:::gmf_gd_penalty(n - 1L, p))
    }, reps = if (n <= 1000L) reps else 1L)
    rows_a[[length(rows_a) + 1L]] <- data.frame(
      n = n, p = p, nnz = length(Y@x), sparse_mb = round(sp_mb, 2), dense_mb = round(dn_mb, 1),
      ncores = nc_def,
      method = "dense_scale_full_svd",
      k = r_full$k,
      seconds = r_full$seconds,
      stringsAsFactors = FALSE
    )
  }
}
tab_a <- do.call(rbind, rows_a)
write.csv(tab_a, "benchmarks/results/sparse_correlation.csv", row.names = FALSE)
print(tab_a)

# ==============================================================================
# Part B: Correlation PCA vs Covariance PCA under heterogeneous variable scales
# ==============================================================================
cat("\n--- Part B: Correlation PCA vs Covariance PCA (40 reps) ---\n")
n <- 150L; p <- 100L; k0 <- 3L; nrep <- 40L
col_sd <- c(rep(20, 10L), rep(1, p - 10L))
rows_b <- list()
for (rep_id in seq_len(nrep)) {
  set.seed(9000L + rep_id)
  U <- qr.Q(qr(matrix(rnorm(n * k0), n, k0)))
  V <- qr.Q(qr(matrix(rnorm(p * k0), p, k0)))
  V[1:10, ] <- 0
  V <- qr.Q(qr(V))
  S_true <- U %*% diag(c(38, 33, 29)) %*% t(V)
  Z <- S_true + matrix(rnorm(n * p), n, p)
  Y <- sweep(Z, 2, col_sd, "*")
  for (ic in c("prediction", "support")) {
    f_cov <- bestrankGMF(Y, center = TRUE, scale = FALSE, ic = ic, max_rank = 12L, ncores = nc_def)
    f_cor <- bestrankGMF(Y, center = TRUE, scale = TRUE,  ic = ic, max_rank = 12L, ncores = nc_def)
    subspace_r2 <- function(fit) {
      if (fit$k == 0L) return(0)
      Qu <- qr.Q(qr(fit$U))
      sum((crossprod(Qu, U))^2) / k0
    }
    rows_b[[length(rows_b) + 1L]] <- data.frame(
      rep = rep_id, ic = ic, truth = k0,
      method = c("covariance_pca", "correlation_pca"),
      k = c(f_cov$k, f_cor$k),
      exact = c(f_cov$k == k0, f_cor$k == k0),
      subspace_r2 = c(subspace_r2(f_cov), subspace_r2(f_cor)),
      stringsAsFactors = FALSE
    )
  }
}
tab_b <- do.call(rbind, rows_b)
write.csv(tab_b, "benchmarks/results/correlation_pca.csv", row.names = FALSE)
print(aggregate(cbind(k, exact, subspace_r2) ~ ic + method, data = tab_b, FUN = mean))
}

# ==============================================================================
# Part C: OpenMP Multi-Core Scaling (ncores = 1 vs default ncores)
# ==============================================================================
cat(sprintf("\n--- Part C: OpenMP scaling (1 core vs %d cores) ---\n", nc_def))
rows_c <- list()
add_c <- function(regime, n, p, k0, nc, k, secs) {
  rows_c[[length(rows_c) + 1L]] <<- data.frame(
    regime = regime, n = n, p = p, truth = k0, ncores = nc, k = k, seconds = secs,
    stringsAsFactors = FALSE
  )
  cat(sprintf("%-18s %6dx%-4d ncores=%d  k=%d/%d  %.3fs\n", regime, n, p, nc, k, k0, secs))
}

# C1: Poisson GMF with X, Z covariates (400x300, 600x450, 1000x600)
for (sz in list(c(400L, 300L), c(600L, 450L), c(1000L, 600L))) {
  n <- sz[1]; p <- sz[2]; k0 <- 3L; cap <- 7L
  set.seed(9200L + n)
  X <- cbind(1, rep(0:1, length.out = n))
  Z <- matrix(scale(rnorm(p)), p, 1L)
  U <- qr.resid(qr(X), matrix(rnorm(n * k0), n, k0))
  V <- qr.resid(qr(Z), matrix(rnorm(p * k0), p, k0))
  eta <- 1.2 + tcrossprod(X, cbind(rnorm(p, 0, 0.2), rnorm(p, 0, 0.15))) +
         tcrossprod(matrix(rnorm(n, 0, 0.15), n, 1L), Z) + 0.35 * tcrossprod(U, V)
  Y <- matrix(rpois(n * p, exp(eta)), n, p)
  for (nc in c(1L, nc_def)) {
    r <- time_one(function() bestrankGMF(Y, poisson(), X = X, Z = Z, max_rank = cap,
                                         materialize = FALSE, ncores = nc)$k, reps = 2L)
    add_c("GMF_Poisson", n, p, k0, nc, r$k, r$seconds)
  }
}

# C2: Poisson-KL NMF (400x300, 600x450)
for (sz in list(c(400L, 300L), c(600L, 450L))) {
  n <- sz[1]; p <- sz[2]; k0 <- 4L; cap <- 8L
  set.seed(9300L + n)
  U <- matrix(rexp(n * k0, 1.5), n, k0)
  V <- matrix(rexp(p * k0, 1.5), p, k0)
  Y <- matrix(rpois(n * p, 0.5 + 3.0 * tcrossprod(U, V)), n, p)
  for (nc in c(1L, nc_def)) {
    r <- time_one(function() bestrankGMF(Y, poisson("identity"), nonnegative = TRUE, offset = 0.5,
                                         max_rank = cap, materialize = FALSE, ncores = nc)$k, reps = 2L)
    add_c("NMF_PoissonKL", n, p, k0, nc, r$k, r$seconds)
  }
}

# C3: NB2-NMF tall single-cell metagene shape (10,000 cells x 64 metagenes, k0 = 6)
set.seed(9500L)
n <- 10000L; p <- 64L; k0 <- 6L; cap <- 12L
U <- matrix(rexp(n * k0, 1.2), n, k0)
V <- matrix(rexp(p * k0, 1.0), p, k0)
Y_sc <- matrix(rnbinom(n * p, mu = 0.5 + 4.0 * tcrossprod(U, V), size = 5), n, p)
for (nc in c(1L, nc_def)) {
  r <- time_one(function() bestrankGMF(Y_sc, gmf_nb(5, link = "identity"), nonnegative = TRUE,
                                       intercept = FALSE, offset = 0.5, max_rank = cap,
                                       sweeps = 2L, cycles = 1L, anchors = 0L,
                                       materialize = FALSE, ncores = nc)$k, reps = 2L)
  add_c("NB2_NMF_10k_cells", n, p, k0, nc, r$k, r$seconds)
}

# C4: Gamma / Itakura-Saito NMF (400x300, 600x450)
for (sz in list(c(400L, 300L), c(600L, 450L))) {
  n <- sz[1]; p <- sz[2]; k0 <- 4L; cap <- 8L
  set.seed(9550L + n)
  U <- matrix(rexp(n * k0, 1.5), n, k0)
  V <- matrix(rexp(p * k0, 1.5), p, k0)
  mu_is <- 0.5 + 3.0 * tcrossprod(U, V)
  Y_is <- matrix(rgamma(n * p, shape = 25, scale = mu_is / 25), n, p)
  for (nc in c(1L, nc_def)) {
    r <- time_one(function() bestrankGMF(Y_is, Gamma("identity"), nonnegative = TRUE, offset = 0.5,
                                         dispersion = 0.04, max_rank = cap,
                                         materialize = FALSE, ncores = nc)$k, reps = 2L)
    add_c("NMF_ItakuraSaito", n, p, k0, nc, r$k, r$seconds)
  }
}

# C5: Euclidean NMF (600x450)
set.seed(9600L)
n <- 600L; p <- 450L; k0 <- 4L; cap <- 8L
U <- matrix(rexp(n * k0, 1.5), n, k0)
V <- matrix(rexp(p * k0, 1.5), p, k0)
Y_e <- pmax(4.0 * tcrossprod(U, V) + matrix(rnorm(n * p), n, p), 0)
for (nc in c(1L, nc_def)) {
  r <- time_one(function() bestrankGMF(Y_e, gaussian(), nonnegative = TRUE, dispersion = 1,
                                       max_rank = cap, materialize = FALSE, ncores = nc)$k, reps = 2L)
  add_c("NMF_Euclidean", n, p, k0, nc, r$k, r$seconds)
}

tab_c <- do.call(rbind, rows_c)
write.csv(tab_c, "benchmarks/results/openmp_scaling.csv", row.names = FALSE)

# Print speedup table
s1 <- subset(tab_c, ncores == 1L)
s2 <- subset(tab_c, ncores == nc_def)
m <- merge(s1, s2, by = c("regime", "n", "p", "truth"), suffixes = c("_1core", "_multicore"))
m$speedup <- round(m$seconds_1core / m$seconds_multicore, 2)
stopifnot(all(m$k_1core == m$k_multicore))
print(m[, c("regime", "n", "p", "k_1core", "seconds_1core", "seconds_multicore", "speedup")])
