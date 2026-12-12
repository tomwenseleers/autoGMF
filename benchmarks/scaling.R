# Empirical time-complexity scaling benchmark comparing bestrankGMF automatic
# rank selection against competing automatic-rank methods across four regimes:
#   (A) Dense & sparse truncated SVD (adaptive Krylov vs. full SVD + GD)
#   (B) Exponential-family GMF (bestrankGMF vs. sgdGMF Onatski+AIRWLS & 3-fold CV)
#   (C) Nonnegative matrix factorisation (bestrankGMF vs. RcppML CV & NNLM CV)
#   (D) High-dimensional Sparse PCA (n = 100, p = 100..2000)
library(bestrankGMF)
library(Matrix)
suppressPackageStartupMessages(library(NMF))

time_one <- function(expr, reps = 3L) {
  # Choose the batch size from a warm-up. Never amend short timings by hand.
  # Reset the seed for repeated measurements of a stochastic calculation.
  state <- .Random.seed
  start <- Sys.time()
  res <- expr()
  batch <- if(as.numeric(difftime(Sys.time(),start,units="secs"))<.025)20L else 1L
  ts <- numeric(reps)
  for(i in seq_len(reps)){
    assign(".Random.seed",state,envir=.GlobalEnv)
    gc(FALSE)
    start <- Sys.time()
    for(j in seq_len(batch))res <- expr()
    ts[i] <- as.numeric(difftime(Sys.time(),start,units="secs"))/batch
  }
  stopifnot(all(is.finite(ts)),min(ts)>0,length(res)==1L)
  list(seconds=median(ts),res=res)
}

run_scaling <- function() {
  rows <- list()
  add <- function(regime, n, p, method, truth, k, seconds) {
    rows[[length(rows) + 1L]] <<- data.frame(
      regime = regime, n = n, p = p, entries = as.numeric(n) * as.numeric(p),
      method = method, truth = truth, k = k, seconds = seconds,
      stringsAsFactors = FALSE
    )
    cat(sprintf("%-14s %5dx%-5d %-22s k=%d/%d  %.4fs\n", regime, n, p, method, k, truth, seconds))
    flush.console()
  }

  # ------------------------------------------------------------------
  # Regime A1: Dense SVD automatic rank selection (n = p, k0 = 5)
  # ------------------------------------------------------------------
  for (n in c(250L, 500L, 1000L, 2000L, 3000L)) {
    set.seed(9000L + n)
    k0 <- 5L
    U <- qr.Q(qr(matrix(rnorm(n * k0), n, k0)))
    V <- qr.Q(qr(matrix(rnorm(n * k0), n, k0)))
    Y <- tcrossprod(sweep(U, 2L, seq(4, 3, length.out = k0) * sqrt(n), "*"), V) +
         matrix(rnorm(n * n), n, n)
    reps <- if (n <= 1000L) 3L else 2L

    r1 <- time_one(function() {
      f <- bestrankGMF(Y, dispersion = 1, max_rank = 15L, materialize = FALSE)
      f$k
    }, reps = reps)
    add("SVD_dense", n, n, "bestrankGMF", k0, r1$res, r1$seconds)

    r2 <- time_one(function() {
      s <- svd(Y)
      th <- sqrt(bestrankGMF:::gmf_gd_penalty(n, n))
      sum(s$d > th)
    }, reps = if (n <= 2000L) reps else 1L)
    add("SVD_dense", n, n, "Full_SVD_GD", k0, r2$res, r2$seconds)
  }

  # ------------------------------------------------------------------
  # Regime A2: Sparse SVD automatic rank selection (0.5% nnz, k0 = 5)
  # ------------------------------------------------------------------
  for (n in c(1000L, 2500L, 5000L, 8000L)) {
    set.seed(9100L + n)
    k0 <- 5L
    Y <- rsparsematrix(n, n, density = 0.005) / sqrt(0.005)
    for (i in seq_len(k0)) Y[i, i] <- Y[i, i] + 4.5 * sqrt(n)
    r1 <- time_one(function() {
      f <- bestrankGMF(Y, dispersion = 1, max_rank = 15L, materialize = FALSE)
      f$k
    }, reps = 3L)
    add("SVD_sparse", n, n, "bestrankGMF_sparse", k0, r1$res, r1$seconds)
  }

  # ------------------------------------------------------------------
  # Regime B: Exponential-Family GMF (Poisson log-link with X, Z, k0 = 3, Kmax = 7)
  # ------------------------------------------------------------------
  for (sz in list(c(120L, 90L), c(240L, 180L), c(400L, 300L), c(600L, 450L))) {
    n <- sz[1]; p <- sz[2]; k0 <- 3L; cap <- 7L
    set.seed(9200L + n)
    X <- cbind(1, rep(0:1, length.out = n))
    Z <- matrix(scale(rnorm(p)), p, 1L)
    U <- qr.resid(qr(X), matrix(rnorm(n * k0), n, k0))
    V <- qr.resid(qr(Z), matrix(rnorm(p * k0), p, k0))
    eta <- 1.2 + tcrossprod(X, cbind(rnorm(p, 0, 0.2), rnorm(p, 0, 0.15))) +
           tcrossprod(matrix(rnorm(n, 0, 0.15), n, 1L), Z) + 0.35 * tcrossprod(U, V)
    Y <- matrix(rpois(n * p, exp(eta)), n, p)
    reps <- if (n <= 240L) 2L else 1L

    # 1. bestrankGMF (automatic rank with checked Newton proposals)
    r1 <- time_one(function() {
      f <- bestrankGMF(Y, poisson(), X = X, Z = Z, max_rank = cap, ic = "prediction")
      f$k
    }, reps = reps)
    add("GMF_Poisson", n, p, "bestrankGMF", k0, r1$res, r1$seconds)

    # 2. sgdGMF: Onatski rank + AIRWLS fit
    r2 <- time_one(function() {
      rk <- sgdGMF::sgdgmf.rank(Y, X = X, Z = Z, family = poisson(), maxcomp = cap,
                                method = "onatski", type.reg = "glm")
      khat <- max(1L, min(cap, rk$ncomp))
      sgdGMF::sgdgmf.fit(Y, X = X, Z = Z, family = poisson(), ncomp = khat,
                         method = "airwls", control.alg = list(maxiter = 50))
      khat
    }, reps = reps)
    add("GMF_Poisson", n, p, "sgdGMF_Onatski_AIRWLS", k0, r2$res, r2$seconds)

    # 3. sgdGMF: 3-fold CV over k = 1..7 (only up to 400x300 to stay reasonable)
    if (n <= 400L) {
      r3 <- time_one(function() {
        cv <- sgdGMF::sgdgmf.cv(Y, X = X, Z = Z, family = poisson(),
                                ncomps = 1:cap, method = "airwls",
                                control.alg = list(maxiter = 30),
                                control.cv = list(nfolds = 3, refit = TRUE, verbose = FALSE, parallel = FALSE))
        khat <- cv$summary$ncomp[which.min(cv$summary$dev)]
        as.integer(khat)
      }, reps = 1L)
      add("GMF_Poisson", n, p, "sgdGMF_CV3", k0, r3$res, r3$seconds)
    }
  }

  # ------------------------------------------------------------------
  # Regime C: Euclidean & KL-Poisson NMF automatic rank (k0 = 4, Kmax = 8)
  # ------------------------------------------------------------------
  for (sz in list(c(120L, 90L), c(240L, 180L), c(400L, 300L), c(600L, 450L))) {
    n <- sz[1]; p <- sz[2]; k0 <- 4L; cap <- 8L
    set.seed(9300L + n)
    U <- matrix(runif(n * k0), n, k0); U[U < 0.5] <- 0
    V <- matrix(runif(p * k0), p, k0); V[V < 0.5] <- 0
    Y_g <- pmax(6 * tcrossprod(U, V) + matrix(rnorm(n * p, sd = 0.5), n, p), 0)
    Y_p <- matrix(rpois(n * p, 0.5 + 20 * tcrossprod(U, V)), n, p)
    reps <- if (n <= 240L) 2L else 1L

    # Euclidean NMF: bestrankGMF vs RcppML speckled CV (k=1..8, 3 reps) vs NNLM 3-fold CV
    rg1 <- time_one(function() {
      f <- bestrankGMF(Y_g, gaussian(), nonnegative = TRUE, dispersion = 0.25,
                       max_rank = cap, ic = "prediction")
      f$k
    }, reps = reps)
    add("NMF_Euclidean", n, p, "bestrankGMF", k0, rg1$res, rg1$seconds)

    rg2 <- time_one(function() {
      cv_list <- lapply(1:3, function(s) {
        RcppML::nmf(Y_g, k = 1:cap, test_fraction = 0.1, seed = s,
                    tol = 1e-4, maxit = 100, verbose = FALSE)
      })
      cv <- do.call(rbind, cv_list)
      agg <- aggregate(test_mse ~ k, cv, mean)
      khat <- agg$k[which.min(agg$test_mse)]
      RcppML::nmf(Y_g, k = khat, seed = 1L, tol = 1e-4, maxit = 100, verbose = FALSE)
      as.integer(khat)
    }, reps = reps)
    add("NMF_Euclidean", n, p, "RcppML_CV3", k0, rg2$res, rg2$seconds)

    if (n <= 240L) {
      rg_nmf <- time_one(function() {
        # Classic NMF::nmf rank survey (Lee-Seung, 3 runs per rank k = 2..cap, single-threaded)
        res <- NMF::nmf(pmax(Y_g, 1e-6), rank = 2:cap, method = "lee", nrun = 3L,
                        seed = 123L, .options = "-p")
        coph <- res$measures$cophenetic
        as.integer(res$measures$rank[which.max(coph)])
      }, reps = 1L)
      add("NMF_Euclidean", n, p, "NMF_pkg_survey", k0, rg_nmf$res, rg_nmf$seconds)
    }

    if (n <= 400L) {
      rg3 <- time_one(function() {
        # 3-fold missing-entry CV with NNLM::nnmf (single-threaded)
        errs <- numeric(cap)
        folds <- matrix(sample.int(3L, n * p, replace = TRUE), n, p)
        for (kk in 1:cap) {
          e_fold <- 0
          for (fl in 1:3) {
            A_tr <- Y_g; A_tr[folds == fl] <- NA
            fit <- NNLM::nnmf(A_tr, k = kk, loss = "mse", method = "scd",
                              max.iter = 80L, n.threads = 1L, verbose = 0L, show.warning = FALSE)
            pred <- fit$W %*% fit$H
            e_fold <- e_fold + mean((Y_g[folds == fl] - pred[folds == fl])^2)
          }
          errs[kk] <- e_fold / 3
        }
        which.min(errs)
      }, reps = 1L)
      add("NMF_Euclidean", n, p, "NNLM_CV3", k0, rg3$res, rg3$seconds)
    }

    # Poisson-KL NMF: bestrankGMF vs NNLM MKL 3-fold CV
    rp1 <- time_one(function() {
      f <- bestrankGMF(Y_p, poisson("identity"), nonnegative = TRUE, offset = 0.5,
                       max_rank = cap, ic = "prediction")
      f$k
    }, reps = reps)
    add("NMF_PoissonKL", n, p, "bestrankGMF", k0, rp1$res, rp1$seconds)

    if (n <= 400L) {
      rp2 <- time_one(function() {
        errs <- numeric(cap)
        folds <- matrix(sample.int(3L, n * p, replace = TRUE), n, p)
        for (kk in 1:cap) {
          e_fold <- 0
          for (fl in 1:3) {
            A_tr <- Y_p; A_tr[folds == fl] <- NA
            fit <- NNLM::nnmf(A_tr, k = kk, loss = "mkl", method = "scd",
                              max.iter = 80L, n.threads = 1L, verbose = 0L, show.warning = FALSE)
            pred <- pmax(fit$W %*% fit$H, 1e-8)
            y_te <- Y_p[folds == fl]
            e_fold <- e_fold + mean(pred - y_te * log(pred))
          }
          errs[kk] <- e_fold / 3
        }
        which.min(errs)
      }, reps = 1L)
      add("NMF_PoissonKL", n, p, "NNLM_MKL_CV3", k0, rp2$res, rp2$seconds)
    }
  }

  # ------------------------------------------------------------------
  # Regime D: High-Dimensional Sparse PCA scaling (n = 100, p = 100..2000)
  # ------------------------------------------------------------------
  for (p in c(100L, 250L, 500L, 1000L, 2000L)) {
    n <- 100L; k0 <- 3L
    set.seed(9400L + p)
    V0 <- matrix(0, p, k0)
    for (h in 1:k0) V0[(1:12) + (h - 1L) * 12L, h] <- rep(c(1, -1), 6L) / sqrt(12)
    U0 <- matrix(rnorm(n * k0), n, k0)
    Y <- sqrt(2.5 * sqrt(p / n)) * tcrossprod(U0, V0) + matrix(rnorm(n * p), n, p)
    r1 <- time_one(function() {
      f <- bestrankGMF(Y, sparse = "loadings", center = TRUE, dispersion = 1,
                       max_rank = 6L, ic = "prediction")
      f$k
    }, reps = 2L)
    add("Sparse_PCA", n, p, "bestrankGMF_SparsePCA", k0, r1$res, r1$seconds)
  }

  do.call(rbind, rows)
}

if (sys.nframe() == 0L) {
  dir.create("runs/results", recursive = TRUE, showWarnings = FALSE)
  res <- run_scaling()
  write.csv(res, "runs/results/scaling_repeat.csv", row.names = FALSE)
  print(res)
}
