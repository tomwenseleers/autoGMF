# Multi-family matrix completion, diploid SNP genotype imputation,
# multi-omics cross-assay completion (breast.TCGA & nutrimouse),
# and evolutionary/phylogenetic comparative analysis (ape::carnivora).
.libPaths("C:/R/R-4.5.0/library")
suppressPackageStartupMessages({
  library(autoGMF)
  library(ggplot2)
  library(patchwork)
  library(ape)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoGMF/benchmarks/results"
fig_dir <- "c:/Users/bherr/Documents/Github/autoGMF/autoGMF-paper/source/figures"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

subspace_r2 <- function(U_true, U_hat) {
  if (is.null(U_hat) || ncol(U_hat) == 0L) return(0)
  k_use <- min(ncol(U_true), ncol(U_hat))
  Q1 <- qr.Q(qr(scale(U_true, center = TRUE, scale = FALSE)))
  Q2 <- qr.Q(qr(scale(U_hat[, seq_len(k_use), drop = FALSE], center = TRUE, scale = FALSE)))
  mean(svd(crossprod(Q1, Q2))$d^2)
}

r2_score <- function(truth, pred) {
  1 - sum((truth - pred)^2) / sum((truth - mean(truth))^2)
}

# ==============================================================================
# PART A: Multi-family Exponential-Family Matrix Completion Grid (0-60% NA)
# ==============================================================================
cat("=== Part A: Multi-family Matrix Completion Grid ===\n")
set.seed(20261)
n_m <- 100L; p_m <- 80L; k_m <- 3L; nrep_m <- 8L
miss_levels <- c(0.0, 0.2, 0.4, 0.6)

make_mat <- function(n, p, k, nn = FALSE) {
  if (nn) {
    U <- matrix(rexp(n * k, 0.8), n, k)
    V <- matrix(rexp(p * k, 0.8), p, k)
    U <- sweep(U, 2L, sqrt(colSums(U^2)), "/")
    V <- sweep(V, 2L, sqrt(colSums(V^2)), "/")
  } else {
    U <- qr.Q(qr(matrix(rnorm(n * k), n, k)))
    V <- qr.Q(qr(matrix(rnorm(p * k), p, k)))
  }
  list(U = U, V = V)
}

grid_rows <- list()
for (fam_nm in c("Gaussian GMF", "Poisson-KL NMF", "Poisson-log GMF", "NB2-log GMF", "Binomial-logit (w=5)")) {
  for (mf in miss_levels) {
    exact_cnt <- 0L; null_ok <- 0L; r2_vec <- numeric(nrep_m); tm_vec <- numeric(nrep_m)
    for (rep in seq_len(nrep_m)) {
      set.seed(30000L + match(fam_nm, c("Gaussian GMF","Poisson-KL NMF","Poisson-log GMF","NB2-log GMF","Binomial-logit (w=5)")) * 1000L + round(mf * 100) * 20L + rep)
      mask <- if (mf > 0) matrix(runif(n_m * p_m) < mf, n_m, p_m) else matrix(FALSE, n_m, p_m)
      if (fam_nm == "Gaussian GMF") {
        uv <- make_mat(n_m, p_m, k_m, FALSE)
        M <- uv$U %*% diag(c(50, 42, 36)) %*% t(uv$V)
        Y <- M + matrix(rnorm(n_m * p_m), n_m, p_m)
        Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
        t0 <- proc.time()[3]
        fit <- gmf(Y_in, family = gaussian(), ic = "prediction", max_rank = 6L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        pr <- predict(fit, shrink = TRUE)
        idx <- if (mf > 0) mask else matrix(TRUE, n_m, p_m)
        r2_vec[rep] <- r2_score(M[idx], pr[idx])
        exact_cnt <- exact_cnt + (fit$k == k_m)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rnorm(n_m * p_m), n_m, p_m); Yn[mask] <- NA_real_
          fn <- gmf(Yn, family = gaussian(), dispersion = 1, ic = "prediction", max_rank = 4L, ncores = 4L)
          null_ok <- null_ok + (fn$k == 0L)
        }
      } else if (fam_nm == "Poisson-KL NMF") {
        uv <- make_mat(n_m, p_m, k_m, TRUE)
        M <- 0.5 + uv$U %*% diag(c(1800, 1500, 1200)) %*% t(uv$V)
        Y <- matrix(rpois(n_m * p_m, M), n_m, p_m)
        Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
        t0 <- proc.time()[3]
        fit <- gmf(Y_in, family = poisson("identity"), nonnegative = TRUE, ic = "prediction", max_rank = 6L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        pr <- predict(fit)
        idx <- if (mf > 0) mask else matrix(TRUE, n_m, p_m)
        r2_vec[rep] <- r2_score(M[idx], pr[idx])
        exact_cnt <- exact_cnt + (fit$k == k_m)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rpois(n_m * p_m, 5), n_m, p_m); Yn[mask] <- NA_real_
          fn <- gmf(Yn, family = poisson("identity"), nonnegative = TRUE, intercept = TRUE, ic = "prediction", max_rank = 4L, ncores = 4L)
          null_ok <- null_ok + (fn$k == 0L)
        }
      } else if (fam_nm == "Poisson-log GMF") {
        uv <- make_mat(n_m, p_m, k_m, FALSE)
        eta <- 1.6 + uv$U %*% diag(c(26, 22, 18)) %*% t(uv$V)
        Y <- matrix(rpois(n_m * p_m, exp(eta)), n_m, p_m)
        Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
        t0 <- proc.time()[3]
        fit <- gmf(Y_in, family = poisson("log"), ic = "prediction", max_rank = 6L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        pr <- predict(fit, type = "link")
        idx <- if (mf > 0) mask else matrix(TRUE, n_m, p_m)
        r2_vec[rep] <- r2_score(eta[idx], pr[idx])
        exact_cnt <- exact_cnt + (fit$k == k_m)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rpois(n_m * p_m, 5), n_m, p_m); Yn[mask] <- NA_real_
          fn <- gmf(Yn, family = poisson("log"), ic = "prediction", max_rank = 4L, ncores = 4L)
          null_ok <- null_ok + (fn$k == 0L)
        }
      } else if (fam_nm == "NB2-log GMF") {
        uv <- make_mat(n_m, p_m, k_m, FALSE)
        eta <- 1.8 + uv$U %*% diag(c(32, 26, 22)) %*% t(uv$V)
        Y <- matrix(rnbinom(n_m * p_m, mu = exp(eta), size = 6), n_m, p_m)
        Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
        t0 <- proc.time()[3]
        fit <- gmf(Y_in, family = gmf_nb(), ic = "prediction", max_rank = 6L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        pr <- predict(fit, type = "link")
        idx <- if (mf > 0) mask else matrix(TRUE, n_m, p_m)
        r2_vec[rep] <- r2_score(eta[idx], pr[idx])
        exact_cnt <- exact_cnt + (fit$k == k_m)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rnbinom(n_m * p_m, mu = 6, size = 6), n_m, p_m); Yn[mask] <- NA_real_
          fn <- gmf(Yn, family = gmf_nb(), ic = "prediction", max_rank = 4L, ncores = 4L)
          null_ok <- null_ok + (fn$k == 0L)
        }
      } else {
        # Binomial-logit (trials = 5)
        uv <- make_mat(n_m, p_m, k_m, FALSE)
        eta <- uv$U %*% diag(c(55, 46, 38)) %*% t(uv$V)
        P_true <- plogis(eta)
        Y <- matrix(rbinom(n_m * p_m, size = 5L, prob = P_true) / 5, n_m, p_m)
        Y_in <- Y; if (mf > 0) Y_in[mask] <- NA_real_
        t0 <- proc.time()[3]
        fit <- gmf(Y_in, family = binomial("logit"), trials = 5L,
                   ic = "prediction", max_rank = 6L, ncores = 4L)
        tm_vec[rep] <- proc.time()[3] - t0
        pr <- predict(fit, type = "response")
        idx <- if (mf > 0) mask else matrix(TRUE, n_m, p_m)
        r2_vec[rep] <- r2_score(P_true[idx], pr[idx])
        exact_cnt <- exact_cnt + (fit$k == k_m)
        if (rep <= 4L && mf == 0.2) {
          Yn <- matrix(rbinom(n_m * p_m, 5L, 0.3) / 5, n_m, p_m); Yn[mask] <- NA_real_
          fn <- gmf(Yn, family = binomial("logit"), trials = 5L, ic = "prediction", max_rank = 4L, ncores = 4L)
          null_ok <- null_ok + (fn$k == 0L)
        }
      }
    }
    grid_rows[[length(grid_rows) + 1L]] <- data.frame(
      family = fam_nm, missing_pct = 100 * mf,
      exact_rank_rate = exact_cnt / nrep_m,
      null_exact_20pct = if (mf == 0.2) null_ok / 4 else NA_real_,
      mean_r2 = mean(r2_vec), sd_r2 = sd(r2_vec), mean_time_s = mean(tm_vec)
    )
    cat(sprintf("  %-22s %2.0f%% NA: exact=%3.0f%%  R2=%.4f  time=%.2fs\n",
                fam_nm, 100 * mf, 100 * exact_cnt / nrep_m, mean(r2_vec), mean(tm_vec)))
  }
}
df_grid <- do.call(rbind, grid_rows)
write.csv(df_grid, file.path(res_dir, "matrix_completion_grid.csv"), row.names = FALSE)

# ==============================================================================
# PART B: Diploid SNP Genotype Imputation & Ancestry Structure (240 x 300)
# ==============================================================================
cat("=== Part B: Diploid SNP Genotype Imputation & Ancestry ===\n")
n_snp <- 240L; p_snp <- 300L; k_snp <- 3L; nrep_s <- 6L
snp_rows <- list()
for (mf in c(0.10, 0.20, 0.40)) {
  for (rep in seq_len(nrep_s)) {
    set.seed(50000L + round(mf * 100) * 50L + rep)
    # Admixed 4-population ancestry on 3-D simplex (Dirichlet(0.4, 0.4, 0.4, 0.4))
    G <- matrix(rgamma(n_snp * 4L, shape = 0.4), n_snp, 4L)
    admix <- G / rowSums(G)
    U_true <- scale(admix[, 1:3], center = TRUE, scale = FALSE)
    # Realistic MAF baseline logit in [-2.2, 0.0] + population divergence loadings
    alpha_j <- runif(p_snp, -2.2, 0.2)
    V_true <- matrix(rnorm(p_snp * k_snp, sd = 2.6), p_snp, k_snp)
    eta_true <- sweep(U_true %*% t(V_true), 2L, alpha_j, "+")
    P_true <- plogis(eta_true)
    G_obs <- matrix(rbinom(n_snp * p_snp, size = 2L, prob = P_true), n_snp, p_snp)
    Y_prop <- G_obs / 2
    mask <- matrix(runif(n_snp * p_snp) < mf, n_snp, p_snp)
    Y_na <- Y_prop; Y_na[mask] <- NA_real_

    # 1. autoGMF Binomial-logit (prediction)
    t0 <- proc.time()[3]
    fit_bin_p <- gmf(Y_na, family = binomial("logit"), trials = 2L, column_intercept = TRUE,
                     ic = "prediction", max_rank = 6L, ncores = 4L)
    t_bin_p <- proc.time()[3] - t0
    P_bin_p <- predict(fit_bin_p, type = "response")

    # 2. autoGMF Binomial-logit (support)
    fit_bin_s <- gmf(Y_na, family = binomial("logit"), trials = 2L, column_intercept = TRUE,
                     ic = "support", max_rank = 6L, ncores = 4L)
    P_bin_s <- predict(fit_bin_s, type = "response")

    # 3. autoGMF Gaussian identity (prediction)
    t0 <- proc.time()[3]
    fit_gau <- gmf(Y_na, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 6L, ncores = 4L)
    t_gau <- proc.time()[3] - t0
    P_gau <- pmin(1 - 1e-6, pmax(1e-6, predict(fit_gau, type = "response")))

    # 4. Allele-frequency mean baseline
    col_p <- colMeans(Y_na, na.rm = TRUE)
    P_mean <- matrix(rep(col_p, each = n_snp), n_snp, p_snp)
    P_mean <- pmin(1 - 1e-6, pmax(1e-6, P_mean))

    eval_snp <- function(name, P_hat, k_hat, U_hat, tm) {
      dos_true <- G_obs[mask]
      dos_hat  <- 2 * P_hat[mask]
      call_hat <- round(dos_hat)
      ll <- mean(dbinom(dos_true, size = 2L, prob = pmin(1 - 1e-7, pmax(1e-7, P_hat[mask])), log = TRUE))
      data.frame(
        missing_pct = 100 * mf, rep = rep, method = name, k_hat = k_hat,
        exact_k = as.integer(k_hat == k_snp),
        prob_r2 = r2_score(P_true[mask], P_hat[mask]),
        dosage_r2 = r2_score(dos_true, dos_hat),
        genotype_acc = mean(call_hat == dos_true),
        log_lik = ll,
        ancestry_r2 = if (is.null(U_hat)) 0 else subspace_r2(U_true, U_hat),
        time_s = tm
      )
    }
    snp_rows[[length(snp_rows) + 1L]] <- eval_snp("Binomial-logit GMF (pred.)", P_bin_p, fit_bin_p$k, fit_bin_p$U, t_bin_p)
    snp_rows[[length(snp_rows) + 1L]] <- eval_snp("Binomial-logit GMF (sup.)", P_bin_s, fit_bin_s$k, fit_bin_s$U, NA_real_)
    snp_rows[[length(snp_rows) + 1L]] <- eval_snp("Gaussian GMF (pred.)", P_gau, fit_gau$k, fit_gau$U, t_gau)
    snp_rows[[length(snp_rows) + 1L]] <- eval_snp("Allele-freq mean", P_mean, 0L, NULL, 0)
  }
}
df_snp_raw <- do.call(rbind, snp_rows)
df_snp <- aggregate(cbind(exact_k, k_hat, prob_r2, dosage_r2, genotype_acc, log_lik, ancestry_r2) ~ missing_pct + method,
                    data = df_snp_raw, FUN = mean)
write.csv(df_snp, file.path(res_dir, "snp_imputation.csv"), row.names = FALSE)
print(df_snp)

# ==============================================================================
# PART C: Multi-Omics Cross-Assay Matrix Completion (breast.TCGA & nutrimouse)
# ==============================================================================
cat("=== Part C: Multi-Omics Matrix Completion (breast.TCGA & nutrimouse) ===\n")
data(breast.TCGA, package = "mixOmics")
X_tcga <- cbind(breast.TCGA$data.train$mirna, breast.TCGA$data.train$mrna, breast.TCGA$data.train$protein)
p_mi <- ncol(breast.TCGA$data.train$mirna)
p_mr <- ncol(breast.TCGA$data.train$mrna)
p_pr <- ncol(breast.TCGA$data.train$protein)
idx_prot <- (p_mi + p_mr + 1L):ncol(X_tcga)

# Standardise features cleanly using full-matrix or fold-wise stats
mo_rows <- list()

# C1: breast.TCGA 5-fold WHOLE-PROTEOMICS BLOCK imputation (150 x 526, 142 proteins masked per fold)
set.seed(60001)
folds_tcga <- sample(rep(1:5, length.out = nrow(X_tcga)))
for (fd in 1:5) {
  te <- which(folds_tcga == fd)
  tr <- which(folds_tcga != fd)
  # Standardise each feature by training-sample mean & SD (zero leakage)
  mu_tr <- colMeans(X_tcga[tr, , drop = FALSE])
  sd_tr <- apply(X_tcga[tr, , drop = FALSE], 2L, sd)
  sd_tr[sd_tr < 1e-8] <- 1
  Z <- sweep(sweep(X_tcga, 2L, mu_tr, "-"), 2L, sd_tr, "/")
  Z_mask <- Z
  Z_mask[te, idx_prot] <- NA_real_

  t0 <- proc.time()[3]
  fit_p <- gmf(Z_mask, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 25L, ncores = 4L)
  tm_p <- proc.time()[3] - t0
  pr_p <- predict(fit_p, shrink = TRUE)

  fit_s <- gmf(Z_mask, family = gaussian(), center = TRUE, ic = "support", max_rank = 25L, ncores = 4L)
  pr_s <- predict(fit_s)

  # Fixed 2-PC completion comparison
  fit_2 <- gmf(Z_mask, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 2L, ncores = 4L)
  pr_2 <- predict(fit_2, shrink = TRUE)

  truth_blk <- Z[te, idx_prot]
  mean_blk  <- matrix(0, length(te), length(idx_prot)) # training mean = 0 on standardized scale
  med_cor <- function(Tmat, Pmat) median(vapply(seq_len(ncol(Tmat)), function(j) cor(Tmat[, j], Pmat[, j]), 0.), na.rm = TRUE)

  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "TCGA Breast (150x526)", task = "Whole proteomics block (5-fold)",
    fold = fd, method = "autoGMF (prediction)", k_hat = fit_p$k,
    r2 = r2_score(truth_blk, pr_p[te, idx_prot]),
    rmse = sqrt(mean((truth_blk - pr_p[te, idx_prot])^2)),
    median_feat_cor = med_cor(truth_blk, pr_p[te, idx_prot]), time_s = tm_p
  )
  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "TCGA Breast (150x526)", task = "Whole proteomics block (5-fold)",
    fold = fd, method = "autoGMF (support)", k_hat = fit_s$k,
    r2 = r2_score(truth_blk, pr_s[te, idx_prot]),
    rmse = sqrt(mean((truth_blk - pr_s[te, idx_prot])^2)),
    median_feat_cor = med_cor(truth_blk, pr_s[te, idx_prot]), time_s = NA_real_
  )
  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "TCGA Breast (150x526)", task = "Whole proteomics block (5-fold)",
    fold = fd, method = "Fixed 2-PC GMF", k_hat = fit_2$k,
    r2 = r2_score(truth_blk, pr_2[te, idx_prot]),
    rmse = sqrt(mean((truth_blk - pr_2[te, idx_prot])^2)),
    median_feat_cor = med_cor(truth_blk, pr_2[te, idx_prot]), time_s = NA_real_
  )
  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "TCGA Breast (150x526)", task = "Whole proteomics block (5-fold)",
    fold = fd, method = "Feature mean", k_hat = 0L,
    r2 = r2_score(truth_blk, mean_blk),
    rmse = sqrt(mean((truth_blk - mean_blk)^2)),
    median_feat_cor = 0, time_s = 0
  )
}

# C2: breast.TCGA 20% random MCAR multi-omics completion (5 reps)
Z_tcga_std <- scale(X_tcga)
for (fd in 1:5) {
  set.seed(61000L + fd)
  mk <- matrix(runif(length(Z_tcga_std)) < 0.20, nrow(Z_tcga_std), ncol(Z_tcga_std))
  Zm <- Z_tcga_std; Zm[mk] <- NA_real_
  t0 <- proc.time()[3]
  fp <- gmf(Zm, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 25L, ncores = 4L)
  tm <- proc.time()[3] - t0
  fs <- gmf(Zm, family = gaussian(), center = TRUE, ic = "support", max_rank = 25L, ncores = 4L)
  f2 <- gmf(Zm, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 2L, ncores = 4L)
  cm <- matrix(rep(colMeans(Zm, na.rm = TRUE), each = nrow(Zm)), nrow(Zm), ncol(Zm))
  for (it in list(list("autoGMF (prediction)", fp, tm, TRUE), list("autoGMF (support)", fs, NA_real_, FALSE), list("Fixed 2-PC GMF", f2, NA_real_, TRUE))) {
    pr <- predict(it[[2]], shrink = it[[4]])
    mo_rows[[length(mo_rows) + 1L]] <- data.frame(
      dataset = "TCGA Breast (150x526)", task = "20% random MCAR", fold = fd,
      method = it[[1]], k_hat = it[[2]]$k, r2 = r2_score(Z_tcga_std[mk], pr[mk]),
      rmse = sqrt(mean((Z_tcga_std[mk] - pr[mk])^2)), median_feat_cor = cor(Z_tcga_std[mk], pr[mk]), time_s = it[[3]]
    )
  }
  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "TCGA Breast (150x526)", task = "20% random MCAR", fold = fd,
    method = "Feature mean", k_hat = 0L, r2 = r2_score(Z_tcga_std[mk], cm[mk]),
    rmse = sqrt(mean((Z_tcga_std[mk] - cm[mk])^2)), median_feat_cor = 0, time_s = 0
  )
}

# C3: nutrimouse (40 x 141: 120 hepatic genes + 21 fatty acids) — whole-lipidomics 5-fold block & 25% MCAR
data(nutrimouse, package = "mixOmics")
X_nut <- cbind(as.matrix(nutrimouse$gene), as.matrix(nutrimouse$lipid))
idx_lip <- 121:141
set.seed(62001)
folds_nut <- sample(rep(1:5, length.out = nrow(X_nut)))
for (fd in 1:5) {
  te <- which(folds_nut == fd); tr <- which(folds_nut != fd)
  mu_tr <- colMeans(X_nut[tr, , drop = FALSE]); sd_tr <- apply(X_nut[tr, , drop = FALSE], 2L, sd); sd_tr[sd_tr < 1e-8] <- 1
  Z <- sweep(sweep(X_nut, 2L, mu_tr, "-"), 2L, sd_tr, "/")
  Zm <- Z; Zm[te, idx_lip] <- NA_real_
  t0 <- proc.time()[3]
  fp <- gmf(Zm, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 15L, ncores = 4L)
  tm <- proc.time()[3] - t0
  fs <- gmf(Zm, family = gaussian(), center = TRUE, ic = "support", max_rank = 15L, ncores = 4L)
  f2 <- gmf(Zm, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 2L, ncores = 4L)
  truth_blk <- Z[te, idx_lip]
  for (it in list(list("autoGMF (prediction)", fp, tm, TRUE), list("autoGMF (support)", fs, NA_real_, FALSE), list("Fixed 2-PC GMF", f2, NA_real_, TRUE))) {
    pr <- predict(it[[2]], shrink = it[[4]])
    mo_rows[[length(mo_rows) + 1L]] <- data.frame(
      dataset = "Nutrimouse (40x141)", task = "Whole lipidomics block (5-fold)", fold = fd,
      method = it[[1]], k_hat = it[[2]]$k, r2 = r2_score(truth_blk, pr[te, idx_lip]),
      rmse = sqrt(mean((truth_blk - pr[te, idx_lip])^2)),
      median_feat_cor = cor(as.numeric(truth_blk), as.numeric(pr[te, idx_lip])), time_s = it[[3]]
    )
  }
  mo_rows[[length(mo_rows) + 1L]] <- data.frame(
    dataset = "Nutrimouse (40x141)", task = "Whole lipidomics block (5-fold)", fold = fd,
    method = "Feature mean", k_hat = 0L, r2 = r2_score(truth_blk, matrix(0, length(te), length(idx_lip))),
    rmse = sqrt(mean(truth_blk^2)), median_feat_cor = 0, time_s = 0
  )
}
df_mo_raw <- do.call(rbind, mo_rows)
df_mo <- aggregate(cbind(k_hat, r2, rmse, median_feat_cor) ~ dataset + task + method, data = df_mo_raw, FUN = mean)
write.csv(df_mo, file.path(res_dir, "multiomics_completion.csv"), row.names = FALSE)
print(df_mo)

# ==============================================================================
# PART D: Evolutionary / Phylogenetic Comparative Analysis (ape::carnivora)
# ==============================================================================
cat("=== Part D: Evolutionary & Phylogenetic Analysis (ape::carnivora) ===\n")
data(carnivora, package = "ape")
# Build taxonomic phylogeny with Grafen branch lengths -> phylogenetic covariance matrix C_phylo
carn <- carnivora
carn$Species <- make.unique(as.character(carn$Species))
for (col in c("SuperFamily", "Family", "Genus", "Species")) carn[[col]] <- as.factor(carn[[col]])
tree <- ape::compute.brlen(ape::as.phylo(~SuperFamily/Family/Genus/Species, data = carn), method = "Grafen")
C_phylo <- ape::vcv(tree)
# Align rows
ord_sp <- match(rownames(C_phylo), as.character(carn$Species))
carn <- carn[ord_sp, ]

# Log-transform all 10 strictly numeric morphological & life-history traits (23.8% natural NAs!)
trait_cols <- c("FW", "SW", "FB", "SB", "LS", "GL", "BW", "WA", "AI", "LY")
Y_carn_raw <- log(as.matrix(carn[, trait_cols]))
rownames(Y_carn_raw) <- as.character(carn$Species)

# D1: Held-out trait imputation on top of 23.8% natural NAs (5-fold CV over observed cells)
obs_idx <- which(!is.na(Y_carn_raw))
set.seed(70001)
cell_folds <- sample(rep(1:5, length.out = length(obs_idx)))
carn_rows <- list()
for (fd in 1:5) {
  hold <- obs_idx[cell_folds == fd]
  Y_tr <- Y_carn_raw; Y_tr[hold] <- NA_real_
  # Standardise on training observed cells
  mu_c <- colMeans(Y_tr, na.rm = TRUE)
  sd_c <- apply(Y_tr, 2L, sd, na.rm = TRUE)
  Z_tr <- sweep(sweep(Y_tr, 2L, mu_c, "-"), 2L, sd_c, "/")
  Z_full <- sweep(sweep(Y_carn_raw, 2L, mu_c, "-"), 2L, sd_c, "/")

  fp <- gmf(Z_tr, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 6L, ncores = 2L)
  fs <- gmf(Z_tr, family = gaussian(), center = TRUE, ic = "support", max_rank = 6L, ncores = 2L)
  pr_p <- sweep(sweep(predict(fp, shrink = TRUE), 2L, sd_c, "*"), 2L, mu_c, "+")
  pr_s <- sweep(sweep(predict(fs), 2L, sd_c, "*"), 2L, mu_c, "+")

  # Family-mean baseline
  pr_fam <- Y_tr
  for (j in seq_along(trait_cols)) {
    fmeans <- tapply(Y_tr[, j], carn$Family, mean, na.rm = TRUE)
    v <- fmeans[as.character(carn$Family)]
    v[!is.finite(v)] <- mu_c[j]
    pr_fam[, j] <- v
  }
  pr_mean <- matrix(rep(mu_c, each = nrow(Y_tr)), nrow(Y_tr), ncol(Y_tr))

  for (it in list(list("autoGMF (prediction)", fp$k, pr_p),
                  list("autoGMF (support)", fs$k, pr_s),
                  list("Taxonomic family mean", NA_integer_, pr_fam),
                  list("Trait global mean", 0L, pr_mean))) {
    carn_rows[[length(carn_rows) + 1L]] <- data.frame(
      fold = fd, method = it[[1]], k_hat = it[[2]],
      r2_log = r2_score(Y_carn_raw[hold], it[[3]][hold]),
      rmse_log = sqrt(mean((Y_carn_raw[hold] - it[[3]][hold])^2)),
      r2_std = r2_score(Z_full[hold], sweep(sweep(it[[3]], 2L, mu_c, "-"), 2L, sd_c, "/")[hold])
    )
  }
}
df_carn_imp <- aggregate(cbind(k_hat, r2_log, rmse_log, r2_std) ~ method, data = do.call(rbind, carn_rows), FUN = mean, na.action = na.pass)
write.csv(df_carn_imp, file.path(res_dir, "phylo_carnivora_imputation.csv"), row.names = FALSE)
print(df_carn_imp)

# D2: Complete-data + imputed Revell GLS Phylogenetic PCA vs Ordinary PCA
Z_all <- scale(Y_carn_raw)
fit_carn_full <- gmf(Z_all, family = gaussian(), center = TRUE, ic = "prediction", max_rank = 6L, ncores = 2L)
Z_comp <- Z_all
Z_comp[is.na(Z_comp)] <- predict(fit_carn_full, shrink = TRUE)[is.na(Z_comp)]
core_traits <- c("FW", "SW", "FB", "SB", "LS", "GL")
cc <- complete.cases(Y_carn_raw[, core_traits])
Y_cc <- scale(Y_carn_raw[cc, core_traits])
C_cc <- C_phylo[cc, cc]
L <- t(chol(C_cc))
ones_star <- forwardsolve(L, rep(1, nrow(Y_cc)))
mu_gls <- as.numeric(crossprod(ones_star, forwardsolve(L, Y_cc)) / sum(ones_star^2))
Y_star <- forwardsolve(L, sweep(Y_cc, 2L, mu_gls, "-"))

fit_ord_pca <- gmf(Y_cc, family = gaussian(), center = TRUE, ic = "prediction", ncores = 2L)
fit_phylo_pca <- gmf(Y_star, family = gaussian(), column_intercept = FALSE, ic = "prediction", ncores = 2L)
L_all <- t(chol(C_phylo))
ones_all <- forwardsolve(L_all, rep(1, nrow(Z_comp)))
mu_gls_all <- as.numeric(crossprod(ones_all, forwardsolve(L_all, Z_comp)) / sum(ones_all^2))
Y_star_all <- forwardsolve(L_all, sweep(Z_comp, 2L, mu_gls_all, "-"))
fit_ord_all <- gmf(Z_comp, family = gaussian(), center = TRUE, ic = "prediction", ncores = 2L)
fit_phylo_all <- gmf(Y_star_all, family = gaussian(), column_intercept = FALSE, ic = "prediction", ncores = 2L)
df_phylo_pca <- data.frame(
  analysis = c("Ordinary PCA (6 complete traits)", "Revell GLS Phylo-PCA (6 complete traits)",
               "Ordinary PCA (10 autoGMF-completed traits)", "Revell GLS Phylo-PCA (10 autoGMF-completed traits)"),
  n_species = c(nrow(Y_cc), nrow(Y_cc), nrow(Z_comp), nrow(Z_comp)),
  n_traits = c(ncol(Y_cc), ncol(Y_cc), ncol(Z_comp), ncol(Z_comp)),
  k_hat = c(fit_ord_pca$k, fit_phylo_pca$k, fit_ord_all$k, fit_phylo_all$k),
  var_pc1 = c(fit_ord_pca$d[1]^2 / sum(fit_ord_pca$d^2), fit_phylo_pca$d[1]^2 / sum(fit_phylo_pca$d^2),
              fit_ord_all$d[1]^2 / sum(fit_ord_all$d^2), fit_phylo_all$d[1]^2 / sum(fit_phylo_all$d^2)),
  var_pc2 = c(fit_ord_pca$d[2]^2 / sum(fit_ord_pca$d^2), fit_phylo_pca$d[2]^2 / sum(fit_phylo_pca$d^2),
              fit_ord_all$d[2]^2 / sum(fit_ord_all$d^2), fit_phylo_all$d[2]^2 / sum(fit_phylo_all$d^2)),
  var_retained = c(sum(fit_ord_pca$d[seq_len(fit_ord_pca$k)]^2) / sum(fit_ord_pca$d^2),
                   sum(fit_phylo_pca$d[seq_len(fit_phylo_pca$k)]^2) / sum(fit_phylo_pca$d^2),
                   sum(fit_ord_all$d[seq_len(fit_ord_all$k)]^2) / sum(fit_ord_all$d^2),
                   sum(fit_phylo_all$d[seq_len(fit_phylo_all$k)]^2) / sum(fit_phylo_all$d^2))
)
write.csv(df_phylo_pca, file.path(res_dir, "phylo_carnivora_pca.csv"), row.names = FALSE)
print(df_phylo_pca)

# ==============================================================================
# FIGURES: Publication-grade vector PDF + 300-dpi PNG
# ==============================================================================
INK <- "#0F2537"; MUTED <- "#4A6074"; GRID <- "#E5ECF1"
TEAL <- "#00798C"; CORAL <- "#C84B31"; INDIGO <- "#3B3F9E"; GOLD <- "#D98A1A"; GREEN <- "#2A9D8F"; SLATE <- "#5E7180"

theme_jmlr <- function(base_size = 9.5) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(colour = INK),
      plot.title = element_text(face = "bold", size = base_size + 0.5, colour = INK, margin = margin(b = 3)),
      plot.subtitle = element_text(size = base_size - 1.1, colour = MUTED, margin = margin(b = 5)),
      axis.title = element_text(size = base_size - 0.3, colour = INK, face = "bold"),
      axis.text = element_text(size = base_size - 1.0, colour = MUTED),
      axis.line = element_line(colour = "#C8D5DF", linewidth = 0.45),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.2, colour = INK),
      legend.position = "bottom",
      plot.margin = margin(5, 7, 5, 5)
    )
}

# Figure A: Multi-family completion grid + SNP imputation + Multi-omics block completion
pA <- ggplot(df_grid, aes(x = missing_pct, y = mean_r2, colour = family, shape = family)) +
  geom_line(linewidth = 0.85, alpha = 0.92) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c("Gaussian GMF" = INDIGO, "Poisson-KL NMF" = GREEN,
                                 "Poisson-log GMF" = TEAL, "NB2-log GMF" = GOLD,
                                 "Binomial-logit (w=5)" = CORAL)) +
  scale_x_continuous(breaks = c(0, 20, 40, 60)) +
  coord_cartesian(ylim = c(0.60, 1.02)) +
  labs(title = "A. Multi-family matrix completion (100 x 80, k = 3)",
       subtitle = "Held-out reconstruction across 5 exponential families (8 reps)",
       x = "Missing entries (%)", y = expression("Held-out reconstruction " * R^2)) +
  theme_jmlr() + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

df_snp_plot <- df_snp[df_snp$method != "Binomial-logit GMF (sup.)", ]
pB <- ggplot(df_snp_plot, aes(x = missing_pct, y = 100 * genotype_acc, colour = method, shape = method)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c("Binomial-logit GMF (pred.)" = TEAL,
                                 "Gaussian GMF (pred.)" = GOLD,
                                 "Allele-freq mean" = SLATE)) +
  scale_x_continuous(breaks = c(10, 20, 40)) +
  labs(title = "B. Diploid SNP genotype imputation (240 x 300)",
       subtitle = "Hard-called 0/1/2 genotype accuracy on masked loci",
       x = "Missing genotypes (%)", y = "Imputed genotype accuracy (%)") +
  theme_jmlr() + guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

df_mo_sub <- df_mo
df_mo_sub$label_x <- ifelse(df_mo_sub$task == "20% random MCAR", "TCGA Breast\n(20% MCAR)",
                     ifelse(grepl("TCGA", df_mo_sub$dataset), "TCGA Breast\n(Whole Proteomics)", "Nutrimouse\n(Whole Lipidomics)"))
df_mo_sub$label_x <- factor(df_mo_sub$label_x, levels = c("TCGA Breast\n(20% MCAR)", "Nutrimouse\n(Whole Lipidomics)", "TCGA Breast\n(Whole Proteomics)"))
df_mo_sub$method <- factor(df_mo_sub$method, levels = c("autoGMF (prediction)", "autoGMF (support)", "Fixed 2-PC GMF", "Feature mean"))
pC <- ggplot(df_mo_sub, aes(x = label_x, y = r2, fill = method)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.35) +
  geom_col(position = position_dodge(0.78), width = 0.72) +
  scale_fill_manual(values = c("autoGMF (prediction)" = TEAL, "autoGMF (support)" = CORAL,
                               "Fixed 2-PC GMF" = GOLD, "Feature mean" = SLATE)) +
  labs(title = "C. Multi-omics MCAR & whole-assay completion",
       subtitle = "5-fold CV imputing random cells or unmeasured assays",
       x = NULL, y = expression("Held-out " * R^2)) +
  theme_jmlr() + guides(fill = guide_legend(nrow = 2))

# Panel D: Carnivora evolutionary trait imputation
df_carn_plot <- df_carn_imp
df_carn_plot$method <- factor(df_carn_plot$method,
                              levels = c("autoGMF (prediction)", "autoGMF (support)", "Taxonomic family mean", "Trait global mean"))
pD <- ggplot(df_carn_plot, aes(x = method, y = r2_std, fill = method)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.35) +
  geom_col(width = 0.60, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", r2_std), vjust = ifelse(r2_std >= 0, -0.5, 1.3)), size = 2.8, colour = INK) +
  scale_fill_manual(values = c("autoGMF (prediction)" = TEAL, "autoGMF (support)" = CORAL,
                               "Taxonomic family mean" = GOLD, "Trait global mean" = SLATE)) +
  scale_x_discrete(labels = c("autoGMF\n(pred.)", "autoGMF\n(sup.)", "Family\nmean", "Global\nmean")) +
  coord_cartesian(ylim = c(-0.08, 0.92)) +
  labs(title = "D. Carnivora missing-trait imputation (112 x 10)",
       subtitle = "23.8% natural NAs + 20% 5-fold masked traits",
       x = NULL, y = expression("Standardised held-out " * R^2)) +
  theme_jmlr()

fig_comp <- (pA | pB) / (pC | pD)
ggsave(file.path(fig_dir, "completion_multiomics.pdf"), fig_comp, width = 9.2, height = 6.8, device = cairo_pdf, bg = "white")
ggsave(file.path(fig_dir, "completion_multiomics.png"), fig_comp, width = 9.2, height = 6.8, dpi = 300, bg = "white")
cat("Saved completion_multiomics.pdf/.png successfully.\n")
