# Reproducible Compositional Data Analysis (CoDA) & Microbiome Benchmark for bestrankGMF
# Saves CSV results to benchmarks/results/ and publication figures to man/figures/ & paper/source/.

suppressPackageStartupMessages({
  library(bestrankGMF)
  library(vegan)
  library(ggplot2)
  library(mixOmics)
})

dir.create("benchmarks/results", showWarnings = FALSE, recursive = TRUE)
dir.create("bestrankGMF/man/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("bestrankGMF-paper/source", showWarnings = FALSE, recursive = TRUE)

# Helper: Procrustes R^2 (squared canonical subspace alignment) between true U and fitted scores
subspace_r2 <- function(U_true, U_hat) {
  if (is.null(U_hat) || ncol(U_hat) == 0L) return(0)
  k_use <- min(ncol(U_true), ncol(U_hat))
  Q1 <- qr.Q(qr(scale(U_true, center = TRUE, scale = FALSE)))
  Q2 <- qr.Q(qr(scale(U_hat[, seq_len(k_use), drop = FALSE], center = TRUE, scale = FALSE)))
  sv <- svd(crossprod(Q1, Q2))$d
  mean(sv^2)
}

# Helper: Depth confounding R^2 (variance of log sequencing depth explained by top-2 ordination axes)
depth_r2 <- function(scores, log_depth) {
  if (is.null(scores) || ncol(scores) == 0L) return(NA_real_)
  k_use <- min(2L, ncol(scores))
  fit <- stats::lm(log_depth ~ scores[, seq_len(k_use), drop = FALSE])
  summary(fit)$r.squared
}

# Helper: LOO 5-NN accuracy & mean silhouette width on top-2 axes
eval_clustering <- function(scores2, groups) {
  g <- as.factor(groups)
  D <- as.matrix(stats::dist(scores2))
  n <- nrow(D)
  preds <- character(n)
  for (i in seq_len(n)) {
    nn <- order(D[i, -i])[1:5]
    idx <- setdiff(seq_len(n), i)[nn]
    tab <- table(g[idx])
    preds[i] <- names(tab)[which.max(tab)]
  }
  acc <- 100 * mean(preds == as.character(g))
  # Silhouette width without extra cluster dependency
  sil <- numeric(n)
  for (i in seq_len(n)) {
    same <- which(g == g[i] & seq_len(n) != i)
    a_i <- if (length(same)) mean(D[i, same]) else 0
    others <- setdiff(levels(g), as.character(g[i]))
    b_i <- min(vapply(others, function(lv) mean(D[i, g == lv]), numeric(1)))
    sil[i] <- (b_i - a_i) / max(a_i, b_i, 1e-12)
  }
  c(acc_5nn = acc, silhouette = mean(sil))
}

# Helper: extract top-k orthogonal scores from bestrankGMF
gmf_scores <- function(fit) {
  if (fit$k == 0L) return(matrix(0, nrow(fit$U), 0L))
  U <- as.matrix(fit$U); V <- as.matrix(fit$V)
  V <- sweep(V, 2L, colMeans(V), "-")
  qU <- qr(U); qV <- qr(V)
  sv <- svd(qr.R(qU) %*% t(qr.R(qV)))
  qr.Q(qU) %*% sv$u %*% diag(sv$d, length(sv$d), length(sv$d))
}

# ==============================================================================
# PART 1: Controlled Overdispersed Compositional Microbiome Simulation
# ==============================================================================
cat("=== Part 1: Controlled Compositional Microbiome Simulation (10 reps) ===\n")
sim_rows <- list()
n_sim <- 120L; p_sim <- 250L; k_true <- 3L; n_reps <- 10L

for (rep_id in seq_len(n_reps)) {
  set.seed(100 + rep_id)
  # True 3-D latent ecological gradients (independent of sequencing depth!)
  U_true <- matrix(rnorm(n_sim * k_true), n_sim, k_true)
  U_true <- scale(U_true, center = TRUE, scale = FALSE)
  V_true <- matrix(rnorm(p_sim * k_true), p_sim, k_true)
  V_true <- sweep(V_true, 2L, colMeans(V_true), "-")
  V_true <- qr.Q(qr(V_true)) * sqrt(p_sim / 3.5)

  # Strong 20x library-size variation (pure technical sequencing depth nuisance)
  alpha_row <- runif(n_sim, log(0.25), log(5.0))
  beta_col  <- rnorm(p_sim, mean = -1.3, sd = 1.25)

  eta_true <- outer(alpha_row, rep(1, p_sim)) +
    outer(rep(1, n_sim), beta_col) +
    U_true %*% diag(c(1.6, 1.3, 1.0)) %*% t(V_true)
  mu_true <- exp(eta_true)
  Y <- matrix(stats::rnbinom(n_sim * p_sim, mu = mu_true, size = 3.5), n_sim, p_sim)
  # Drop all-zero columns if any
  keep_col <- colSums(Y) > 0
  Y <- Y[, keep_col, drop = FALSE]
  log_depth <- log(pmax(rowSums(Y), 1))
  zero_frac <- mean(Y == 0)

  # 1. bestrankGMF NB2 compositional (row_intercept = TRUE, column_intercept = TRUE)
  t1 <- system.time(
    f_nb <- bestrankGMF(Y, family = gmf_nb(link = "log"),
                        row_intercept = TRUE, column_intercept = TRUE,
                        ic = "prediction", max_rank = 8L, ncores = 8L)
  )[["elapsed"]]
  sc_nb <- gmf_scores(f_nb)

  # 2. bestrankGMF Poisson compositional (exact Multinomial MLE)
  t2 <- system.time(
    f_pois <- bestrankGMF(Y, family = poisson("log"),
                          row_intercept = TRUE, column_intercept = TRUE,
                          ic = "prediction", max_rank = 8L, ncores = 8L)
  )[["elapsed"]]
  sc_pois <- gmf_scores(f_pois)

  # 3. CLR-PCA (pseudocount = 1.0)
  t3 <- system.time({
    Y_clr1 <- coda_transform(Y, "clr", pseudocount = 1.0)
    f_clr1 <- bestrankGMF(Y_clr1, family = gaussian(), column_intercept = TRUE, ncores = 8L)
  })[["elapsed"]]
  sc_clr1 <- gmf_scores(f_clr1)

  # 4. CLR-PCA (pseudocount = 0.01)
  t4 <- system.time({
    Y_clr001 <- coda_transform(Y, "clr", pseudocount = 0.01)
    f_clr001 <- bestrankGMF(Y_clr001, family = gaussian(), column_intercept = TRUE, ncores = 8L)
  })[["elapsed"]]
  sc_clr001 <- gmf_scores(f_clr001)

  # 5. ILR-PCA (pseudocount = 0.5)
  t5 <- system.time({
    Y_ilr <- coda_transform(Y, "ilr", pseudocount = 0.5)
    f_ilr <- bestrankGMF(Y_ilr, family = gaussian(), column_intercept = TRUE, ncores = 8L)
  })[["elapsed"]]
  sc_ilr <- gmf_scores(f_ilr)

  # 6. Centered Arcsine Contrast (CAC-PCA, Zhang et al. 2024)
  t6 <- system.time({
    Y_cac <- coda_transform(Y, "cac")
    f_cac <- bestrankGMF(Y_cac, family = gaussian(), column_intercept = TRUE, ncores = 8L)
  })[["elapsed"]]
  sc_cac <- gmf_scores(f_cac)

  # 7. Bray-Curtis PCoA (oracle k = 3)
  t7 <- system.time({
    P_rel <- sweep(Y, 1L, rowSums(Y), "/")
    D_bc <- vegan::vegdist(P_rel, method = "bray")
    sc_bc <- stats::cmdscale(D_bc, k = k_true)
  })[["elapsed"]]

  res_rep <- data.frame(
    rep = rep_id,
    zero_frac = zero_frac,
    method = c("NB2 Compositional GMF", "Poisson (Multinomial) GMF",
               "CLR-PCA (delta=1)", "CLR-PCA (delta=0.01)",
               "ILR-PCA (delta=0.5)", "CAC-PCA (Zhang 2024)", "Bray-Curtis PCoA (k=3)"),
    k_hat = c(f_nb$k, f_pois$k, f_clr1$k, f_clr001$k, f_ilr$k, f_cac$k, k_true),
    exact_rank = c(f_nb$k == k_true, f_pois$k == k_true, f_clr1$k == k_true,
                   f_clr001$k == k_true, f_ilr$k == k_true, f_cac$k == k_true, NA),
    subspace_r2 = c(subspace_r2(U_true, sc_nb), subspace_r2(U_true, sc_pois),
                    subspace_r2(U_true, sc_clr1), subspace_r2(U_true, sc_clr001),
                    subspace_r2(U_true, sc_ilr), subspace_r2(U_true, sc_cac),
                    subspace_r2(U_true, sc_bc)),
    depth_confound_r2 = c(depth_r2(sc_nb, log_depth), depth_r2(sc_pois, log_depth),
                          depth_r2(sc_clr1, log_depth), depth_r2(sc_clr001, log_depth),
                          depth_r2(sc_ilr, log_depth), depth_r2(sc_cac, log_depth),
                          depth_r2(sc_bc, log_depth)),
    seconds = c(t1, t2, t3, t4, t5, t6, t7),
    stringsAsFactors = FALSE
  )
  sim_rows[[rep_id]] <- res_rep
}
sim_df <- do.call(rbind, sim_rows)
write.csv(sim_df, "benchmarks/results/coda_simulation_raw.csv", row.names = FALSE)

sim_sum <- do.call(rbind, lapply(split(sim_df, sim_df$method), function(d) {
  data.frame(
    method = d$method[1],
    mean_zeros_pct = round(100 * mean(d$zero_frac), 1),
    exact_rank_rate = if (all(is.na(d$exact_rank))) NA_real_ else round(100 * mean(d$exact_rank), 1),
    median_k = stats::median(d$k_hat),
    mean_subspace_r2 = round(mean(d$subspace_r2), 4),
    sd_subspace_r2 = round(stats::sd(d$subspace_r2), 4),
    mean_depth_r2 = round(mean(d$depth_confound_r2, na.rm = TRUE), 4),
    median_sec = round(stats::median(d$seconds), 3),
    stringsAsFactors = FALSE
  )
}))
sim_sum <- sim_sum[match(c("NB2 Compositional GMF", "Poisson (Multinomial) GMF",
                           "CLR-PCA (delta=1)", "ILR-PCA (delta=0.5)",
                           "CLR-PCA (delta=0.01)", "CAC-PCA (Zhang 2024)",
                           "Bray-Curtis PCoA (k=3)"), sim_sum$method), ]
write.csv(sim_sum, "benchmarks/results/coda_simulation_summary.csv", row.names = FALSE)
print(sim_sum)

# ==============================================================================
# PART 2: Real Human Microbiome Project (diverse.16S & Koren.16S)
# ==============================================================================
cat("\n=== Part 2: Real 16S Microbiome Datasets ===\n")
run_microbiome_bench <- function(Y_raw, groups, dataset_name, min_prev = 5L) {
  # Keep taxa observed in >= min_prev samples (standard microbiome prevalence filter)
  keep <- colSums(Y_raw > 0) >= min_prev
  Y <- Y_raw[, keep, drop = FALSE]
  log_depth <- log(pmax(rowSums(Y), 1))
  zero_pct <- 100 * mean(Y == 0)
  cat(sprintf("%s: %d samples x %d OTUs (%.1f%% zeros)\n",
              dataset_name, nrow(Y), ncol(Y), zero_pct))

  # 1. bestrankGMF NB2 Compositional (row_intercept = TRUE, column_intercept = TRUE)
  t_nb <- system.time(
    f_nb <- bestrankGMF(Y, family = gmf_nb(link = "log"),
                        row_intercept = TRUE, column_intercept = TRUE,
                        ic = "prediction", max_rank = 10L, ncores = 8L)
  )[["elapsed"]]
  sc_nb <- gmf_scores(f_nb)

  # 2. CLR-PCA (delta = 1)
  t_c1 <- system.time({
    f_c1 <- bestrankGMF(coda_transform(Y, "clr", 1.0), family = gaussian(),
                        column_intercept = TRUE, max_rank = 10L, ncores = 8L)
  })[["elapsed"]]
  sc_c1 <- gmf_scores(f_c1)

  # 3. CLR-PCA (delta = 0.01)
  t_c001 <- system.time({
    f_c001 <- bestrankGMF(coda_transform(Y, "clr", 0.01), family = gaussian(),
                          column_intercept = TRUE, max_rank = 10L, ncores = 8L)
  })[["elapsed"]]
  sc_c001 <- gmf_scores(f_c001)

  # 4. CAC-PCA (Zhang et al. 2024)
  t_cac <- system.time({
    f_cac <- bestrankGMF(coda_transform(Y, "cac"), family = gaussian(),
                         column_intercept = TRUE, max_rank = 10L, ncores = 8L)
  })[["elapsed"]]
  sc_cac <- gmf_scores(f_cac)

  # 5. Bray-Curtis PCoA
  t_bc <- system.time({
    P_rel <- sweep(Y, 1L, rowSums(Y), "/")
    D_bc <- vegan::vegdist(P_rel, method = "bray")
    sc_bc <- stats::cmdscale(D_bc, k = 2L)
  })[["elapsed"]]

  # 6. Bray-Curtis NMDS
  set.seed(42)
  t_nmds <- system.time({
    nmds_fit <- suppressWarnings(vegan::metaMDS(P_rel, distance = "bray", k = 2L, trymax = 20L, trace = 0))
    sc_nmds <- vegan::scores(nmds_fit, display = "sites")
  })[["elapsed"]]

  score_list <- list(
    "NB2 Compositional GMF" = list(sc = sc_nb,   k = f_nb$k,   t = t_nb),
    "CLR-PCA (delta=1)"     = list(sc = sc_c1,   k = f_c1$k,   t = t_c1),
    "CLR-PCA (delta=0.01)"  = list(sc = sc_c001, k = f_c001$k, t = t_c001),
    "CAC-PCA (Zhang 2024)"  = list(sc = sc_cac,  k = f_cac$k,  t = t_cac),
    "Bray-Curtis PCoA"      = list(sc = sc_bc,   k = NA_integer_, t = t_bc),
    "Bray-Curtis NMDS"      = list(sc = sc_nmds, k = NA_integer_, t = t_nmds)
  )

  rows <- lapply(names(score_list), function(nm) {
    obj <- score_list[[nm]]
    sc2 <- obj$sc[, seq_len(min(2L, ncol(obj$sc))), drop = FALSE]
    cl <- eval_clustering(sc2, groups)
    data.frame(
      dataset = dataset_name,
      n = nrow(Y), p = ncol(Y), zero_pct = round(zero_pct, 1),
      method = nm,
      k_hat = obj$k,
      acc_5nn_2d = round(cl["acc_5nn"], 1),
      silhouette_2d = round(cl["silhouette"], 3),
      depth_confound_r2 = round(depth_r2(sc2, log_depth), 4),
      seconds = round(obj$t, 2),
      stringsAsFactors = FALSE
    )
  })
  list(table = do.call(rbind, rows), fit_nb = f_nb, fit_c001 = f_c001, Y = Y)
}

data(diverse.16S, package = "mixOmics")
Y_hmp <- diverse.16S$data.raw - 1  # Remove mixOmics +1 pseudocount to recover true integer counts
# Give clean genus/family labels to OTUs where available
tax <- diverse.16S$taxonomy
otu_lbl <- ifelse(!is.na(tax[, "Genus"]) & nzchar(tax[, "Genus"]) & tax[, "Genus"] != "g__",
                  gsub("^g__", "", tax[, "Genus"]),
                  ifelse(!is.na(tax[, "Family"]) & nzchar(tax[, "Family"]) & tax[, "Family"] != "f__",
                         gsub("^f__", "", tax[, "Family"]), colnames(Y_hmp)))
colnames(Y_hmp) <- make.unique(otu_lbl)
hmp_res <- run_microbiome_bench(Y_hmp, diverse.16S$bodysite, "HMP diverse.16S", min_prev = 5L)

data(Koren.16S, package = "mixOmics")
Y_kor <- Koren.16S$data.raw - 1
kor_res <- run_microbiome_bench(Y_kor, Koren.16S$bodysite, "Koren.16S", min_prev = 3L)

real_df <- rbind(hmp_res$table, kor_res$table)
write.csv(real_df, "benchmarks/results/coda_microbiome_real.csv", row.names = FALSE)
print(real_df)

# ==============================================================================
# PART 3: Publication Figure (Website PNG + IEEE TSP Vector PDF)
# ==============================================================================
cat("\n=== Part 3: Generating Compositional Microbiome Figures ===\n")
p_ord_nb <- ordplot(
  hmp_res$fit_nb,
  groups = gsub("_", " ", as.character(diverse.16S$bodysite)),
  top_loadings = 10L, select_loadings = "extremes",
  ellipse = TRUE, clr = TRUE, repel = TRUE,
  title = "HMP 16S Microbiome: NB2 Compositional GMF (Zero Pseudocounts)",
  subtitle = sprintf("row_intercept = TRUE, column_intercept = TRUE | k = %d | 5-NN = %.1f%%, sil = %.3f",
                     hmp_res$fit_nb$k,
                     hmp_res$table$acc_5nn_2d[1], hmp_res$table$silhouette_2d[1])
) + ggplot2::theme(legend.position = "bottom")

p_ord_clr <- ordplot(
  hmp_res$fit_c001,
  groups = gsub("_", " ", as.character(diverse.16S$bodysite)),
  top_loadings = 8L, ellipse = TRUE, clr = FALSE, repel = TRUE,
  title = "(c) HMP 16S: CLR-PCA (pseudocount = 0.01)",
  subtitle = sprintf("k = %d | 5-NN = %.1f%%, sil = %.3f | depth RÂ² = %.3f",
                     hmp_res$fit_c001$k,
                     hmp_res$table$acc_5nn_2d[3], hmp_res$table$silhouette_2d[3],
                     hmp_res$table$depth_confound_r2[3])
) + ggplot2::theme(legend.position = "bottom")

# Save clean standalone ordplot for website vignette
ggplot2::ggsave("bestrankGMF/man/figures/hmp_nb2_ordplot.png", p_ord_nb,
                width = 7.4, height = 5.4, dpi = 180, bg = "white")

# Save 2-panel simulation summary figure (vector PDF for paper + PNG for README/website)
draw_coda_summary <- function() {
  layout(matrix(c(1, 2), nrow = 1), widths = c(1.36, 1.0))
  cols_bar <- c("#0072B2", "#56B4E9", "#E69F00", "#E69F00", "#D55E00", "#CC79A7", "#64748B")

  # Panel (a): Latent CLR Subspace R^2 (higher = better)
  par(mar = c(3.8, 10.2, 2.2, 0.8), mgp = c(2.3, 0.55, 0), las = 1, tcl = -0.22)
  bp1 <- barplot(rev(sim_sum$mean_subspace_r2), horiz = TRUE, xlim = c(0, 1.48),
                 names.arg = rev(sim_sum$method), cex.names = 0.78,
                 col = rev(cols_bar), border = NA, xaxt = "n",
                 xlab = "Latent CLR subspace RÂ² (true k = 3)",
                 main = "(a) Latent CLR recovery (20Ã— depth shift)", cex.main = 0.92)
  axis(1, at = seq(0, 1, by = 0.2))
  abline(v = seq(0, 1, by = 0.2), col = "#E6E9EF", lwd = 0.6)
  barplot(rev(sim_sum$mean_subspace_r2), horiz = TRUE, add = TRUE, axes = FALSE, axisnames = FALSE,
          col = rev(cols_bar), border = NA)
  k_lbl <- ifelse(rev(sim_sum$method) == "Bray-Curtis PCoA (k=3)", "oracle",
                  sprintf("k=%g", rev(sim_sum$median_k)))
  text(rev(sim_sum$mean_subspace_r2) + 0.025, bp1,
       labels = sprintf("%.3f (%s)", rev(sim_sum$mean_subspace_r2), k_lbl),
       adj = c(0, 0.5), cex = 0.72, font = ifelse(rev(seq_len(nrow(sim_sum))) == 1L, 2, 1))
  box(col = "#333333", lwd = 0.7)

  # Panel (b): Sequencing-depth confounding R^2 (lower = better)
  par(mar = c(3.8, 1.2, 2.2, 1.0), mgp = c(2.3, 0.55, 0), las = 1, tcl = -0.22)
  xmax_d <- max(0.18, max(sim_sum$mean_depth_r2, na.rm = TRUE) * 1.40)
  bp2 <- barplot(rev(sim_sum$mean_depth_r2), horiz = TRUE, xlim = c(0, xmax_d),
                 names.arg = rep("", nrow(sim_sum)),
                 col = rev(cols_bar), border = NA,
                 xlab = "Spurious depth RÂ² (Axes 1â€“2 vs log N)",
                 main = "(b) Depth leakage (lower = better)", cex.main = 0.92)
  abline(v = pretty(c(0, xmax_d)), col = "#E6E9EF", lwd = 0.6)
  barplot(rev(sim_sum$mean_depth_r2), horiz = TRUE, add = TRUE, axes = FALSE, axisnames = FALSE,
          col = rev(cols_bar), border = NA)
  text(rev(sim_sum$mean_depth_r2) + 0.005, bp2,
       labels = sprintf("%.3f", rev(sim_sum$mean_depth_r2)),
       adj = c(0, 0.5), cex = 0.72, font = ifelse(rev(seq_len(nrow(sim_sum))) == 1L, 2, 1))
  box(col = "#333333", lwd = 0.7)
}

png("bestrankGMF/man/figures/coda_benchmark.png", width = 1850, height = 740, res = 190)
draw_coda_summary()
dev.off()

cairo_pdf("benchmarks/results/fig_coda_benchmark.pdf", width = 7.16, height = 2.75, pointsize = 8.5)
draw_coda_summary()
dev.off()

cat("Saved benchmarks/results/coda_*.csv and figures!\n")
