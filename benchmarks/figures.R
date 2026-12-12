# Generate high-resolution (300 DPI) IEEE-TSP-grade publication figures for both
# the manuscript (bestrankGMF-paper/source/figures) and the R package / website
# (bestrankGMF/man/figures).
suppressPackageStartupMessages({
  library(bestrankGMF)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(dplyr)
  library(tidyr)
})

res_path <- function(name) file.path("benchmarks", "results", paste0(name, ".csv"))
read_res <- function(name) read.csv(res_path(name), stringsAsFactors = FALSE)

out_dirs <- c(
  "bestrankGMF/man/figures",
  "../bestrankGMF-paper/source/figures"
)
for (d in out_dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(plot_obj, name, width, height, dpi = 300) {
  for (d in out_dirs) {
    f <- file.path(d, paste0(name, ".png"))
    ragg::agg_png(f, width = width, height = height, units = "in", res = dpi, background = "white")
    print(plot_obj)
    dev.off()
  }
  cat(sprintf("Saved %s.png (%.1f x %.1f in @ %d dpi)\n", name, width, height, dpi))
}

# Cohesive IEEE-TSP scientific color palette
INK      <- "#0F2537"
MUTED    <- "#4A6074"
GRID     <- "#E5ECF1"
TEAL     <- "#00798C"   # bestrankGMF prediction / adaptive
CORAL    <- "#C84B31"   # support / detection
INDIGO   <- "#3B3F9E"   # simulated null / Sparse PCA
SLATE    <- "#5E7180"   # Chen-Li / baseline
MAGENTA  <- "#B8336A"   # noise edge / secondary
GOLD     <- "#D98A1A"   # competitor / highlight

theme_tsp <- function(base_size = 10.5) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      text = element_text(colour = INK),
      plot.title = element_text(face = "bold", size = base_size + 0.5, colour = INK,
                                margin = margin(b = 4)),
      plot.subtitle = element_text(size = base_size - 1.3, colour = MUTED,
                                   margin = margin(b = 6)),
      axis.title = element_text(size = base_size - 0.3, colour = INK, face = "plain"),
      axis.text = element_text(size = base_size - 1.3, colour = MUTED),
      axis.line = element_line(colour = "#C8D5DF", linewidth = 0.45),
      axis.ticks = element_line(colour = "#C8D5DF", linewidth = 0.4),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
      panel.grid.minor = element_blank(),
      legend.title = element_blank(),
      legend.text = element_text(size = base_size - 1.1, colour = INK),
      legend.key.width = unit(1.5, "lines"),
      legend.background = element_rect(fill = NA, colour = NA),
      strip.text = element_text(face = "bold", size = base_size - 0.5, colour = INK),
      strip.background = element_rect(fill = "#F3F7FA", colour = NA),
      plot.margin = margin(6, 8, 6, 6)
    )
}

# ==============================================================================
# FIGURE 1: Penalty Geometry & Information-Gated Dimensionality (framework.png)
# ==============================================================================
m0 <- 120; l0 <- 120
E0 <- (sqrt(m0) + sqrt(l0))^2
S_grid <- seq(E0 * 0.55, E0 * 4.0, length.out = 300)
gd_val <- bestrankGMF:::gmf_gd_penalty(m0, l0)
cl_val <- max(m0, l0) * log(min(m0, l0))

df_p1 <- rbind(
  data.frame(S = S_grid, C = component_price(m0, l0, S_grid, "prediction", 1, 1)$component,
             rule = "Prediction (uniform, r = 1)"),
  data.frame(S = S_grid, C = component_price(m0, l0, S_grid, "prediction", 0.35, 0.35)$component,
             rule = "Prediction (heterogeneous, r = 0.35)"),
  data.frame(S = S_grid, C = component_price(m0, l0, S_grid, "support", 1, 1)$component,
             rule = "Support analytic (r = 1)"),
  data.frame(S = S_grid, C = component_price(m0, l0, S_grid, "support", 0.35, 0.35)$component,
             rule = "Support analytic (r = 0.35)"),
  data.frame(S = S_grid, C = gd_val, rule = "Fixed GD (C_GD)")
)
df_p1$rule <- factor(df_p1$rule, levels = c(
  "Prediction (uniform, r = 1)",
  "Prediction (heterogeneous, r = 0.35)",
  "Support analytic (r = 1)",
  "Support analytic (r = 0.35)",
  "Fixed GD (C_GD)"
))

p1a <- ggplot(df_p1, aes(x = S / E0, y = C / E0, colour = rule, linetype = rule)) +
  annotate("rect", xmin = -Inf, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#F4F7FA", alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, colour = "#8DA1B0", linetype = "dotted", linewidth = 0.55) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.95) +
  annotate("point", x = gd_val / E0, y = gd_val / E0, colour = TEAL, size = 2.6) +
  annotate("text", x = gd_val / E0 + 0.16, y = 1.66,
           label = "Exact GD crossing (4/3)", hjust = 0, vjust = 0.5,
           size = 2.7, colour = TEAL, fontface = "bold") +
  annotate("segment", x = gd_val / E0 + 0.14, y = 1.64, xend = gd_val / E0 + 0.04, yend = gd_val / E0 + 0.04,
           colour = TEAL, linewidth = 0.45) +
  annotate("text", x = 0.77, y = 1.62, label = "Noise\nbulk", size = 2.7, colour = MUTED) +
  annotate("text", x = 3.25, y = 2.08, label = "Retention boundary (C = S)",
           angle = 26, size = 2.6, colour = MUTED) +
  scale_colour_manual(values = c(TEAL, "#00A6A6", CORAL, "#E07A5F", SLATE)) +
  scale_linetype_manual(values = c("solid", "22", "solid", "22", "42")) +
  coord_cartesian(xlim = c(0.55, 4.0), ylim = c(0.45, 2.25)) +
  labs(
    title = "A   Adaptive component penalty vs. signal strength",
    subtitle = expression(paste("Normalised by nominal noise edge ", E[0] == (sqrt(m) + sqrt(l))^2, "  (m = l = 120)")),
    x = expression(paste("Relative Fisher signal strength  ", S / E[0])),
    y = expression(paste("Normalised penalty  ", C / E[0]))
  ) +
  theme_tsp() +
  theme(legend.position = "bottom", legend.direction = "vertical") +
  guides(colour = guide_legend(ncol = 2))

# Panel B: Threshold scaling across matrix dimension m = l
ms <- exp(seq(log(40), log(5000), length.out = 200))
df_p1b <- rbind(
  data.frame(m = ms, thr = sqrt(vapply(ms, function(x) bestrankGMF:::gmf_gd_penalty(x, x), 0) / ms),
             rule = "Prediction / Fixed GD"),
  data.frame(m = ms, thr = (2 * sqrt(ms) + sqrt(2 * log(20))) / sqrt(ms),
             rule = "Support analytic (alpha = 0.05)"),
  data.frame(m = ms, thr = sqrt(log(ms)),
             rule = "Chen-Li JIC")
)
df_p1b$rule <- factor(df_p1b$rule, levels = c(
  "Prediction / Fixed GD", "Support analytic (alpha = 0.05)", "Chen-Li JIC"
))

p1b <- ggplot(df_p1b, aes(x = m, y = thr, colour = rule, linetype = rule)) +
  geom_hline(yintercept = 2, colour = "#B0C0CC", linetype = "dotted", linewidth = 0.45) +
  geom_line(linewidth = 1.0) +
  annotate("text", x = 380, y = 2.035, label = "Marchenko-Pastur edge (2)", hjust = 0, size = 2.6, colour = MUTED) +
  annotate("text", x = 3500, y = 2.36, label = "4/sqrt(3)", hjust = 1, size = 2.7, colour = TEAL, fontface = "bold") +
  scale_x_log10(breaks = c(50, 100, 300, 1000, 3000), labels = comma) +
  scale_colour_manual(values = c(TEAL, CORAL, SLATE)) +
  scale_linetype_manual(values = c("solid", "solid", "42")) +
  labs(
    title = "B   Asymptotic threshold crossover",
    subtitle = expression(paste("Square matrices (", m == l, "); Chen-Li diverges as ", sqrt(log(m)))),
    x = "Matrix dimension m (log scale)",
    y = expression(paste("Scaled singular-value threshold  ", sqrt(C / m)))
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 1))

# Panel C: Strength-gated effective dimension ratio a(S)/m
s_ratio <- seq(0.4, 6.0, length.out = 250)
df_p1c <- do.call(rbind, lapply(c(0.2, 0.4, 0.6, 0.8, 1.0), function(r) {
  w <- pmax(0, 1 - 1 / s_ratio)
  data.frame(sr = s_ratio, eff = 1 - w * (1 - r), r = factor(sprintf("r = %.1f", r)))
}))

p1c <- ggplot(df_p1c, aes(x = sr, y = eff, colour = r)) +
  annotate("rect", xmin = -Inf, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#F4F7FA", alpha = 0.85) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dashed", linewidth = 0.45) +
  geom_line(linewidth = 0.95) +
  annotate("text", x = 0.52, y = 0.52, label = "No discount\nfor noise\n(omega = 0)", size = 2.45, colour = MUTED) +
  scale_colour_manual(values = c("#0F2537", INDIGO, TEAL, "#46A89A", "#9CB4C2")) +
  scale_x_continuous(limits = c(0.05, 6.0), breaks = c(1, 2, 4, 6)) +
  scale_y_continuous(limits = c(0.15, 1.04), labels = percent_format(accuracy = 1)) +
  labs(
    title = "C   Strength-gated effective dimension",
    subtitle = expression(paste("Linear gate ", omega(S) == (1 - E[0]/S)["+"], " prevents null overfitting")),
    x = expression(paste("Relative Fisher signal strength  ", S / E[0])),
    y = expression(paste("Effective dimension fraction  ", a(S) / m))
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

fig1 <- (p1a | p1b | p1c) + plot_layout(widths = c(1.2, 1.0, 1.0))
save_fig(fig1, "framework", width = 12.6, height = 4.6)

# ==============================================================================
# FIGURE 2: Phase Transitions — Dense SVD vs. Sparse PCA (signal.png)
# ==============================================================================
sp <- read_res("spikes")
sp_methods <- c("prediction", "support", "simulated", "chen_li", "edge")
sp_labels  <- c(
  prediction = "Prediction / GD",
  support    = "Support (analytic)",
  simulated  = "Support (199 Wishart draws)",
  chen_li    = "Chen-Li JIC",
  edge       = "Raw noise edge"
)
sp_sum <- sp %>%
  filter(method %in% sp_methods) %>%
  group_by(method, level) %>%
  summarise(
    n_obs = n(),
    exact_m = mean(exact),
    loss_m = mean(loss),
    loss_se = 1.96 * sd(loss) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(
    z = 1.96,
    w_ctr = (exact_m + z^2 / (2 * n_obs)) / (1 + z^2 / n_obs),
    w_err = z * sqrt(exact_m * (1 - exact_m) / n_obs + z^2 / (4 * n_obs^2)) / (1 + z^2 / n_obs),
    w_lo = pmax(0, w_ctr - w_err),
    w_hi = pmin(1, w_ctr + w_err),
    label = factor(sp_labels[method], levels = unname(sp_labels))
  )

sp_cols <- c(
  "Prediction / GD" = TEAL,
  "Support (analytic)" = CORAL,
  "Support (199 Wishart draws)" = INDIGO,
  "Chen-Li JIC" = SLATE,
  "Raw noise edge" = MAGENTA
)
sp_ltys <- c(
  "Prediction / GD" = "solid",
  "Support (analytic)" = "solid",
  "Support (199 Wishart draws)" = "solid",
  "Chen-Li JIC" = "42",
  "Raw noise edge" = "22"
)

p2a <- ggplot(sp_sum, aes(x = level, y = exact_m, colour = label, linetype = label)) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dotted", linewidth = 0.55) +
  geom_errorbar(aes(ymin = w_lo, ymax = w_hi), width = 0.12, linewidth = 0.5, linetype = "solid", alpha = 0.85) +
  geom_line(data = filter(sp_sum, level > 0), linewidth = 0.95) +
  geom_point(size = 1.9) +
  annotate("text", x = 1.15, y = 0.68, label = "BBP\nedge", hjust = 0, size = 2.7, colour = MUTED) +
  scale_colour_manual(values = sp_cols) +
  scale_linetype_manual(values = sp_ltys) +
  scale_x_continuous(breaks = c(0, 1, 2.4, 4, 6, 8)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(-0.02, 1.04)) +
  labs(
    title = "A   Truncated SVD: exact rank recovery",
    subtitle = "1,680 Gaussian matrices (240 per level; 95% Wilson CIs)",
    x = "Relative signal strength c",
    y = "Exact rank rate"
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

p2b <- ggplot(sp_sum, aes(x = level, y = loss_m, colour = label, linetype = label)) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dotted", linewidth = 0.55) +
  geom_errorbar(aes(ymin = loss_m - loss_se, ymax = loss_m + loss_se),
                width = 0.12, linewidth = 0.5, linetype = "solid", alpha = 0.85) +
  geom_line(data = filter(sp_sum, level > 0), linewidth = 0.95) +
  geom_point(size = 1.9) +
  annotate("text", x = 2.55, y = 2.25, label = "GD optimal risk\n(2.90 vs. 4.35)",
           hjust = 0, size = 2.7, colour = TEAL, fontface = "bold") +
  scale_colour_manual(values = sp_cols) +
  scale_linetype_manual(values = sp_ltys) +
  scale_x_continuous(breaks = c(0, 1, 2.4, 4, 6, 8)) +
  scale_y_continuous(limits = c(-0.1, 5.1)) +
  labs(
    title = "B   Truncated SVD: Frobenius reconstruction risk",
    subtitle = "Prediction and detection favour distinct thresholds",
    x = "Relative signal strength c",
    y = expression(paste("Normalised loss  ", "||", hat(F) - F, "||"[F]^2 / (n + p)))
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

# Panels C & D: Sparse PCA vs Dense SVD (n = 96, p = 960, 36 active variables)
spca <- read_res("sparse_pca")
spca_labels <- c(
  spca_prediction = "Sparse PCA (prediction)",
  spca_support    = "Sparse PCA (support)",
  svd_prediction  = "Dense SVD (prediction / GD)",
  svd_simulated   = "Dense SVD (199 Wishart draws)"
)
spca_cols <- c(
  "Sparse PCA (prediction)" = TEAL,
  "Sparse PCA (support)" = CORAL,
  "Dense SVD (prediction / GD)" = SLATE,
  "Dense SVD (199 Wishart draws)" = INDIGO
)
spca_ltys <- c(
  "Sparse PCA (prediction)" = "solid",
  "Sparse PCA (support)" = "solid",
  "Dense SVD (prediction / GD)" = "42",
  "Dense SVD (199 Wishart draws)" = "22"
)

spca_sum <- spca %>%
  group_by(method, level) %>%
  summarise(
    exact_m = mean(exact),
    f1_m = mean(f1, na.rm = TRUE),
    loss_m = mean(loss),
    loss_se = 1.96 * sd(loss) / sqrt(n()),
    .groups = "drop"
  ) %>%
  mutate(label = factor(spca_labels[method], levels = unname(spca_labels)))

p2c <- ggplot(spca_sum, aes(x = level, y = exact_m, colour = label, linetype = label)) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dotted", linewidth = 0.55) +
  geom_line(data = filter(spca_sum, level > 0), linewidth = 1.0) +
  geom_point(size = 2.0) +
  annotate("text", x = 2.55, y = 0.56, label = "Sparse PCA breaks\ndense BBP barrier\n(75% at c = 1.3;\n100% at c >= 1.8)",
           hjust = 0, vjust = 0.5, size = 2.65, colour = TEAL, fontface = "bold") +
  scale_colour_manual(values = spca_cols) +
  scale_linetype_manual(values = spca_ltys) +
  scale_x_continuous(breaks = c(0, 0.5, 1.0, 1.8, 2.4, 4.0)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(-0.02, 1.05)) +
  labs(
    title = "C   Sparse PCA vs. dense SVD: exact rank recovery",
    subtitle = "96 x 960 sparse spiked model (36 active loadings; 20 reps/level)",
    x = "Relative signal strength c",
    y = "Exact rank rate"
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

p2d <- ggplot(spca_sum, aes(x = level, y = loss_m, colour = label, linetype = label)) +
  geom_vline(xintercept = 1, colour = "#8DA1B0", linetype = "dotted", linewidth = 0.55) +
  geom_errorbar(aes(ymin = pmax(0, loss_m - loss_se), ymax = loss_m + loss_se),
                width = 0.08, linewidth = 0.5, linetype = "solid", alpha = 0.85) +
  geom_line(data = filter(spca_sum, level > 0), linewidth = 1.0) +
  geom_point(size = 2.0) +
  annotate("text", x = 2.45, y = 0.65, label = "Up to 12x lower error\n(F1 = 0.997 at c = 2.4)",
           hjust = 0, size = 2.7, colour = TEAL, fontface = "bold") +
  scale_colour_manual(values = spca_cols) +
  scale_linetype_manual(values = spca_ltys) +
  scale_x_continuous(breaks = c(0, 0.5, 1.0, 1.8, 2.4, 4.0)) +
  labs(
    title = "D   Sparse PCA vs. dense SVD: reconstruction risk",
    subtitle = "Kraft-inequality loading penalty eliminates 924 noise columns",
    x = "Relative signal strength c",
    y = expression(paste("Normalised loss  ", "||", hat(F) - F, "||"[F]^2 / (n + p)))
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

fig2 <- (p2a | p2b) / (p2c | p2d) + plot_layout(heights = c(1, 1))
save_fig(fig2, "signal", width = 11.4, height = 8.4)

# ==============================================================================
# FIGURE 3: Cross-Regime Time Complexity & Runtime Scaling (scaling.png)
# ==============================================================================
sc <- read_res("scaling")

# Panel A: SVD dense & sparse
sc_svd <- sc %>%
  filter(regime %in% c("SVD_dense", "SVD_sparse")) %>%
  mutate(label = recode(method,
    bestrankGMF = "bestrankGMF dense (adaptive Krylov)",
    Full_SVD_GD = "Full SVD + GD threshold",
    bestrankGMF_sparse = "bestrankGMF sparse (0.5% nnz)"
  ))

p3a <- ggplot(sc_svd, aes(x = n, y = seconds, colour = label, shape = label, linetype = label)) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.4) +
  annotate("text", x = 1400, y = 6.2, label = "11.2x faster\n(0.66s vs 7.37s at n = 3,000)",
           hjust = 0.5, size = 2.65, colour = TEAL, fontface = "bold") +
  annotate("text", x = 8000, y = 0.0075, label = "64M sparse entries\nin 0.12s",
           hjust = 1, size = 2.65, colour = INDIGO, fontface = "bold") +
  scale_x_log10(breaks = c(250, 500, 1000, 2000, 5000, 8000), labels = comma) +
  scale_y_log10(breaks = c(0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10),
                labels = function(x) ifelse(x < 1, paste0(round(x * 1000), " ms"), paste0(x, " s"))) +
  scale_colour_manual(values = c(
    "bestrankGMF dense (adaptive Krylov)" = TEAL,
    "bestrankGMF sparse (0.5% nnz)" = INDIGO,
    "Full SVD + GD threshold" = CORAL
  )) +
  scale_linetype_manual(values = c("solid", "solid", "42")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(
    title = "A   Truncated SVD automatic rank scaling",
    subtitle = expression(paste("Adaptive Krylov ", O(nnz(Y) %.% k^"*"), " vs. full SVD ", O(n^3))),
    x = "Matrix side length n (n x n, log scale)",
    y = "Wall-clock time (log scale)"
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 1))

# Panel B: Exponential-Family GMF (Poisson with X, Z)
sc_gmf <- sc %>%
  filter(regime == "GMF_Poisson") %>%
  mutate(label = recode(method,
    bestrankGMF = "bestrankGMF (single-pass certified Newton)",
    sgdGMF_Onatski_AIRWLS = "sgdGMF (Onatski + AIRWLS)",
    sgdGMF_CV3 = "sgdGMF (3-fold CV, k = 1..7)"
  ))

p3b <- ggplot(sc_gmf, aes(x = entries, y = seconds, colour = label, shape = label, linetype = label)) +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.4) +
  annotate("text", x = 35000, y = 22, label = "15.4x slower at 400x300\n(31.5s vs 2.05s)",
           hjust = 0, vjust = 0.5, size = 2.65, colour = CORAL, fontface = "bold") +
  annotate("text", x = 255000, y = 1.15, label = "Exact k = 3/3\nat all 4 sizes",
           hjust = 1, size = 2.65, colour = TEAL, fontface = "bold") +
  scale_x_log10(breaks = c(10800, 43200, 120000, 270000),
                labels = c("120x90", "240x180", "400x300", "600x450")) +
  scale_y_log10(breaks = c(0.2, 0.5, 1, 2, 5, 10, 30),
                labels = function(x) paste0(x, " s")) +
  scale_colour_manual(values = c(
    "bestrankGMF (single-pass certified Newton)" = TEAL,
    "sgdGMF (Onatski + AIRWLS)" = GOLD,
    "sgdGMF (3-fold CV, k = 1..7)" = CORAL
  )) +
  scale_linetype_manual(values = c("solid", "22", "42")) +
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(
    title = "B   Exponential-family GMF (Poisson + X, Z)",
    subtitle = "Automatic rank recovery with covariates (k0 = 3, Kmax = 7)",
    x = "Matrix dimensions n x p (log scale)",
    y = "Wall-clock time (log scale)"
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 1))

# Panel C: NMF (Euclidean & Poisson-KL)
sc_nmf <- sc %>%
  filter(regime %in% c("NMF_Euclidean", "NMF_PoissonKL")) %>%
  mutate(label = paste0(regime, "__", method)) %>%
  mutate(label = recode(label,
    NMF_Euclidean__bestrankGMF = "bestrankGMF Euclidean NMF",
    NMF_Euclidean__RcppML_CV3 = "RcppML Euclidean (3-rep CV)",
    NMF_Euclidean__NNLM_CV3 = "NNLM Euclidean (3-fold CV)",
    NMF_Euclidean__NMF_pkg_survey = "NMF pkg Lee survey (3 runs)",
    NMF_PoissonKL__bestrankGMF = "bestrankGMF Poisson-KL NMF",
    NMF_PoissonKL__NNLM_MKL_CV3 = "NNLM Poisson-KL (3-fold CV)"
  ))

p3c <- ggplot(sc_nmf, aes(x = entries, y = seconds, colour = label, shape = label, linetype = label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.3) +
  annotate("text", x = 43200, y = 38, label = "139x slower (25.7s)", hjust = 0.45, size = 2.6, colour = MAGENTA, fontface = "bold") +
  annotate("text", x = 43200, y = 0.105, label = "0.185s (exact k = 4)", hjust = 0.5, size = 2.6, colour = TEAL, fontface = "bold") +
  scale_x_log10(breaks = c(10800, 43200, 120000, 270000),
                labels = c("120x90", "240x180", "400x300", "600x450")) +
  scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30), limits = c(0.08, 52),
                labels = function(x) paste0(x, " s")) +
  scale_colour_manual(values = c(
    "bestrankGMF Euclidean NMF" = TEAL,
    "bestrankGMF Poisson-KL NMF" = INDIGO,
    "RcppML Euclidean (3-rep CV)" = "#5DA271",
    "NNLM Euclidean (3-fold CV)" = GOLD,
    "NNLM Poisson-KL (3-fold CV)" = CORAL,
    "NMF pkg Lee survey (3 runs)" = MAGENTA
  )) +
  scale_linetype_manual(values = c("solid", "solid", "22", "42", "42", "12")) +
  scale_shape_manual(values = c(16, 17, 1, 15, 0, 18)) +
  labs(
    title = "C   Nonnegative matrix factorisation (NMF)",
    subtitle = "Single-pass automatic rank vs. CV & rank surveys (k0 = 4, Kmax = 8)",
    x = "Matrix dimensions n x p (log scale)",
    y = "Wall-clock time (log scale)"
  ) +
  theme_tsp() +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 2))

# Panel D: Sparse PCA linear scaling
sc_spca <- sc %>%
  filter(regime == "Sparse_PCA") %>%
  mutate(
    v_off = ifelse(p == 100, 1.55, -0.6),
    h_off = ifelse(p == 100, 0.15, ifelse(p == 250, 0.35, 0.5))
  )
p3d <- ggplot(sc_spca, aes(x = p, y = seconds)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#B0C4D4", linetype = "dashed", linewidth = 0.65) +
  geom_line(colour = INDIGO, linewidth = 1.05) +
  geom_point(colour = INDIGO, size = 2.8) +
  geom_text(aes(label = sprintf("k = %d/%d\n(%.0f ms)", k, truth, seconds * 1000),
                vjust = v_off, hjust = h_off),
            size = 2.55, colour = INK) +
  scale_x_continuous(breaks = c(100, 500, 1000, 1500, 2000), limits = c(40, 2220)) +
  scale_y_continuous(limits = c(-0.02, 0.36), breaks = c(0, 0.1, 0.2, 0.3),
                     labels = function(x) paste0(round(x * 1000), " ms")) +
  labs(
    title = "D   High-dimensional Sparse PCA linear scaling",
    subtitle = expression(paste("Closed-form ", italic(L)[0], " Gaussian C++ kernel: ", O(npK^2), " (n = 100)")),
    x = "Number of variables p",
    y = "Wall-clock time"
  ) +
  theme_tsp()

fig3 <- (p3a | p3b) / (p3c | p3d) + plot_layout(heights = c(1, 1.05))
save_fig(fig3, "scaling", width = 11.8, height = 8.8)

# ==============================================================================
# FIGURE 4: Exponential Families, Information Ablation & Shrinkage (exponential_ablation.png)
# ==============================================================================
fam <- read_res("families")
fam_sum <- fam %>%
  mutate(
    fam_clean = recode(family,
      gaussian = "Gaussian", poisson = "Poisson", binomial = "Binomial",
      Gamma = "Gamma", inverse.gaussian = "Inv. Gaussian",
      quasipoisson = "Quasi-Poisson", quasibinomial = "Quasi-Binomial",
      NB = "Neg. Binom. (est.)", NBfixed = "Neg. Binom. (fixed)",
      Bernoulli = "Bernoulli", normalNN = "Gaussian NMF", poissonNN = "Poisson NMF"
    ),
    link_clean = factor(link, levels = c("identity", "log", "sqrt", "logit", "probit",
                                         "cloglog", "cauchit", "inverse", "1/mu^2"))
  ) %>%
  group_by(fam_clean, link_clean) %>%
  summarise(
    acc = mean(hit),
    n_tot = n(),
    n_hit = sum(hit),
    .groups = "drop"
  )
fam_sum$fam_clean <- factor(fam_sum$fam_clean, levels = rev(c(
  "Gaussian", "Gaussian NMF", "Poisson", "Poisson NMF", "Quasi-Poisson",
  "Neg. Binom. (fixed)", "Neg. Binom. (est.)", "Bernoulli", "Binomial",
  "Quasi-Binomial", "Gamma", "Inv. Gaussian"
)))

p4a <- ggplot(fam_sum, aes(x = link_clean, y = fam_clean, fill = acc)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%d/%d", n_hit, n_tot)),
            colour = "white", fontface = "bold", size = 2.6) +
  scale_fill_gradient(low = CORAL, high = TEAL, limits = c(0.6, 1.0),
                      labels = percent_format(accuracy = 1), name = "Accuracy") +
  labs(
    title = "A   36 exponential-family & link combinations",
    subtitle = "72/72 nulls & 107/108 alternatives exact across both adaptive criteria (360 fits)",
    x = "Link function", y = NULL
  ) +
  theme_tsp(9.8) +
  theme(
    axis.text.x = element_text(angle = 32, hjust = 1),
    panel.grid = element_blank(),
    axis.line = element_blank(),
    legend.position = "none"
  )

# Panel B: Information-participation ablation (ablation.csv)
abl <- read_res("ablation") %>%
  filter(amp %in% c(0, 0.55)) %>%
  mutate(
    regime = ifelse(amp == 0, "Null (k0 = 0)", "Weak signal (k0 = 3)"),
    how_label = factor(recode(how,
      nominal = "Nominal\n(omega = 0)",
      participation = "Un-gated\n(omega = 1)",
      adaptive = "Strength-gated\nomega(S)"
    ), levels = c("Nominal\n(omega = 0)", "Un-gated\n(omega = 1)", "Strength-gated\nomega(S)")),
    ic_label = ifelse(ic == "prediction", "Prediction", "Support")
  ) %>%
  group_by(regime, ic_label, how_label) %>%
  summarise(rate = mean(exact), hits = sum(exact), total = n(), .groups = "drop")

p4b <- ggplot(abl, aes(x = how_label, y = rate, fill = ic_label)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.64) +
  geom_text(aes(label = sprintf("%d/%d", hits, total)),
            position = position_dodge(width = 0.78), vjust = -0.45, size = 2.35, colour = INK, fontface = "bold") +
  facet_wrap(~regime) +
  scale_fill_manual(values = c("Prediction" = TEAL, "Support" = CORAL)) +
  scale_y_continuous(limits = c(0, 1.18), breaks = seq(0, 1, 0.25), labels = percent_format(accuracy = 1)) +
  labs(
    title = "B   Information-gating ablation (scRNA counts)",
    subtitle = "Strength gating prevents null collapse & boosts weak detection (10/24 -> 19/24)",
    x = "Effective dimension rule", y = "Exact rank rate"
  ) +
  theme_tsp(9.8) +
  theme(legend.position = "bottom")

# Panel C: Paired spectral shrinkage risk reduction (confirmation.csv)
cf <- read_res("confirmation") %>% filter(amplitude > 0)
paired <- merge(filter(cf, ic == "prediction"), filter(cf, ic == "shrink"),
                by = c("seed", "panel", "amplitude")) %>%
  mutate(
    delta = risk.x - risk.y,
    panel_label = factor(recode(panel,
      scRNA = "scRNA\ncounts", GWAS = "Indep.\nloci", GWAS_LD = "Linked\nloci"
    ), levels = c("scRNA\ncounts", "Indep.\nloci", "Linked\nloci")),
    amp_label = factor(ifelse(amplitude == 0.55, "Weaker signal", "Stronger signal"),
                       levels = c("Weaker signal", "Stronger signal"))
  )

paired_ci <- paired %>%
  group_by(panel_label, amp_label) %>%
  summarise(
    m = mean(delta),
    ci = qt(0.975, n() - 1) * sd(delta) / sqrt(n()),
    .groups = "drop"
  )

p4c <- ggplot(paired, aes(x = panel_label, y = delta)) +
  geom_hline(yintercept = 0, colour = MUTED, linetype = "dashed", linewidth = 0.45) +
  geom_jitter(width = 0.14, height = 0, colour = TEAL, alpha = 0.75, size = 1.9) +
  geom_errorbar(data = paired_ci, aes(y = m, ymin = m - ci, ymax = m + ci),
                width = 0.22, colour = INK, linewidth = 0.85) +
  geom_point(data = paired_ci, aes(y = m), shape = 95, size = 7, colour = INK) +
  geom_text(data = paired_ci, aes(y = 0.0235, label = sprintf("%+.4f", m)),
            size = 2.55, fontface = "bold", colour = INK) +
  facet_wrap(~amp_label) +
  scale_y_continuous(limits = c(-0.001, 0.026)) +
  labs(
    title = "C   Spectral shrinkage KL risk reduction",
    subtitle = "Improves 64/64 nonzero fits (paired 95% t CIs)",
    x = NULL, y = "Reduction in 2 x marginal KL"
  ) +
  theme_tsp(9.8)

fig4 <- p4a / (p4b | p4c) + plot_layout(heights = c(1.05, 1.0))
save_fig(fig4, "exponential_ablation", width = 11.8, height = 8.4)

# Also save standalone prediction.png (upgraded version for backward link compatibility)
save_fig(p4c + labs(title = "Reduction in twice marginal KL per entry after spectral shrinkage",
                    subtitle = "Paired differences across 12 independent seeds per regime (64/64 nonzero fits improved)"),
         "prediction", width = 8.5, height = 4.4)

# ==============================================================================
# FIGURE 5: Parts-Based Binary NMF — Visual Swimmer & LCD Masks (parts_nmf.png)
# ==============================================================================
# Construct canonical Donoho-Stodden 32x32 Swimmer (4 limbs x 4 poses + torso = 256 images,
# ordinary rank 13, nonnegative rank 16) cleanly without external download.
build_swimmer <- function() {
  draw_seg <- function(mat, r0, c0, r1, c1) {
    steps <- max(abs(r1 - r0), abs(c1 - c0)) * 2L + 1L
    rr <- unique(round(seq(r0, r1, length.out = steps)))
    cc <- round(seq(c0, c1, length.out = steps))
    rr <- round(seq(r0, r1, length.out = steps))
    for (k in seq_along(rr)) {
      r <- rr[k]; c <- cc[k]
      mat[r, c] <- 1
      if (r < 32) mat[r + 1, c] <- 1
    }
    mat
  }
  torso <- matrix(0, 32, 32)
  torso[12:21, 15:18] <- 1
  # 4 limbs: top-left, top-right, bottom-left, bottom-right, each with 4 distinct angles
  limbs <- list(
    list(c(12, 14, 5, 6),   c(12, 14, 9, 4),   c(13, 14, 14, 4),  c(14, 14, 18, 6)),
    list(c(12, 19, 5, 27),  c(12, 19, 9, 29),  c(13, 19, 14, 29), c(14, 19, 18, 27)),
    list(c(21, 14, 29, 7),  c(21, 14, 26, 4),  c(20, 14, 21, 4),  c(21, 14, 29, 12)),
    list(c(21, 19, 29, 26), c(21, 19, 26, 29), c(20, 19, 21, 29), c(21, 19, 29, 21))
  )
  # Ensure the 16 limb masks are pairwise disjoint and disjoint from torso
  masks <- list()
  for (l in 1:4) {
    for (pos in 1:4) {
      m <- matrix(0, 32, 32)
      v <- limbs[[l]][[pos]]
      m <- draw_seg(m, v[1], v[2], v[3], v[4])
      m[torso == 1] <- 0
      masks[[length(masks) + 1L]] <- m
    }
  }
  # Remove any overlapping pixels across different positions so supports are strictly separable
  occ <- Reduce("+", masks)
  for (h in seq_along(masks)) masks[[h]][occ > 1] <- 0
  # Build all 4^4 = 256 poses
  grid <- expand.grid(a = 1:4, b = 1:4, c = 1:4, d = 1:4)
  Y0 <- matrix(0, 256, 1024)
  for (i in 1:256) {
    img <- torso + masks[[grid$a[i]]] + masks[[4 + grid$b[i]]] +
           masks[[8 + grid$c[i]]] + masks[[12 + grid$d[i]]]
    Y0[i, ] <- as.vector(img > 0)
  }
  list(Y0 = Y0, torso = torso, masks = masks)
}

sw <- build_swimmer()
stopifnot(qr(sw$Y0)$rank == 13L)
set.seed(2026)
Y_noisy <- matrix(rbinom(length(sw$Y0), 1, 0.10 + 0.80 * sw$Y0), nrow = 256)
sw_fit <- bestrankGMF(Y_noisy, binomial("logit"), nonnegative = TRUE, sparse = TRUE,
                      max_rank = 20L, sweeps = 5L, cycles = 3L)
cat(sprintf("Swimmer 10%% flip visual fit: k = %d (truth = 16)\n", sw_fit$k))

# Build clean mosaic of 4 noisy 10%-flipped input poses + 16 recovered limb masks!
tile_df <- list()
# 4 sample noisy frames
sample_ids <- c(1, 55, 138, 224)
for (idx in seq_along(sample_ids)) {
  mat <- matrix(Y_noisy[sample_ids[idx], ], 32, 32)
  df <- expand.grid(row = 1:32, col = 1:32)
  df$val <- as.vector(mat)
  df$panel <- paste0("Noisy input #", idx, " (10% flips)")
  tile_df[[length(tile_df) + 1L]] <- df
}
df_noisy <- do.call(rbind, tile_df)
df_noisy$panel <- factor(df_noisy$panel, levels = unique(df_noisy$panel))

p5a1 <- ggplot(df_noisy, aes(x = col, y = 33 - row, fill = val)) +
  geom_raster() +
  facet_wrap(~panel, nrow = 1) +
  coord_fixed() +
  scale_fill_gradient(low = "#F7FAFC", high = INK) +
  labs(title = "A   Corrupted binary Swimmer inputs (10% pixel flips; ordinary rank 13, NN-rank 16)") +
  theme_void(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", colour = INK, margin = margin(b = 5)),
    strip.text = element_text(size = 8.3, colour = MUTED, margin = margin(b = 3)),
    panel.border = element_rect(colour = "#C8D5DF", fill = NA, linewidth = 0.5),
    legend.position = "none",
    plot.margin = margin(4, 6, 4, 6)
  )

# Display up to 16 recovered masks (normalised to [0,1] per component, excluding torso)
k_show <- min(16L, sw_fit$k)
torso_idx <- which(as.vector(sw$torso) == 1)
mask_dfs <- list()
for (h in seq_len(k_show)) {
  v <- sw_fit$V[, h]
  v[torso_idx] <- 0
  if (max(v) > 0) v <- v / max(v)
  mat <- matrix(v, 32, 32)
  df <- expand.grid(row = 1:32, col = 1:32)
  df$val <- as.vector(mat)
  df$comp <- factor(sprintf("Part %02d", h), levels = sprintf("Part %02d", seq_len(k_show)))
  mask_dfs[[h]] <- df
}
df_masks <- do.call(rbind, mask_dfs)

p5a2 <- ggplot(df_masks, aes(x = col, y = 33 - row, fill = val)) +
  geom_raster() +
  facet_wrap(~comp, nrow = 2) +
  coord_fixed() +
  scale_fill_gradient(low = "#F7FAFC", high = TEAL) +
  labs(title = sprintf("B   Automatically recovered sparse binary NMF masks (k = %d, zero supervision)", sw_fit$k)) +
  theme_void(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", colour = INK, margin = margin(b = 5)),
    strip.text = element_text(size = 7.8, colour = INK, margin = margin(b = 2)),
    panel.border = element_rect(colour = "#D6E1E8", fill = NA, linewidth = 0.45),
    legend.position = "none",
    plot.margin = margin(4, 6, 4, 6)
  )

# Quantitative curves from archived parts.csv (Swimmer) and lcd.csv (7-segment LCD)
parts_sw <- read_res("parts") %>%
  filter(data == "swimmer") %>%
  group_by(noise, ic) %>%
  summarise(mean_J = mean(mean_J), hit = mean(hit), .groups = "drop") %>%
  mutate(ic_label = factor(recode(ic, prediction = "Prediction", support = "Support", chen_li = "Chen-Li"),
                           levels = c("Prediction", "Support", "Chen-Li")))

p5b <- ggplot(parts_sw, aes(x = noise * 100, y = mean_J, colour = ic_label, linetype = ic_label)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c("Prediction" = TEAL, "Support" = CORAL, "Chen-Li" = SLATE)) +
  scale_linetype_manual(values = c("solid", "solid", "42")) +
  scale_x_continuous(breaks = c(2, 5, 10, 15), labels = function(x) paste0(x, "%")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(
    title = "C   Swimmer mask Jaccard (4 reps)",
    subtitle = "Exact 16/16 parts up to 10% pixel flips",
    x = "Pixel flip probability", y = "Mean matched Jaccard"
  ) +
  theme_tsp(9.8) +
  theme(legend.position = "bottom")

lcd_df <- read_res("lcd") %>%
  group_by(law, noise, ic) %>%
  summarise(mean_J = mean(mean_J), hit = mean(hit), .groups = "drop") %>%
  filter(law == "bernoulli" | ic == "prediction") %>%
  mutate(
    label = case_when(
      law == "bernoulli" & ic == "prediction" ~ "Bernoulli logit (Prediction)",
      law == "bernoulli" & ic == "support"    ~ "Bernoulli logit (Support)",
      law == "bernoulli" & ic == "chen_li"    ~ "Bernoulli logit (Chen-Li)",
      law == "gaussian"  & ic == "prediction" ~ "Gaussian-sigmoid Brier (Prediction)"
    ),
    label = factor(label, levels = c(
      "Bernoulli logit (Prediction)", "Bernoulli logit (Support)",
      "Bernoulli logit (Chen-Li)", "Gaussian-sigmoid Brier (Prediction)"
    ))
  )

p5c <- ggplot(lcd_df, aes(x = noise * 100, y = mean_J, colour = label, linetype = label)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.3) +
  scale_colour_manual(values = c(
    "Bernoulli logit (Prediction)" = TEAL,
    "Bernoulli logit (Support)" = CORAL,
    "Bernoulli logit (Chen-Li)" = SLATE,
    "Gaussian-sigmoid Brier (Prediction)" = GOLD
  )) +
  scale_linetype_manual(values = c("solid", "solid", "42", "22")) +
  scale_x_continuous(breaks = c(2, 5, 10, 15), labels = function(x) paste0(x, "%")) +
  scale_y_continuous(limits = c(0, 1.05)) +
  labs(
    title = "D   7-segment LCD: Bernoulli vs. Brier",
    subtitle = "Exact Bernoulli deviance vs. sigmoid MSE (12 reps)",
    x = "Pixel flip probability", y = "Mean matched Jaccard"
  ) +
  theme_tsp(9.8) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 2))

fig5 <- p5a1 / p5a2 / (p5b | p5c) + plot_layout(heights = c(0.75, 1.15, 1.25))
save_fig(fig5, "parts_nmf", width = 11.4, height = 9.4)

# ==============================================================================
# FIGURE 6: High-Order GC-MS Spectral Deconvolution (chromatography.png)
# ==============================================================================
# Panel A: Visual zoomed deconvolution of heavily overlapping co-eluting peaks
set.seed(2026)
n_sc <- 260L; p_ion <- 80L
centres <- c(38, 45, 51, 88, 95, 101, 108, 148, 154, 162, 198, 205, 212, 220)
widths  <- c(3.2, 2.8, 3.5, 3.0, 2.6, 3.4, 2.9, 3.1, 2.5, 3.6, 3.0, 2.8, 3.2, 2.9)
areas   <- c(5500, 3200, 4600, 6200, 2800, 5100, 3700, 4900, 2400, 5800, 4200, 3500, 6000, 2900)
H_true <- sapply(seq_along(centres), function(h) dnorm(seq_len(n_sc), centres[h], widths[h]) * areas[h])
S_true <- matrix(0, length(centres), p_ion)
for (h in seq_along(centres)) {
  act <- sample.int(p_ion, sample(8:14, 1))
  w <- rexp(length(act))
  S_true[h, act] <- w / sum(w)
}
Y_gc <- matrix(rpois(n_sc * p_ion, 0.25 + H_true %*% S_true), n_sc, p_ion)
gc_fit <- bestrankGMF(Y_gc, poisson("identity"), nonnegative = TRUE, ordered = TRUE,
                      scope = "local", radius = 25L, offset = 0.25, max_rank = 40L)
cat(sprintf("GC-MS visual deconvolution: recovered k = %d (planted = %d)\n", gc_fit$k, length(centres)))

# Assemble observed TIC, fitted TIC, and resolved individual compound elution profiles
obs_tic <- rowSums(Y_gc)
fit_tic <- rowSums(predict(gc_fit))
comp_mat <- as.matrix(gc_fit$U) # since colSums(V) == 1, U[, h] is exact total ion elution profile!
comp_df <- do.call(rbind, lapply(seq_len(ncol(comp_mat)), function(h) {
  data.frame(scan = seq_len(n_sc), intensity = comp_mat[, h], comp = factor(h))
}))
tic_df <- data.frame(scan = seq_len(n_sc), obs = obs_tic, fit = fit_tic)

peak_pal <- rep(c(TEAL, CORAL, INDIGO, GOLD, "#2E8B57", MAGENTA, "#1D78B4"), length.out = max(1, ncol(comp_mat)))

p6a <- ggplot() +
  geom_area(data = comp_df, aes(x = scan, y = intensity, fill = comp, group = comp),
            alpha = 0.32, position = "identity", show.legend = FALSE) +
  geom_line(data = comp_df, aes(x = scan, y = intensity, colour = comp, group = comp),
            linewidth = 0.55, alpha = 0.9, show.legend = FALSE) +
  geom_line(data = tic_df, aes(x = scan, y = obs), colour = "#8BA0B0", linewidth = 0.65) +
  geom_line(data = tic_df, aes(x = scan, y = fit), colour = INK, linewidth = 0.75, linetype = "22") +
  scale_fill_manual(values = peak_pal) +
  scale_colour_manual(values = peak_pal) +
  annotate("text", x = 5, y = max(obs_tic) * 1.19,
           label = sprintf("Observed TIC (grey) vs. reconstructed TIC (dashed navy)  |  %d co-eluting compounds resolved into pure profiles (truth = %d)",
                           gc_fit$k, length(centres)),
           hjust = 0, vjust = 1, size = 2.75, colour = INK, fontface = "bold") +
  scale_y_continuous(limits = c(0, max(obs_tic) * 1.24)) +
  labs(
    title = "A   Multichannel GC-MS deconvolution of overlapping co-eluting peaks",
    subtitle = "Windowed identity-Poisson NMF separates overlapping elution profiles without unimodality constraints",
    x = "Retention scan index", y = "Total ion intensity"
  ) +
  theme_tsp(9.8)

# Panel B: Pooled F1, Precision, Recall across 26 500-compound chromatograms
ch_sum <- read_res("chromatography_summary") %>%
  separate(algorithm, into = c("ic", "scope"), sep = "_(?=[^_]+$)") %>%
  mutate(
    ic_label = factor(recode(ic, prediction = "Prediction", support = "Support", chen_li = "Chen-Li"),
                      levels = c("Prediction", "Support", "Chen-Li")),
    scope_label = factor(ifelse(scope == "global", "Global pricing (L = 0)", "Local window pricing (L = log n)"),
                         levels = c("Global pricing (L = 0)", "Local window pricing (L = log n)")),
    set_label = factor(recode(set, toy = "Synthetic\n(5 x 500)", pool = "Library pool\n(5 x 500)",
                              sample = "Archive\n(16 x 500)"),
                       levels = c("Synthetic\n(5 x 500)", "Library pool\n(5 x 500)", "Archive\n(16 x 500)"))
  )

p6b <- ggplot(ch_sum, aes(x = set_label, y = F1, fill = ic_label)) +
  geom_col(position = position_dodge(width = 0.74), width = 0.66) +
  geom_text(aes(label = sprintf("%.3f", F1)),
            position = position_dodge(width = 0.74), vjust = -0.35, size = 2.55,
            colour = INK, fontface = "bold") +
  facet_wrap(~scope_label) +
  scale_fill_manual(values = c("Prediction" = TEAL, "Support" = CORAL, "Chen-Li" = SLATE)) +
  scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +
  labs(
    title = "B   500-compound chromatogram benchmarks (K = 500 > p = 258 channels)",
    subtitle = "Pooled F1 across 26 full-scale 10,000-scan chromatograms (13,000 planted compounds)",
    x = NULL, y = "Pooled F1 score"
  ) +
  theme_tsp(9.8) +
  theme(legend.position = "bottom")

fig6 <- p6a / p6b + plot_layout(heights = c(1.05, 1.0))
save_fig(fig6, "chromatography", width = 11.4, height = 7.8)
