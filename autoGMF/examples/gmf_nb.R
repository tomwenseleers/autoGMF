# Overdispersed single-cell RNA-seq UMI counts with NB2 GLM-PCA
set.seed(64)
n_cells <- 60; n_genes <- 25
cell_state <- rep(c(-1.1, 0, 1.1), each = n_cells / 3)
u2 <- rnorm(n_cells, 0, 0.8)
v1 <- seq(-0.9, 0.9, length.out = n_genes)
v2 <- cos(seq(0, 2 * pi, length.out = n_genes)) * 0.7
lib_eff <- rnorm(n_cells, 0, 0.4)
gene_base <- runif(n_genes, 1.0, 2.5)
eta <- outer(lib_eff, rep(1, n_genes)) + outer(rep(1, n_cells), gene_base) +
  outer(cell_state, v1) + outer(u2, v2)
Y_umi <- matrix(rnbinom(n_cells * n_genes, size = 6, mu = exp(eta)), n_cells, n_genes)

# 1. Fixed known NB2 dispersion size theta = 6
fit_fixed <- gmf(Y_umi, family = gmf_nb(theta = 6),
                 row_intercept = TRUE, column_intercept = TRUE,
                 max_rank = 4L, ncores = 1L)

# 2. Automatic pilot estimation of the common NB2 size parameter
fit_auto <- gmf(Y_umi, family = gmf_nb(),
                row_intercept = TRUE, column_intercept = TRUE,
                max_rank = 4L, ncores = 1L)

c(rank_fixed = fit_fixed$k, rank_auto = fit_auto$k,
  true_theta = 6, est_theta = round(fit_auto$theta, 2))
