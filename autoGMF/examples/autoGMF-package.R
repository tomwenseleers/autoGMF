# Quickstart: unified exponential-family matrix factorisation with automatic rank
set.seed(42)

# 1. Pseudocount-free compositional microbiome ordination (Poisson log-link)
n <- 48; p <- 24
diet <- factor(rep(c("HighFibre", "Western"), each = n / 2))
u1 <- c(rnorm(n / 2, -1.2, 0.5), rnorm(n / 2, 1.2, 0.5))
u2 <- rnorm(n, 0, 0.7)
v1 <- seq(-1.1, 1.1, length.out = p)
v2 <- sin(seq(0, 2 * pi, length.out = p))
depth <- rnorm(n, 0, 0.6) # variable sequencing depth
eta <- outer(depth, rep(1, p)) + outer(rep(1, n), runif(p, 0.5, 2.0)) +
  outer(u1, v1) + outer(u2, v2)
Y_counts <- matrix(rpois(n * p, exp(eta)), n, p)
rownames(Y_counts) <- paste0("Sample", seq_len(n))
colnames(Y_counts) <- paste0("Taxon", seq_len(p))

fit_coda <- gmf(Y_counts, family = poisson("log"),
                row_intercept = TRUE, column_intercept = TRUE,
                max_rank = 4L, ncores = 1L)
print(fit_coda)
head(round(fitted_compositions(fit_coda)[, 1:5], 3))
p_ord <- ordplot(fit_coda, groups = diet, top_loadings = 8L)
print(p_ord)

# 2. Matrix-free sparse PCA on a sparse count matrix (dgCMatrix)
Y_sp <- Matrix::Matrix(Y_counts, sparse = TRUE)
fit_sp <- gmf(Y_sp, family = gaussian(), center = TRUE, max_rank = 4L, ncores = 1L)
fit_sp$k
