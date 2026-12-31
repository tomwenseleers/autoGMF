# Unified matrix factorisation across PCA, GLM-PCA, sparse PCA, and KL-NMF
set.seed(18)

# 1. Correlation PCA on standardised morphological traits (automatic Gavish-Donoho rank)
n <- 70; p <- 30
U <- matrix(rnorm(n * 2), n, 2)
V <- matrix(rnorm(p * 2), p, 2)
scales_true <- exp(seq(-1, 1.5, length.out = p))
Y_morph <- sweep(2.5 * tcrossprod(U, V) + matrix(rnorm(n * p), n, p), 2L, scales_true, "*")
fit_pca <- gmf(Y_morph, center = TRUE, scale = TRUE, max_rank = 6L, ncores = 1L)
c(selected_rank = fit_pca$k, dispersion = round(fit_pca$dispersion, 3))

# 2. Covariate-adjusted Poisson GLM-PCA separating batch effect from latent biology
batch <- rep(0:1, each = n / 2)
X_batch <- cbind(Intercept = 1, Batch = batch)
beta_batch <- rbind(runif(p, 1.0, 2.2), rnorm(p, 0, 0.7))
eta_pois <- X_batch %*% beta_batch + 0.7 * tcrossprod(U, V)
Y_pois <- matrix(rpois(n * p, exp(eta_pois)), n, p)
fit_glmpca <- gmf(Y_pois, family = poisson("log"), X = X_batch,
                  ic = "support", max_rank = 4L, ncores = 1L)
fit_glmpca$k
predict(fit_glmpca, rows = 1:3, cols = 1:4)

# 3. Sparse PCA recovering two non-overlapping gene modules
V_sp <- matrix(0, p, 2)
V_sp[1:8, 1] <- 1.2
V_sp[9:16, 2] <- -1.2
Y_sp <- 2.2 * tcrossprod(U, V_sp) + matrix(rnorm(n * p), n, p)
fit_spca <- gmf(Y_sp, sparse = "loadings", center = TRUE,
                dispersion = 1, max_rank = 4L, ncores = 1L)
c(sparse_pca_rank = fit_spca$k, nonzero_loadings = sum(fit_spca$V != 0))

# 4. Generalised KL-divergence NMF on nonnegative count mixtures
W_nmf <- matrix(rexp(50 * 2, rate = 0.8), 50, 2)
H_nmf <- matrix(rexp(24 * 2, rate = 0.5), 24, 2)
Y_nmf <- matrix(rpois(50 * 24, pmax(0.1, tcrossprod(W_nmf, H_nmf))), 50, 24)
fit_nmf <- gmf(Y_nmf, family = poisson("identity"), nonnegative = TRUE,
               max_rank = 4L, ncores = 1L)
fit_nmf$k
