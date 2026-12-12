set.seed(18)
U <- matrix(rnorm(160), 80)
V <- matrix(rnorm(120), 60)
Y <- tcrossprod(U, V) + matrix(rnorm(4800), 80)

# 1. Truncated SVD with automatic Gavish-Donoho rank selection
fit <- bestrankGMF(Y, dispersion = 1)
fit$k
fit$calibration

# 2. Covariate-adjusted support detection
X <- cbind(1, rep(0:1, 40))
adjusted <- bestrankGMF(Y, X = X, ic = "support", dispersion = 1)
predict(adjusted, rows = 1:3, cols = 1:4)

# 3. Sparse PCA (dense centred scores, sparse loadings)
Vsp <- matrix(0, 60, 2); Vsp[1:10, 1] <- 1; Vsp[11:20, 2] <- -1
Ysp <- 2 * tcrossprod(U, Vsp) + matrix(rnorm(4800), 80)
spca <- bestrankGMF(Ysp, sparse = "loadings", center = TRUE, dispersion = 1, max_rank = 4)
spca$k
