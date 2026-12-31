# Comparing classical Aitchison log-ratios (CLR, ILR, ALR) and pseudocount-free CAC
set.seed(55)
n <- 40; p <- 10
u <- seq(-1.5, 1.5, length.out = n)
v <- seq(-1.0, 1.0, length.out = p)
probs <- exp(outer(u, v))
probs <- probs / rowSums(probs)
Y_micro <- t(vapply(seq_len(n), function(i) rmultinom(1L, 80L, probs[i, ]), numeric(p)))
colnames(Y_micro) <- paste0("Genus", seq_len(p))

# 1. Centred log-ratio (with pseudocount for structural zeros) and pseudocount-free CAC
Y_clr <- coda_transform(Y_micro, method = "clr", pseudocount = 0.5)
Y_cac <- coda_transform(Y_micro, method = "cac") # requires no pseudocount
c(max_clr_rowsum = max(abs(rowSums(Y_clr))),
  max_cac_rowsum = max(abs(rowSums(Y_cac))))

# 2. Isometric log-ratio (orthonormal Helmert basis) and additive log-ratio
Y_ilr <- coda_transform(Y_micro, method = "ilr", pseudocount = 0.5)
H <- attr(Y_ilr, "basis")
max(abs(crossprod(H) - diag(p - 1L))) # orthonormal basis check

Y_alr <- coda_transform(Y_micro, method = "alr", pseudocount = 0.5, ref = p)
dim(Y_alr)

# 3. Classical CLR-PCA via gmf() on CLR-transformed coordinates
fit_clr_pca <- gmf(Y_clr, center = TRUE, max_rank = 3L, ncores = 1L)
fit_clr_pca$k
