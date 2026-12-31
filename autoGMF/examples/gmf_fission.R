# Single-matrix Gaussian data fission: confirmatory component inference on one assay
set.seed(42)
n <- 45; p <- 20
u1 <- seq(-2.0, 2.0, length.out = n)
u2 <- sin(seq(0, 2 * pi, length.out = n)) * 1.6
v1 <- seq(-1.4, 1.4, length.out = p)
v2 <- cos(seq(0, 2 * pi, length.out = p)) * 1.1
Y_assay <- outer(u1, v1) + outer(u2, v2) + matrix(rnorm(n * p, sd = 1.0), n, p)

# Splits Y into independent training and validation matrices under known variance = 1
res <- gmf_fission(Y_assay, dispersion = 1.0, gamma = 1.0, max_rank = 4L,
                   control = "FDR", alpha = 0.05, seed = 42L, ncores = 1L)
res$fit
res$validation[, c("term", "gain", "e_value", "confirmed")]
res$confirmed_terms
