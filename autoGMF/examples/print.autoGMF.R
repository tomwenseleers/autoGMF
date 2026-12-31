# Compact summary printing for an incomplete Poisson GLM-PCA fit
set.seed(12)
n <- 40; p <- 20
eta <- 1.2 + 0.8 * outer(rnorm(n), rnorm(p))
Y <- matrix(rpois(n * p, exp(eta)), n, p)
# Introduce 15% missing entries handled natively by gmf()
Y[sample.int(length(Y), round(0.15 * length(Y)))] <- NA

fit <- gmf(Y, family = poisson("log"), max_rank = 3L, ncores = 1L)
print(fit)
