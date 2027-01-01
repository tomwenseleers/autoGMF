library(autoGMF)

# Automatically identify overdispersed negative-binomial counts vs Poisson/Gaussian
set.seed(12)
n <- 50L; p <- 40L
eta <- 1.2 + tcrossprod(matrix(rnorm(n * 2, sd = 0.7), n, 2),
                        matrix(rnorm(p * 2, sd = 0.7), p, 2))
Y_nb <- matrix(rnbinom(n * p, mu = exp(eta), size = 2.5), n, p)

diag_res <- auto_family(Y_nb, rank = 3L, ncores = 2L)
print(diag_res)
