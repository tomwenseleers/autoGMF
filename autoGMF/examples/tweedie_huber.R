library(autoGMF)

# 1. Tweedie (compound Poisson-Gamma) factorisation on zero-inflated continuous data
set.seed(42)
n <- 60L; p <- 40L
U <- matrix(rnorm(n * 2, sd = 0.6), n, 2)
V <- matrix(rnorm(p * 2, sd = 0.6), p, 2)
mu <- exp(0.5 + tcrossprod(U, V))
# Simulate compound Poisson-Gamma (Tweedie p = 1.5, phi = 1.2)
phi <- 1.2; pw <- 1.5
lam_c <- mu^(2 - pw) / (phi * (2 - pw))
alpha_g <- (2 - pw) / (pw - 1)
scale_g <- phi * (pw - 1) * mu^(pw - 1)
N_cnt <- rpois(n * p, lam_c)
Y_tw <- matrix(ifelse(N_cnt == 0L, 0, rgamma(n * p, shape = pmax(1, N_cnt) * alpha_g, scale = scale_g)), n, p)

fit_tw <- gmf(Y_tw, family = tweedie(1.5, "log"), max_rank = 4L, ncores = 2L)
print(fit_tw)

# 2. Convex outlier-robust Huber factorisation
Y_clean <- tcrossprod(matrix(rnorm(n * 2), n, 2), matrix(rnorm(p * 2), p, 2))
Y_corrupt <- Y_clean + matrix(rnorm(n * p, sd = 0.4), n, p)
Y_corrupt[sample(n * p, 40L)] <- Y_corrupt[sample(n * p, 40L)] + rnorm(40L, sd = 20)
fit_hub <- gmf(Y_corrupt, family = huber(1.345), max_rank = 4L, ncores = 2L)
print(fit_hub)
