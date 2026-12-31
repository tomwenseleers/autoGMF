# Block prediction and optimal Gavish-Donoho spectral shrinkage denoising
set.seed(5)
n <- 60; p <- 40
U_true <- matrix(rnorm(n * 2), n, 2)
V_true <- matrix(rnorm(p * 2), p, 2)
signal <- 1.1 * tcrossprod(U_true, V_true)
Y_noisy <- signal + matrix(rnorm(n * p, sd = 1), n, p)

fit <- gmf(Y_noisy, dispersion = 1, ic = "prediction", max_rank = 6L, ncores = 1L)

# Compare full mean reconstruction error with vs without optimal spectral shrinkage
hat_raw <- predict(fit, type = "response", shrink = FALSE)
hat_shr <- predict(fit, type = "response", shrink = TRUE)
c(rmse_unshrunk = round(sqrt(mean((hat_raw - signal)^2)), 4),
  rmse_shrunk   = round(sqrt(mean((hat_shr - signal)^2)), 4))

# Reconstruct only a small target block without materialising the full matrix
round(predict(fit, rows = 1:4, cols = 1:3, type = "link", shrink = TRUE), 3)
