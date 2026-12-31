# Universal inference testing composite Gaussian matrix rank caps on a replicate
set.seed(13)
n <- 32; p <- 12
u1 <- seq(-2.5, 2.5, length.out = n)
u2 <- cos(seq(0, 2 * pi, length.out = n)) * 2.0
v1 <- seq(-1.5, 1.5, length.out = p)
v2 <- sin(seq(0, 2 * pi, length.out = p)) * 1.3
signal <- outer(u1, v1) + outer(u2, v2)

# Fit model on training replicate, then test rank caps k <= 0, 1, 2 on held-out replicate
Y_train <- signal + matrix(rnorm(n * p), n, p)
Y_valid <- signal + matrix(rnorm(n * p), n, p)
fit_tr <- gmf(Y_train, dispersion = 1, max_rank = 4L, ncores = 1L)
pred_tr <- predict(fit_tr, type = "response")

# Rejects rank <= 0 and rank <= 1 while retaining rank <= 2
validate_rank(Y_valid, pred_tr, ranks = 0:2, dispersion = 1, control = "FWER")

# Covariate-adjusted regression rank test with nuisance column intercepts
X_cov <- matrix(rnorm(n * 4), n, 4)
B_r1 <- outer(c(1.8, -1.5, 1.2, 0.9), seq(-1.2, 1.2, length.out = p))
mu_reg <- 3.0 + X_cov %*% B_r1
Y_reg_tr <- mu_reg + matrix(rnorm(n * p), n, p)
Y_reg_va <- mu_reg + matrix(rnorm(n * p), n, p)
pred_reg <- cbind(1, X_cov) %*% qr.solve(cbind(1, X_cov), Y_reg_tr)
validate_rank(Y_reg_va, pred_reg, ranks = 0:1, dispersion = 1,
              design = X_cov, nuisance = matrix(1, n, 1), control = "FDR")
