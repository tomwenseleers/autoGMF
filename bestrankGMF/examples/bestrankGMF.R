set.seed(18)
U <- matrix(rnorm(160), 80)
V <- matrix(rnorm(120), 60)
Y <- tcrossprod(U, V) + matrix(rnorm(4800), 80)
fit <- bestrankGMF(Y, dispersion = 1)
fit$k
fit$calibration
X <- cbind(1, rep(0:1, 40))
adjusted <- bestrankGMF(Y, X = X, ic = "support", dispersion = 1)
predict(adjusted, rows = 1:3, cols = 1:4)
