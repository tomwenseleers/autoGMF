set.seed(64)
y <- matrix(rnbinom(1200, size = 8, mu = 5), 40)
fit <- bestrankGMF(y, gmf_nb(theta = 8), max_rank = 2)
fit$theta
