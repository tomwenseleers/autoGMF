set.seed(5)
f <- bestrankGMF(matrix(rnorm(500), 25), dispersion = 1)
predict(f, rows = 1:4, cols = 1:3)
