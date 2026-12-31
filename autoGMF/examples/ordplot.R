# Generic ordplot() dispatching to autoGMF ordination biplot and scree diagnostics
set.seed(71)
n <- 45; p <- 15
habitat <- factor(rep(c("Forest", "Meadow", "Wetland"), each = n / 3))
centers <- rbind(c(-1.5, 0.8), c(1.4, 0.7), c(0.1, -1.5))
U <- centers[as.integer(habitat), ] + matrix(rnorm(n * 2, sd = 0.45), n, 2)
V <- cbind(seq(-1, 1, length.out = p), cos(seq(0, 2 * pi, length.out = p)))
Y_eco <- matrix(rpois(n * p, exp(1.3 + 0.65 * tcrossprod(U, V))), n, p,
                dimnames = list(paste0("Plot", seq_len(n)), paste0("Sp", seq_len(p))))

fit <- gmf(Y_eco, family = poisson("log"),
           row_intercept = TRUE, column_intercept = TRUE,
           max_rank = 4L, ncores = 1L)

p_biplot <- ordplot(fit, groups = habitat, top_loadings = 8L,
                    title = "Ecological Community CLR Ordination")
print(p_biplot)
