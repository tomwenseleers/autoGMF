# Publication-ready ggplot2 biplots, score plots, and scree plots for autoGMF
set.seed(72)
n <- 54; p <- 18
habitat <- factor(rep(c("Alpine", "Boreal", "Temperate"), each = n / 3))
centers <- rbind(c(-1.5, 0.9), c(1.4, 0.8), c(0.0, -1.6))
U <- centers[as.integer(habitat), ] + matrix(rnorm(n * 2, sd = 0.4), n, 2)
V <- cbind(seq(-1.1, 1.1, length.out = p), sin(seq(0, 2 * pi, length.out = p)))
Y_comm <- matrix(rpois(n * p, exp(1.4 + 0.6 * tcrossprod(U, V))), n, p,
                 dimnames = list(paste0("Site", seq_len(n)), paste0("Genus", seq_len(p))))

fit <- gmf(Y_comm, family = poisson("log"),
           row_intercept = TRUE, column_intercept = TRUE,
           max_rank = 4L, ncores = 1L)

# 1. Grouped CLR biplot with angularly balanced loading vectors and spider segments
p1 <- ordplot(fit, type = "biplot", groups = habitat,
              scaling = "symmetric", top_loadings = 10L,
              select_loadings = "extremes", ellipse = TRUE, spider = TRUE,
              title = "Compositional Community Biplot")
print(p1)

# 2. Scree plot of latent singular values
p2 <- ordplot(fit, type = "scree")
print(p2)

# 3. ggplot2::autoplot() score view with convex hulls
p3 <- ggplot2::autoplot(fit, type = "scores", groups = habitat,
                        ellipse = FALSE, hull = TRUE)
print(p3)
