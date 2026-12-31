# Convenience S3 plot() method on an overdispersed NB2 microbiome GMF
set.seed(73)
n <- 48; p <- 16
cohort <- factor(rep(c("Control", "Antibiotic", "Probiotic"), each = n / 3))
centers <- rbind(c(-1.3, 0.7), c(1.5, -0.4), c(-0.2, -1.3))
U <- centers[as.integer(cohort), ] + matrix(rnorm(n * 2, sd = 0.4), n, 2)
V <- cbind(seq(-1.0, 1.0, length.out = p), cos(seq(0, 2 * pi, length.out = p)))
Y_nb <- matrix(rnbinom(n * p, size = 8, mu = exp(1.6 + 0.65 * tcrossprod(U, V))),
               n, p, dimnames = list(paste0("S", seq_len(n)), paste0("ASV", seq_len(p))))

fit <- gmf(Y_nb, family = gmf_nb(theta = 8),
           row_intercept = TRUE, column_intercept = TRUE,
           max_rank = 4L, ncores = 1L)

# S3 plot() forwards directly to ordplot.autoGMF()
p_bi <- plot(fit, groups = cohort, top_loadings = 8L,
             title = "NB2 Microbiome Ordination")
print(p_bi)
print(plot(fit, type = "scree"))
