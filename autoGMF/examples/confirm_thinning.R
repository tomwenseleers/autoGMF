# Single-matrix Poisson count thinning: confirmatory inference without an external replicate
set.seed(42)
n <- 45; p <- 18
u1 <- seq(-1.6, 1.6, length.out = n)
u2 <- sin(seq(0, 2 * pi, length.out = n)) * 1.4
v1 <- seq(-1.0, 1.0, length.out = p)
v2 <- cos(seq(0, 2 * pi, length.out = p)) * 0.9
eta <- 1.6 + outer(u1, v1) + outer(u2, v2)
Y_counts <- matrix(rpois(n * p, exp(eta)), n, p)

# Binomial thinning splits Y into two strictly independent Poisson copies
res <- confirm_thinning(Y_counts, train_frac = 0.5, max_rank = 4L,
                        control = "FWER", alpha = 0.05, seed = 42L,
                        ncores = 1L)
res$fit
res$validation[, c("term", "deviance_drop", "p_value", "confirmed")]
res$confirmed_terms
