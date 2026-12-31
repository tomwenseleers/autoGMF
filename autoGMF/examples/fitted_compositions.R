# Recovering denoised simplex compositions under 5-fold library-depth variation
set.seed(44)
n <- 45; p <- 12
u1 <- seq(-1.4, 1.4, length.out = n)
v1 <- seq(-1.1, 1.1, length.out = p)
base_log <- runif(p, 0.5, 2.0)
log_prop <- outer(rep(1, n), base_log) + outer(u1, v1)
P_true <- exp(log_prop) / rowSums(exp(log_prop))

# Sample counts with strongly heterogeneous sequencing depths (100 to 500 reads)
lib_size <- round(seq(100, 500, length.out = n))
Y_reads <- t(vapply(seq_len(n), function(i) rmultinom(1L, lib_size[i], P_true[i, ]),
                    numeric(p)))
rownames(Y_reads) <- paste0("Site", seq_len(n))
colnames(Y_reads) <- paste0("OTU", seq_len(p))

fit <- gmf(Y_reads, family = poisson("log"),
           row_intercept = TRUE, column_intercept = TRUE,
           max_rank = 3L, ncores = 1L)

P_hat <- fitted_compositions(fit)
c(max_rowsum_err = max(abs(rowSums(P_hat) - 1)),
  cor_with_true  = round(cor(c(P_hat), c(P_true)), 3))
# Inspect denoised relative abundances for the first 4 sites and 5 OTUs
round(fitted_compositions(fit, rows = 1:4, cols = 1:5), 3)
