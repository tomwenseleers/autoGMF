# Split-replicate confirmatory validation of latent transcriptional modules
set.seed(329)
n <- 50; p <- 16
u1 <- seq(-2.2, 2.2, length.out = n)
u2 <- sin(seq(0, 2 * pi, length.out = n)) * 1.8
v1 <- seq(-1.5, 1.5, length.out = p)
v2 <- cos(seq(0, 2 * pi, length.out = p)) * 1.2
mu_true <- outer(u1, v1) + outer(u2, v2)

# Independent biological replicates (training vs frozen validation)
Y_train <- mu_true + matrix(rnorm(n * p), n, p)
Y_valid <- mu_true + matrix(rnorm(n * p), n, p)

fit <- gmf(Y_train, dispersion = 1, max_rank = 5L, ncores = 1L)

# 1. Exact FWER control against the fixed deletion null
validate_terms(fit, Y_valid, control = "FWER")

# 2. Composite subspace null allowing amplitude refitting under e-BH FDR control
validate_terms(fit, Y_valid, control = "FDR", null = "subspace")

# 3. Conditional Poisson row-total confirmation for variable-depth count replicates
eta_cnt <- outer(rnorm(n, 0, 0.3), rep(1, p)) + 0.45 * mu_true + 1.5
Y_cnt_tr  <- matrix(rpois(n * p, exp(eta_cnt)), n, p)
Y_cnt_val <- matrix(rpois(n * p, exp(eta_cnt + outer(rnorm(n, 0, 0.4), rep(1, p)))), n, p)
fit_cnt <- gmf(Y_cnt_tr, family = poisson("log"), row_intercept = TRUE,
               max_rank = 3L, ncores = 1L)
validate_terms(fit_cnt, Y_cnt_val, null = "conditional", control = "FWER")
