# Extended GLRM families: ZINB, ZIP, Dirichlet-Multinomial, Student-t, Tobit,
# mixed-type clinical tables with missing values, and archetypal analysis
set.seed(7)
n <- 45; p <- 20
U <- matrix(rnorm(n * 2), n, 2)
V <- matrix(rnorm(p * 2), p, 2)
eta <- tcrossprod(U, V)

# 1. Single-cell dropout counts: Zero-Inflated NB2 and Zero-Inflated Poisson
Y_zinb <- matrix(rnbinom(n * p, mu = exp(1.1 + 0.5 * eta), size = 3), n, p)
Y_zinb[runif(n * p) < 0.35] <- 0
fit_zinb <- gmf(Y_zinb, family = gmf_zinb(), max_rank = 3L, ncores = 1L)
c(zinb_rank = fit_zinb$k, mean_dropout = round(mean(fit_zinb$pi0), 2))

Y_zip <- matrix(rpois(n * p, exp(1.1 + 0.5 * eta)), n, p)
Y_zip[runif(n * p) < 0.30] <- 0
gmf(Y_zip, family = gmf_zip(), max_rank = 3L, ncores = 1L)$k

# 2. Overdispersed microbiome counts: pseudocount-free Dirichlet-Multinomial
A_dm <- exp(0.6 + 0.5 * eta)
Y_dm <- t(apply(A_dm, 1L, function(a) {
  g <- rgamma(p, a, 1)
  rmultinom(1L, 300L, g / sum(g))
}))
fit_dm <- gmf(Y_dm, family = gmf_dm(), max_rank = 3L, ncores = 1L)
c(dm_rank = fit_dm$k, max_simplex_err = max(abs(rowSums(fit_dm$mu) - 1)))

# 3. Outlier-robust Student-t PCA & left-censored Tobit proteomics (LOD = 0)
Y_out <- 1.6 * eta + matrix(rnorm(n * p, sd = 0.4), n, p)
spike_idx <- sample.int(n * p, 25L)
Y_out[spike_idx] <- Y_out[spike_idx] + 20
fit_t <- gmf(Y_out, family = gmf_student_t(df = 4), max_rank = 3L, ncores = 1L)

Y_tob <- pmax(1.2 + eta + matrix(rnorm(n * p, sd = 0.4), n, p), 0)
fit_tob <- gmf(Y_tob, family = gmf_tobit(lod = 0), max_rank = 3L, ncores = 1L)
c(student_t_rank = fit_t$k, tobit_rank = fit_tob$k)

# 4. Mixed-type patient table (Gaussian + Poisson + Binomial + Ordinal + NA)
df_mix <- data.frame(
  biomarker1 = 1 + eta[, 1] + rnorm(n, sd = 0.4),
  biomarker2 = eta[, 2] + rnorm(n, sd = 0.4),
  lesion_cnt = rpois(n, exp(1 + 0.5 * eta[, 3])),
  responder  = rbinom(n, 1L, plogis(eta[, 4])),
  severity   = as.integer(cut(eta[, 5] + rnorm(n, sd = 0.4), c(-Inf, -1, 0, 1, Inf)))
)
df_mix$biomarker1[1:4] <- NA
fams <- list(gaussian(), gaussian(), poisson(), binomial(), gmf_ordinal())
gmf(df_mix, family = fams, max_rank = 3L, ncores = 1L)$k

# 5. Archetypal analysis on simplex-admixed spectral profiles
W_sim <- matrix(rexp(n * 2), n, 2); W_sim <- W_sim / rowSums(W_sim)
Y_sim <- tcrossprod(W_sim, matrix(runif(p * 2, 1, 8), p, 2)) +
  matrix(rnorm(n * p, sd = 0.2), n, p)
fit_arch <- gmf(Y_sim, archetypal = TRUE, max_rank = 3L, ncores = 1L)
c(archetypes = fit_arch$k, max_rowsum_err = max(abs(rowSums(fit_arch$U) - 1)))
