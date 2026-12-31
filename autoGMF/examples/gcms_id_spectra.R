\dontrun{
# Download and SHA-256 verify the NP-Atlas electron-ionisation library once
atlas <- gcms_id_spectra()
dim(atlas$spectra)
head(atlas$metadata[, c("compound_name", "retention_index_value")])
}

# Offline illustration: deconvolving 3 co-eluting GC/MS peaks with ordered GMF
set.seed(21)
n_scans <- 60; n_mz <- 35
scans <- seq_len(n_scans)
# Three partially overlapping chromatographic elution profiles
C_true <- cbind(
  45 * exp(-0.5 * ((scans - 18) / 2.8)^2),
  55 * exp(-0.5 * ((scans - 26) / 3.0)^2),
  40 * exp(-0.5 * ((scans - 44) / 2.6)^2)
)
# Sparse compound mass spectra (normalised m/z fragmentation patterns)
S_true <- matrix(0, n_mz, 3)
S_true[c(3, 7, 12, 19), 1]  <- c(0.45, 0.25, 0.20, 0.10)
S_true[c(5, 12, 22, 28), 2] <- c(0.35, 0.30, 0.25, 0.10)
S_true[c(8, 16, 25, 32), 3] <- c(0.40, 0.30, 0.20, 0.10)
Y_gcms <- matrix(rpois(n_scans * n_mz, 0.5 + tcrossprod(C_true, S_true)),
                 n_scans, n_mz)

fit_gcms <- gmf(Y_gcms, family = poisson("identity"), nonnegative = TRUE,
                ordered = TRUE, radius = 10L, max_rank = 5L, ncores = 1L)
# Recovered compounds and their apex retention scan indices
c(detected_compounds = fit_gcms$k)
if (fit_gcms$k > 0L) sort(apply(as.matrix(fit_gcms$U), 2L, which.max))
