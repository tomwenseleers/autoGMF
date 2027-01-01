# Native complex-valued matrix factorisation & phase-aware Complex NMF
set.seed(42)
# 1. Complex low-rank matrix (circular complex Gaussian noise, automatic rank!)
n <- 40L; p <- 30L
U_true <- matrix(complex(real = rnorm(n * 2L), imaginary = rnorm(n * 2L)), n, 2L)
V_true <- matrix(complex(real = rnorm(p * 2L), imaginary = rnorm(p * 2L)), p, 2L)
Y_clean <- U_true %*% Conj(t(V_true))
Y_noisy <- Y_clean + matrix(complex(real = rnorm(n * p, 0, 0.35),
                                    imaginary = rnorm(n * p, 0, 0.35)), n, p)
fit_c <- gmf(Y_noisy, ic = "prediction", ncores = 2L)
print(fit_c)

# 2. Complex missing-entry completion (e.g. undersampled MRI k-space)
Y_na <- Y_noisy
Y_na[sample.int(n * p, size = round(0.4 * n * p))] <- NA_complex_
fit_na <- gmf(Y_na, ic = "prediction", ncores = 2L)
cat("Recovered rank with 40% missing:", fit_na$k, "\n")

# 3. Sparse complex matrix without densification
re_sp <- Matrix::rsparsematrix(30L, 25L, density = 0.25)
im_sp <- Matrix::rsparsematrix(30L, 25L, density = 0.25)
cs <- complex_sparse(re_sp, im_sp)
fit_sp <- gmf(cs, max_rank = 4L, ncores = 2L)
cat("Sparse complex rank:", fit_sp$k, "\n")
