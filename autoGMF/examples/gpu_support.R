library(autoGMF)

# Probe cross-platform OpenCL GPU availability (zero SDK dependency)
cat("GPU available:", gpu_available(), "\n")
info <- gpu_info()
print(info$devices)
cat("Setup note:", info$setup_hint, "\n")

# Safe cross-platform usage with automatic CPU fallback
set.seed(1)
U <- matrix(rexp(120 * 2), 120, 2)
V <- matrix(rexp(60 * 2), 60, 2)
Y <- matrix(rpois(120 * 60, exp(tcrossprod(U, V) * 0.4)), 120, 60)
fit <- gmf(Y, family = poisson("log"), gpu = "auto", max_rank = 4L, ncores = 2L)
print(fit)
