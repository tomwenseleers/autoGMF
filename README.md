# bestrankGMF

**A Unified Exponential-Family Framework for Low-Rank Matrix Factorisation with Automatic Best-Rank Recovery**

[Examples & Special Cases](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [Mathematical Theory & Complexity](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks & Scaling](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

---

`bestrankGMF` provides a single, mathematically unified framework for estimating low-rank latent structure and **automatically recovering the optimal number of components** under arbitrary **exponential dispersion families** and differentiable link functions. By choosing the noise law (`family`), link function, nonnegativity constraint (`nonnegative`), entrywise sparsity structure (`sparse`), and centring or nuisance covariate designs (`center`, `X`, `Z`, `offset`), one penalized-deviance criterion and one fast C++17 / Krylov solver seamlessly encompass all major classical and modern matrix factorisations:

| Special Case | `bestrankGMF()` Specification | Underlying Loss / Divergence | Automatic-Rank Solver |
|---|---|---|---|
| **Truncated SVD** | `gaussian("identity")` | Squared Frobenius | Adaptive doubling Krylov (`RSpectra`), $O(\mathrm{nnz}(Y)k_0)$ |
| **PCA** | `gaussian("identity"), center = TRUE` | Centred Frobenius | Projected adaptive Krylov SVD |
| **Sparse PCA** | `gaussian("identity"), sparse = "loadings", center = TRUE` | Centred Frobenius + Kraft $\ell_0$ loadings | Closed-form $\ell_0$ C++17 + diagonal screening |
| **Biclustering / Sparse SVD** | `gaussian("identity"), sparse = "both"` | Frobenius + Kraft $\ell_0$ on $U,V$ | Closed-form $\ell_0$ C++17 cyclic |
| **Exponential-Family GMF** | `poisson()`, `binomial()`, `gmf_nb()`, `Gamma()`, `inverse.gaussian()`, `quasi*()` + `X`, `Z`, `offset` | Arbitrary Bregman / GLM deviance | Certified 1-D C++17 Newton/Fisher, $O(npk)$ per sweep |
| **Euclidean NMF** | `gaussian("identity"), nonnegative = TRUE` | Squared Frobenius ($U,V \ge 0$) | Exact closed-form HALS/NNLS C++17 |
| **KL / I-Divergence NMF** | `poisson("identity"), nonnegative = TRUE` | Generalised KL / I-divergence | Projected 1-D Fisher C++17 |
| **Itakura–Saito NMF** | `Gamma("log")` or `Gamma("identity"), nonnegative = TRUE` | Itakura–Saito divergence | Certified observed Newton (log) / Fisher |
| **Binary / Logistic NMF** | `binomial("logit"), nonnegative = TRUE, sparse = TRUE` | Bernoulli / binomial deviance | Correlation dictionary + certified 1-D Newton |
| **Multichannel Spectral NMF** | `poisson("identity"), nonnegative = TRUE, ordered = TRUE` | Windowed Poisson KL ($K > \min(n,p)$) | Safeguarded 1-D concave Newton + peak merging |

---

## Why `bestrankGMF`?

### 1. Target-Aware Automatic Rank Selection & Breaking the BBP Barrier

Optimal model order depends on the statistical goal. In white Gaussian noise, the rank minimising mean-matrix reconstruction error (`ic = "prediction"`, algebraically equivalent to the **Gavish–Donoho optimal hard threshold**) differs sharply from the rank maximising exact latent-component detection (`ic = "support"`, with analytic or finite-sample bidiagonal Wishart Monte Carlo calibration). Furthermore, activating loading sparsity (`sparse = "loadings", center = TRUE`) charges only the active support via exact Kraft-inequality coding $L(J) = \log p + \log\binom{p}{t}$, **breaking the dense BBP phase transition** and cutting reconstruction error by up to **12×**:

![Phase transitions in truncated SVD and high-dimensional Sparse PCA](bestrankGMF/man/figures/signal.png)

### 2. Superior Asymptotic & Empirical Time Complexity

Conventional rank selection for GMF and NMF multiplies runtime by $V$-fold cross-validation over $k = 1,\dots,K_{\max}$, regularisation-path $\lambda$-grids, full $O(np\min(n,p))$ SVDs, or cubic $O(k^3)$ IRLS factor inversions. `bestrankGMF` replaces all of these with:

- **Adaptive doubling Krylov partial SVD** on the spectral path: $O(\mathrm{nnz}(Y)k_0)$ time instead of $O(np\min(n,p))$ — **11.2× faster** than full SVD at $3{,}000 \times 3{,}000$ dense (`0.66 s` vs. `7.37 s`) and **0.12 s** on an $8{,}000 \times 8{,}000$ sparse matrix (**64M entries**).
- **Linear-in-rank $O(npk)$ compiled C++17 1-D cyclic scoring** with **closed-form Gaussian updates** and **self-bounded log-curvature 1-pass certified Newton descent** (eliminating backtracking for log-Poisson, logit-Binomial, log-Negative-Binomial, and log-Gamma) — **15.4× faster** than 3-fold `sgdGMF` CV (`2.05 s` vs. `31.5 s` at $400\times 300$), **36× faster** than `NNLM` CV, and **139× faster** than `NMF` rank surveys while terminating immediately at $\hat{k}+1$.

![Cross-regime single-threaded runtime scaling](bestrankGMF/man/figures/scaling.png)

### 3. Arbitrary Exponential Families, Parts-Based Binary NMF, and $K > p$ Spectral Deconvolution

Across **36 exponential-family and link combinations** (360 fits), both adaptive criteria achieve **72/72 (100%)** exact null recovery and **107/108 (99.1%)** exact rank recovery. Strength-gated Fisher-information participation $\omega(S) = (1 - E_0/S)_+$ prevents null overfitting under variable sequencing depth while raising weak-signal scRNA-seq exact rank recovery from **10/24 to 19/24**, and separable-metric spectral shrinkage strictly reduces KL risk on **64/64** nonzero fits.

![Parts-based binary NMF recovery on corrupted Swimmer images and LCD digits](bestrankGMF/man/figures/parts_nmf.png)

For multichannel ordered count matrices such as GC–MS chromatograms, windowed identity-Poisson NMF resolves **500 co-eluting compounds across only 258 ion channels** ($K > p$) without parametric peak-shape assumptions:

![High-order multichannel GC-MS spectral deconvolution](bestrankGMF/man/figures/chromatography.png)

---

## Information Criteria

| `ic` | Statistical Objective | Penalty Formulation |
|---|---|---|
| `"prediction"` | **Mean-matrix reconstruction / denoising** | Adaptive Fisher-information price $C_P(S,a,b,L)$; algebraically identical to Gavish–Donoho optimal hard thresholding in Gaussian SVD, with optional `predict(..., shrink = TRUE)` Frobenius shrinkage. |
| `"support"` | **Exact component & support detection** | Rectangular-scan envelope $C_S = \{\sqrt{a}+\sqrt{b}+\sqrt{2(L+\log(1/\alpha))}\}^2$ with Kraft-inequality support coding $L(I,J)$; supports exact finite-sample Wishart simulation (`null_draws = 199`) on the spectral path. |
| `"fgd"` | **Fixed Gavish–Donoho benchmark** | Constant squared GD threshold $\lambda_{\mathrm{GD}}$ in deviance units (extended to sparse supports with $+2L$). |
| `"chen_li"` | **Latent factor count benchmark** | Joint-likelihood information criterion of [Chen & Li (2022)](https://doi.org/10.1093/biomet/asab044), $\max(m,l)\log(\min(m,l))$ per component. |

In Gaussian NMF without entrywise sparsity, any constant per-component cost $C$ is algebraically equivalent to the grouped column-$\ell_{2,0}$ NMF objective of [He & Gu (2026)](https://arxiv.org/abs/2607.24193) at $\gamma = 0$ and $\lambda = \phi C / 4$ (see the [theory vignette](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html)).

---

## Installation

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrankGMF")
```

Requires R $\ge$ 4.1 and a C++17 compiler (Rtools on Windows).

---

## Quick-Start Recipes Across All Factorisation Regimes

### 1. Truncated SVD & PCA with Optimal Shrinkage

```r
library(bestrankGMF)
set.seed(18)
U <- matrix(rnorm(160), 80); V <- matrix(rnorm(120), 60)
M <- tcrossprod(U, V)
Y <- M + matrix(rnorm(length(M)), 80)

# Optimal prediction-risk SVD (exact Gavish-Donoho threshold) + spectral shrinkage
fit <- bestrankGMF(Y, dispersion = 1)
fit$k
pred_shrunk <- predict(fit, shrink = TRUE)

# PCA (centred columns) with finite-sample Wishart null detection
pca <- bestrankGMF(Y, center = TRUE, dispersion = 1, ic = "support", null_draws = 199)
validate_terms(pca, M + matrix(rnorm(length(M)), 80))
```

### 2. High-Dimensional Sparse PCA (Automatic Rank & Loading Support)

```r
set.seed(2026)
n <- 96; p <- 480
V0 <- matrix(0, p, 3)
for (h in 1:3) V0[(1:12) + (h - 1) * 12, h] <- rep(c(1, -1), 6) / sqrt(12)
Y <- sqrt(2.4 * sqrt(p / n)) * tcrossprod(matrix(rnorm(n * 3), n), V0) + matrix(rnorm(n * p), n)

spca <- bestrankGMF(Y, sparse = "loadings", center = TRUE, dispersion = 1, max_rank = 8)
spca$k                      # recovers exact rank 3
which(rowSums(spca$V != 0) > 0) # recovers the 36 active variables
```

### 3. Exponential-Family GMF with Covariates & Offsets (Negative Binomial / Poisson / Binomial)

```r
set.seed(61)
X <- cbind(intercept = 1, batch = rep(0:1, 40))
Z <- matrix(seq(-1, 1, length.out = 60))
counts <- matrix(rnbinom(4800, mu = exp(0.6 + 0.45 * M), size = 8), 80)

# Negative-binomial GMF with automatic size estimation, covariates X, Z, and optimal shrinkage
gmf <- bestrankGMF(counts, gmf_nb(), X = X, Z = Z, max_rank = 8)
gmf
mu_hat <- predict(gmf, shrink = TRUE)
```

### 4. Nonnegative Matrix Factorisation (Euclidean, KL-Poisson, Itakura–Saito Gamma, Binary)

```r
# Euclidean NMF (closed-form C++ HALS), KL-Poisson NMF, Itakura-Saito Gamma NMF, or Binary NMF:
nmf_euclid <- bestrankGMF(Y_pos, gaussian("identity"), nonnegative = TRUE)
nmf_kl     <- bestrankGMF(Y_cnt, poisson("identity"),  nonnegative = TRUE, offset = 0.2)
nmf_is     <- bestrankGMF(Y_psd, Gamma("log"),         nonnegative = TRUE)
nmf_binary <- bestrankGMF(Y_bin, binomial("logit"),    nonnegative = TRUE, sparse = TRUE)
```

### 5. Windowed Multichannel Spectral Deconvolution (GC–MS, $K > p$)

```r
set.seed(28)
H <- cbind(dnorm(1:200, 80, 4), dnorm(1:200, 90, 5))
S <- matrix(rexp(40), 2); S[S < 1] <- 0
ions <- matrix(rpois(4000, 0.2 + H %*% (300 * S)), 200)

peaks <- bestrankGMF(ions, poisson("identity"), nonnegative = TRUE,
                     ordered = TRUE, scope = "local", radius = 20, offset = 0.2)
peaks$k
```

---

## Citation & License

Licensed under **GPL ($\ge$ 2)**. Complete benchmark scripts, seeds, and CSV tables are archived in [`benchmarks/`](https://github.com/tomwenseleers/bestrankGMF/tree/main/benchmarks).
