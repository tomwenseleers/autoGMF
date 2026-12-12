# bestrankGMF

**How many components should you keep?** A weak component may be detectable even when fitting it increases prediction error. `bestrankGMF` lets you choose which question to ask. It fits Gaussian, count, proportion and binary matrices, with optional nonnegative factors, sparse loadings and scores, and row and column covariates.

[Examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [Theory](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

![Rank recovery and reconstruction error for low-rank Gaussian signals. At intermediate strength the simulated threshold recovers more true ranks while the prediction rule gives lower error.](bestrangGMF/man/figures/signal.png)

Each point summarises 240 simulations. At relative signal strength 2.4 the simulated support rule recovered rank three 201 times. The prediction criterion never selected all three, yet its mean normalised squared reconstruction loss was 2.90 compared with 4.35. Rank zero is the target at the isolated leftmost points. See the [experiment scripts and tables](https://github.com/tomwenseleers/bestrankGMF/tree/main/benchmarks) for stratified results.

## Installation

The package requires R 4.1 or later and a C++17 toolchain for source installation. The package and function are named `bestrankGMF`. The source subdirectory is `bestrangGMF`.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrangGMF")
```

## Start with a low-rank signal

```r
library(bestrankGMF)
set.seed(18)
U <- matrix(rnorm(160), 80)
V <- matrix(rnorm(120), 60)
M <- tcrossprod(U, V)
draw <- function() M + matrix(rnorm(length(M)), nrow(M))

Y <- draw()
fit <- bestrankGMF(Y, dispersion = 1)
fit$k
fit$calibration
predict(fit, rows = 1:3, cols = 1:4, shrink = TRUE)

detect <- bestrankGMF(Y, ic = "support", dispersion = 1, null_draws = 199)
validate_terms(detect, draw())
```

The signed Gaussian identity case uses truncated SVD and permits `center = TRUE` for PCA. Supply a known variance in `dispersion` when available. With a fixed design, independent Gaussian noise and known variance, `null_draws` calibrates the probability of overestimating the residual rank. Outside this setting the error guarantee need not hold. The validation function compares a frozen fitted mean with each single-component deletion on an independent replicate.

## Choose a model

| Data | Main arguments |
|---|---|
| Continuous, signed | `gaussian()`, optionally `center = TRUE` |
| Nonnegative factors | `nonnegative = TRUE`, optionally `sparse = TRUE` |
| Count intensity | `poisson("identity")`, `nonnegative = TRUE`, positive background in `offset` |
| Count ratios | `poisson("log")` or `gmf_nb(theta = 8)`, optionally a log-exposure offset |
| Binary or grouped proportions | `binomial("logit")` with `trials = 1` or the observed totals |
| Extra dispersion | `quasipoisson()`, `quasibinomial()` or `gmf_nb()` |
| Ordered peaks | `poisson("identity")`, `nonnegative = TRUE`, `ordered = TRUE` |

```r
set.seed(61)
eta <- 0.6 + 0.45 * M
counts <- matrix(rpois(length(eta), exp(eta)), nrow(eta))
X <- cbind(intercept = 1, batch = rep(0:1, 40))
Z <- matrix(seq(-1, 1, length.out = ncol(counts)))
f <- bestrankGMF(counts, poisson(), X = X, Z = Z, max_rank = 8)
f
f$trace
```

`X` has one row per sample. `Z` has one row per feature. Include a constant in the design when needed. The fitted predictor is the sum of an offset, the nuisance terms and the latent product. Only latent components contribute to the reported count.

## Choose a criterion

* **Prediction** uses `ic = "prediction"`. On the signed Gaussian SVD path it selects exactly the [Gavish–Donoho hard threshold](https://arxiv.org/abs/1305.5870) for the supplied or estimated scale. For signed dense fits, `predict(f, shrink = TRUE)` shrinks the retained directions.
* **Detection and support** use `ic = "support"`. A noise bound and a support search cost favour reproducible structure. This can be conservative for sparse binary masks. Gaussian simulations can replace the analytic bound on the signed SVD path.
* **References** use `ic = "fgd"` or `ic = "chen_li"`. The latter uses the complete-data [Chen–Li](https://doi.org/10.1093/biomet/asab044) component charge, with separate adaptations for sparse supports and ordered windows.

## Limits of this research version

General fits use local Fisher scoring with cyclic rank-one updates and whole-model acceptance. Results depend on starting values, the rank ceiling and the optimisation budget. Inspect `cap_reached` and `trace`. Quasi-families supply a deviance comparison. A single binary observation per cell cannot identify extra-binomial dispersion. Outside the Gaussian reference case, the two adaptive penalties are research proposals. Correlation, separation, residual background and near-collinearity can change the selected count substantially.

The ordered method assumes local time support and a fixed or estimated background. It imposes no elution shape constraints. General GLMs use in-memory dense matrices. Sparse matrix input is supported for uncentred signed Gaussian SVD. No missing-value likelihood is implemented.

## Reproduce the study

See the [benchmark guide](https://github.com/tomwenseleers/bestrankGMF/blob/main/benchmarks/README.md) for seeds, downloads, scoring, limitations and the independent confirmation set. The site includes results for simulated single-cell counts, genotype structure, noisy LCD and Swimmer masks, high-component chromatography and measured spectra.

GPL version 2 or later.

