# bestrankGMF

**Generalised matrix factorisation with automatic rank selection, optional sparsity and nonnegativity constraints**

[Getting started](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [Algorithm & theory](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Function reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

In a principal component analysis one of the first questions is how many principal components to retain. Much the same question arises in nonnegative matrix factorisation (NMF), e.g. when trying to estimate how many compounds co-elute in a GC–MS run and what their individual elution profiles and mass spectra look like.

`bestrankGMF` estimates the number of components as part of the factorisation. For normally distributed errors, an identity link and unconstrained factors, this amounts to a truncated singular value decomposition (SVD) with an automatically selected rank. For counts, binary data or proportions, one can specify the error distribution and link function in much the same way as in `glm()`. The low-rank structure then applies to the **linear predictor**. Both the scores and the loadings can optionally be constrained to be nonnegative and/or sparse.

## How many components should one retain?

This depends in part on what one intends to do with the factorisation. Suppose that a third principal component can just be distinguished from the noise. Even if the underlying signal is indeed of rank three, its third singular vector may be so poorly estimated that the rank-two approximation gives a better reconstruction.

![Rank recovery and reconstruction error as a function of signal strength.](bestrangGMF/man/figures/signal.png)

We simulated matrices of rank three with independent Gaussian errors, varying the signal strength and the ratio of the two matrix dimensions. At a relative signal strength of 2.4, the simulated noise threshold gave the correct rank in 201 of 240 simulations. The Gavish–Donoho threshold gave the correct rank in none of them, yet gave a considerably smaller mean squared Frobenius error after normalisation (2.90 vs. 4.35). The isolated points at zero correspond to matrices containing noise only. The [benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) give the simulation settings and results for the other noise models.

### Which information criterion to use?

For **prediction or denoising**, we would generally start with `ic = "prediction"`. If the main interest is in **detecting individual components**, we would also fit the model with `ic = "support"`. Two further criteria are implemented to allow a direct comparison with the methods of Gavish & Donoho and Chen & Li.

| `ic` | Aim | Criterion used in `bestrankGMF` |
|---|---|---|
| `"prediction"` | Minimise reconstruction error | Adjusts the penalty for each component according to its estimated strength and the distribution of Fisher information over the rows and columns. |
| `"fgd"` | Prediction, using a fixed GD penalty | Uses the [Gavish–Donoho hard threshold](https://arxiv.org/abs/1305.5870) for the given matrix dimensions, expressed on the scale of the deviance divided by the dispersion. There is no further adjustment for signal strength. |
| `"support"` | Detect components and, in sparse models, account for selection of the nonzero scores and loadings | Estimates how large a component one might fit to noise alone, allowing for the number of possible choices of the active rows and columns. |
| `"chen_li"` | Estimate the number of latent factors | Uses the penalty from the [joint-likelihood information criterion of Chen & Li](https://doi.org/10.1093/biomet/asab044). For a complete matrix with `n` rows and `p` columns the penalty per factor is `max(n,p) * log(min(n,p))`. |

For the usual unconstrained Gaussian SVD, `"prediction"` and `"fgd"` select **exactly the same rank** at a given noise variance, although their numerical penalties differ. The optimality result of Gavish & Donoho concerns the asymptotic reconstruction error of hard thresholding in white noise. The consistency result of Chen & Li concerns the number of factors in their generalised latent factor model. Neither result establishes which elements of a loading vector are nonzero.

The distinction is quite relevant in NMF. For example, in the Swimmer data there are four limbs, each of which can take four positions. The 256 noiseless images have ordinary rank 13 and nonnegative rank 16. Even a factorisation with 16 components need not recover the 16 limb masks. We therefore report both the estimated number of components and the similarity of the estimated and true masks.

### What is the basis of the support criterion?

The largest singular value of an `n` by `p` matrix of independent standard normal errors is unlikely to exceed `sqrt(n) + sqrt(p) + sqrt(2 * log(1/alpha))`. In the Gaussian SVD problem with known noise variance and fixed covariates, this gives an upper bound of `alpha` on the probability of **overestimating** the rank. Setting `null_draws = 199` gives a generally less conservative cut-off by simulating the largest noise singular value. Neither calculation controls how often a weak component is missed.

This argument builds on [Gaussian singular value bounds](https://case.edu/artsci/math/szarek/TeX/DavSzaHB.pdf), [rank-penalised estimation](https://doi.org/10.1214/11-AOS876) and [penalties for searching over many models](https://doi.org/10.1007/s100970100031). What we investigate here is whether the effective dimensions of the matrix can be estimated from the Fisher information for the individual scores and loadings, and how much weight to give these estimates as a function of signal strength. For generalised and constrained factorisations this is a proposed approximation. Its performance varies considerably across datasets. The [theory article](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) derives the four criteria and illustrates them on the same matrix.

### Relation to column ℓ₂,₀-penalised NMF

[He & Gu (2026, eq. 1)](https://arxiv.org/html/2607.24193v2) penalise the number of nonzero columns of both factor matrices. Since a component contributes only if both its score and loading vector are nonzero, a factorisation with `k` active pairs incurs a penalty of `2 * lambda * k` in their formulation.

For ordinary Gaussian NMF without entrywise sparsity, `"fgd"`, `"chen_li"` and analytic `"support"` each give a constant penalty `C` per component. Setting `lambda = dispersion * C / 4` gives the same objective up to scaling when the additional ridge term of He & Gu is omitted. The factor of four arises because they use half the residual sum of squares and count each pair twice. `"prediction"` generally gives different penalties to different components. He & Gu choose the order from changes in reconstruction error along a regularisation path. Here we compare the change in scaled deviance directly with the change in penalty. See the [derivation](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html#relation-to-column-sparsity-in-nmf).

## Installation

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrangGMF")
```

Source installation requires R 4.1 or later and a C++17 compiler (Rtools on Windows). The package and main function are called `bestrankGMF`. The source directory in the repository is `bestrangGMF`.

## Some examples

### Truncated SVD and principal component analysis

```r
library(bestrankGMF)
set.seed(18)
U <- matrix(rnorm(160), 80)
V <- matrix(rnorm(120), 60)
M <- tcrossprod(U, V)
draw <- function() M + matrix(rnorm(length(M)), nrow(M))
Y <- draw()

fit <- bestrankGMF(Y, dispersion = 1)
fit$k                           # estimated rank
fit$calibration                 # strength and penalty per component
predict(fit, rows = 1:3, cols = 1:4, shrink = TRUE)

# Compare the four criteria on the same data
vapply(c("prediction", "fgd", "support", "chen_li"), function(ic)
  bestrankGMF(Y, dispersion = 1, ic = ic)$k, numeric(1))

# Check the contribution of each component on a new measurement
detect <- bestrankGMF(Y, ic = "support", dispersion = 1, null_draws = 199)
validate_terms(detect, draw())
```

For PCA use `center = TRUE` to subtract the column means before the SVD. In this example the error variance is known. Leaving out `dispersion` estimates it from the bulk of the singular values. For signed dense prediction fits, `shrink = TRUE` shrinks the retained singular values without changing the reported number of components.

### Count data with row and column covariates

```r
set.seed(61)
eta <- 0.6 + 0.45 * M
counts <- matrix(rpois(length(eta), exp(eta)), nrow(eta))
X <- cbind(intercept = 1, batch = rep(0:1, 40))
Z <- matrix(seq(-1, 1, length.out = ncol(counts)))
f <- bestrankGMF(counts, poisson("log"), X = X, Z = Z, max_rank = 8)
f
f$trace
```

Here `X` specifies an intercept and a batch effect for each column. Each row has its own regression coefficient for the covariate in `Z`. Only the residual low-rank term is counted. For overdispersed counts one can use `quasipoisson()` or `gmf_nb()`, which estimates a common negative-binomial size parameter. For grouped binary data use proportions as the response, `binomial("logit")` or `quasibinomial("logit")` as the family, and pass the denominators via `trials`.

### Nonnegative factorisation of multichannel data

```r
# Two partially overlapping elution profiles measured in 20 ion channels
set.seed(28)
H <- cbind(dnorm(1:200, 80, 4), dnorm(1:200, 90, 5))
S <- matrix(rexp(40), 2)
S[S < 1] <- 0
ions <- matrix(rpois(4000, 0.2 + H %*% (300 * S)), 200)
peaks <- bestrankGMF(ions, poisson("identity"), nonnegative = TRUE,
                    ordered = TRUE, scope = "local", radius = 20, offset = 0.2)
peaks$k
```

The [chromatography example](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html#ordered-scans) gives a larger example. Both `"local"` and `"global"` restrict the time interval over which a compound can elute. The difference is whether the component penalty is calculated for this interval or for the whole chromatogram. No log-concavity or unimodality constraint is imposed. The ordered solver supports `"prediction"`, `"support"` and `"chen_li"`.

## Interpretation and limitations

General fits use conditional Fisher scoring, revisiting all previously fitted components. As in other alternating NMF algorithms, the solution may depend on the starting values. Check `cap_reached` and `trace`, particularly when several components overlap. In sparse fits both comparison penalties depend on the active dimensions and the cost of selecting the support. These and the windowed penalties are adaptations of the published criteria.

The general solver requires a complete matrix that fits in memory. An uncentred signed Gaussian SVD can also use a sparse input matrix. The [benchmark scripts and results](https://github.com/tomwenseleers/bestrankGMF/tree/main/benchmarks) include simulated single-cell RNA counts, genotype data, noisy LCD digits and Swimmer images, chromatograms, hyperspectral images and fluorescence data.

GPL version 2 or later.

