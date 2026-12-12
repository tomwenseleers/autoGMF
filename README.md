# bestrankGMF

**Matrix factorisation with automatic rank selection**

`bestrankGMF()` fits a truncated SVD, PCA, sparse PCA and several forms of nonnegative matrix factorisation (NMF) as special cases of one generalised linear model. It selects the number of components for **prediction** (`ic = "prediction"`) or **support recovery** (`ic = "support"`).

![Noisy binary Swimmer images, their reconstructions and the 16 fitted limb masks](bestrankGMF/man/figures/swimmer.png)

**Swimmer.** With a 1% chance of flipping each pixel, logistic NMF found all 16 limb positions and reconstructed all 256 images exactly in [this run](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#binary-images). The clean matrix has ordinary rank 13 and nonnegative rank 16.

![Nearest neighbours from the same blood population using all genes and using 11 negative-binomial NMF scores](bestrankGMF/man/figures/metagenes.png)

**Single-cell RNA sequencing.** We grouped all 32,738 genes into 64 metagenes and fitted negative-binomial NMF to [94,655 cells](https://doi.org/10.1038/ncomms14049) in 6½ minutes. The model selected 11 components in the run shown and 9–10 in three further fits. We used the ten population labels only for evaluation. In five balanced samples of 400 cells, the proportion of neighbours from the same population rose from 46% with the original counts to 70% after grouping and 71% with the fitted scores. [Which populations remained difficult to distinguish?](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#scaling-up-to-94655-cells)

[Examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [Theory](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Function reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

## One model, many familiar factorisations

For observations $Y_{ij}$ with mean $\mu_{ij}$, the simplest form of the model is

$$
g(\mu_{ij}) = O_{ij} + \sum_{d=1}^{k} u_{id}v_{jd}.
$$

Here $g$ is the link function, $O$ is an optional offset and $u_d$ and $v_d$ are the scores and loadings of component $d$. We can also include row and column covariates. The family determines how we measure lack of fit, and the link determines whether the terms add on the original scale, the log scale or, for example, the log-odds scale.

| Factorisation | Arguments to `bestrankGMF(Y, ...)` | What is fitted |
|---|---|---|
| Truncated SVD | `family = gaussian()` (default) | Least-squares approximation of the matrix |
| PCA | `center = TRUE` | Low-rank approximation after column centring |
| Sparse PCA | `center = TRUE, sparse = "loadings"` | A subset of variables for each component |
| Sparse SVD / biclustering | `sparse = "both"` | A subset of rows and columns for each component |
| Euclidean NMF | `nonnegative = TRUE` | Nonnegative factors with squared-error loss |
| Kullback–Leibler NMF | `family = poisson("identity"), nonnegative = TRUE, offset = b` | Additive intensities over a background $b$ |
| Itakura–Saito NMF | `family = Gamma("identity"), nonnegative = TRUE, offset = b` | Positive means with constant coefficient of variation |
| Logistic PCA | `family = binomial("logit"), center = TRUE` | Low-rank log odds with column intercepts |
| Logistic NMF | `family = binomial("logit"), nonnegative = TRUE, sparse = "both"` | Nonnegative contributions to the background log odds |
| Generalised matrix factorisation | `family = gmf_nb(), X = X, Z = Z, offset = O` | Here, log mean counts adjusted for row and column effects and an offset |
| Ordered additive mixtures | `family = poisson("identity"), ordered = TRUE, nonnegative = TRUE` | Localised profiles and channel loadings, here with Poisson errors |

For Poisson and Gamma NMF, $b$ denotes a supplied positive background. The same ordered model can be fitted with several [other noise distributions](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html#ordered-additive-mixtures). The examples also cover binomial trial totals, quasi-likelihoods and nuisance effects.

For an unrestricted factorisation, $k$ is the rank of the fitted signal on the link scale after adjustment for nuisance effects. With nonnegativity or sparsity constraints we count the fitted terms. For instance, the noise-free [Swimmer images](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#binary-images) have ordinary rank 13 but require 16 nonnegative components.

## Installation

The R package is in the `bestrankGMF` subdirectory. Installation from source requires an R toolchain with a C++17 compiler.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrankGMF")
```

## Prediction or support recovery?

A weak component can be detectable even when including it increases prediction error. Here we simulate two components and compare the selected ranks and mean squared errors.

```r
library(bestrankGMF)
set.seed(12)
n <- 100
U <- qr.Q(qr(matrix(rnorm(2*n), n)))
V <- qr.Q(qr(matrix(rnorm(2*n), n)))
M <- U %*% diag(c(35, 14)) %*% t(V)
Y <- M + matrix(rnorm(n*n), n)

pred <- bestrankGMF(Y, dispersion = 1, ic = "prediction")
supp <- bestrankGMF(Y, dispersion = 1, ic = "support", null_draws = 499)

rbind(prediction = c(k = pred$k, MSE = mean((predict(pred) - M)^2)),
      support    = c(k = supp$k, MSE = mean((predict(supp) - M)^2)))
```

| Criterion | Selected rank | Mean squared error |
|---|---:|---:|
| Prediction | 1 | 0.0421 |
| Support, simulated Gaussian threshold | 2 | 0.0543 |

In this realisation the support criterion recovers the true rank. Omitting the second component gives the better estimate of the signal. The [replicated comparison](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#truncated-svd) shows how the result changes with signal strength.

### What changes in sparse PCA?

In the next example only the first 12 variables measure the underlying factor. We leave the scores dense and select the loadings.

```r
set.seed(12)
z <- rnorm(100)
Y <- outer(z, c(rep(2, 12), rep(0, 188))) + matrix(rnorm(20000), 100)
pca <- bestrankGMF(Y, center = TRUE, dispersion = 1)
sp <- bestrankGMF(Y, center = TRUE, sparse = "loadings", dispersion = 1, ic = "prediction")
ss <- bestrankGMF(Y, center = TRUE, sparse = "loadings", dispersion = 1, ic = "support")
c(PCA = pca$k, prediction = sp$k, support = ss$k)
which(rowSums(sp$V != 0) > 0)
which(rowSums(ss$V != 0) > 0)
```

All three fits select one component. Both sparse fits recover the 12 relevant variables and also select variables 39 and 163. Getting the rank right does not ensure exact recovery of the support.

## How is the rank selected?

For each candidate factorisation we add a penalty for each component to the scaled deviance. The penalty depends on the number of active rows and columns, how evenly the Fisher information is distributed over them and the strength of the fitted term. If the support is unknown we also account for the number of possible subsets. The [derivation](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html#comparing-the-criteria) explains how the two criteria differ.

For independent Gaussian errors with a common known variance and unrestricted factors, `prediction` gives the [Gavish–Donoho hard threshold](https://arxiv.org/abs/1305.5870). In this setting `support` controls the probability of overestimating the rank. Setting `null_draws` uses a simulated noise threshold, as in the example. For generalised, sparse or nonnegative fits these are design objectives. The search is local and neither criterion guarantees an optimal fit or exact recovery of every nonzero entry.

Two further criteria are implemented for comparison. `ic = "fgd"` uses the fixed Gavish–Donoho prediction threshold for the specified dimensions and is unavailable for ordered fits. `ic = "chen_li"` uses the [Chen–Li](https://doi.org/10.1093/biomet/asab044) penalty for estimating the number of latent factors. Its extensions to sparse and ordered models are described in the [theory article](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html).

## Ordered additive mixtures

When rows follow a time or spatial sequence, each component may be confined to a short interval. With `ordered = TRUE`, each fitted profile can be nonzero in a window of consecutive rows. Its shape is otherwise unrestricted. The corresponding loadings specify how much each channel contributes. With `scope = "local"` the component penalty depends on the window width and accounts for the choice of location. With `scope = "global"` it uses the full matrix dimensions. Both fits use the same windows.

The identity link keeps contributions additive on the measurement scale. A Poisson model suits counts, a Gaussian model allows for constant measurement variance and a Gamma model allows the standard deviation to increase in proportion to the mean. The [worked example](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html#ordered-additive-mixtures) shows how to specify the background.

### How many peaks are in a chromatogram?

We simulated 16 GC/MS samples with 1,000 compounds. Each occurred in eight samples. The counts below are totals over the 16 separate fits. A match required agreement in both spectrum and elution profile.

![Fitted counts per sample and unmatched peaks for two layouts of the same 8,000 peaks](bestrankGMF/man/figures/chromatography.png)

With evenly spaced reference times, global Chen–Li selected 8,027 peaks and matched 7,995 of the 8,000. With retention times proportional to predicted retention indices, global prediction selected 8,010, of which 7,147 could be matched. The apparent error of ten peaks concealed 863 extra and 853 missed peaks.

The [script](https://github.com/tomwenseleers/bestrankGMF/blob/main/benchmarks/atlas.R) downloads predicted spectra from [GCMS-ID](https://gcms-id.ca/downloads) and verifies the archive. No commercial library is needed. The [benchmark article](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) gives all six comparisons, the individual sample counts and results on Gaussian matrices, sparse PCA, counts, genotypes and binary images.
