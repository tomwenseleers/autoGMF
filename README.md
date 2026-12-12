# bestrankGMF

How many components should one retain in a matrix factorisation? If the aim is to reconstruct a signal, a weak component can do more harm than good. If the aim is to detect that component, we may still want to keep it.

`bestrankGMF()` fits the mean of a data matrix using a generalised linear model with a low-rank term in the linear predictor. It selects the number of terms by penalised deviance. Scores and loadings can be signed or nonnegative, dense or sparse. Row and column covariates, offsets and binomial trial totals are optional.

[Examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [Derivations and assumptions](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Function reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

## Installation

The package is in the `bestrankGMF` subdirectory of this repository. Installation from source requires an R toolchain with a C++17 compiler.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrankGMF")
```

## An example

The first 12 variables in this example measure one latent variable. The remaining 188 contain only noise. We know the error variance here because we simulated the data.

```r
library(bestrankGMF)
set.seed(12)
z <- rnorm(100)
Y <- outer(z, c(rep(2, 12), rep(0, 188))) + matrix(rnorm(20000), 100)

pca <- bestrankGMF(Y, center = TRUE, dispersion = 1)
spca <- bestrankGMF(Y, center = TRUE, sparse = "loadings", dispersion = 1)
c(PCA = pca$k, sparse_PCA = spca$k)
which(rowSums(spca$V != 0) > 0)
```

In this run each fit selected one component. The sparse fit selected all 12 signal variables together with two noise variables. Recovering the count and recovering the variable set are different objectives.

For the uncentred Gaussian model the default signed, dense fit is a truncated SVD. Centring fits a separate mean for each column. Switching on sparse loadings adds a search over sets of variables. In that case there may be several local solutions.

## Which criterion should I use?

| `ic` | Aim | Interpretation |
|---|---|---|
| `"prediction"` | Reconstruct the mean | Default. On the usual Gaussian SVD path it selects the same terms as the Gavish–Donoho hard threshold. |
| `"support"` | Detect components | Starts from the largest singular value expected under a Gaussian noise model, with an allowance for searching over supports. |
| `"fgd"` | Compare with a fixed prediction penalty | Uses the [Gavish–Donoho](https://arxiv.org/abs/1305.5870) threshold for the specified dimensions without the strength adjustment. Unavailable for ordered fits. |
| `"chen_li"` | Estimate the number of factors | Uses the [Chen–Li](https://doi.org/10.1093/biomet/asab044) joint-likelihood penalty or its sparse or windowed adaptation. |

All four are implemented. The distinction between the last two concerns their statistical aims. For the first two we use Fisher information to adapt the penalties to the fitted components. The Gaussian overestimation bound for `support` assumes independent errors of known variance and a fixed design. It does not imply a specified probability of finding every nonzero loading. In other families and in constrained fits the calibration is approximate.

## Other models

| Data or model | Additional arguments to `bestrankGMF()` |
|---|---|
| Cell counts with a log library-size offset | `family = gmf_nb(), offset = O, X = X` |
| Genotype proportions with two trials | `family = binomial(), trials = 2` |
| Nonnegative additive count data | `family = poisson("identity"), nonnegative = TRUE` |
| Positive measurements with constant coefficient of variation | `family = Gamma("identity"), nonnegative = TRUE, offset = b` |
| Binary images with nonnegative parts | `family = binomial(), nonnegative = TRUE, sparse = "both"` |
| Localised multichannel signals | `ordered = TRUE, nonnegative = TRUE` with an identity link |

An identity link models a sum of contributions to the mean. With a log or logit link the contributions add on the log or log-odds scale. For a nonnegative factorisation the number of terms can exceed the ordinary rank. See the [examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) for quasi-likelihoods, trial weights, nuisance designs and how to assess component deletions on independent data.

## How many peaks are in a chromatogram?

We simulated 16 GC/MS samples with 1,000 compounds. Each occurred in eight samples. The counts below are totals over the 16 separate fits. A match required agreement in both spectrum and elution profile.

![Fitted counts per sample and unmatched peaks for two layouts of the same 8,000 peaks](bestrankGMF/man/figures/chromatography.png)

With evenly spaced reference times, global Chen–Li selected 8,027 peaks and matched 7,995 of the 8,000. With retention times proportional to predicted retention indices, global prediction selected 8,010, of which 7,147 could be matched. The apparent error of ten peaks concealed 863 extra and 853 missed peaks.

The [script](https://github.com/tomwenseleers/bestrankGMF/blob/main/benchmarks/atlas.R) downloads predicted spectra from [GCMS-ID](https://gcms-id.ca/downloads) and verifies the archive. No commercial library is needed. The [benchmark article](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) gives all six comparisons, the individual sample counts and results on Gaussian matrices, sparse PCA, counts, genotypes and binary images.
