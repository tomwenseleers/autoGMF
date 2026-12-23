# autoGMF

**Generalised matrix factorisation with automatic rank selection**

[Examples](https://tomwenseleers.github.io/autoGMF/articles/examples.html) · [Inference](https://tomwenseleers.github.io/autoGMF/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGMF/reference/index.html) · [Paper](https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/autoGMF.pdf) · [Source](https://github.com/tomwenseleers/autoGMF/tree/main/autoGMF-paper/source)

How many expression patterns do you need to reconstruct an assay? `gmf()` fits a matrix with a small number of components. A component pairs a row score with a column loading. You can model counts, binary observations and continuous measurements, adjust for known covariates or offsets, and restrict one or both factors to be sparse or nonnegative.

* Start with a signed Gaussian fit for principal components. Use `center = TRUE` to remove column means and `scale = TRUE` for correlation PCA.
* For counts, use `poisson()` or `gmf_nb()` with a log exposure when appropriate. For binary observations, use `binomial()`. Choose the distribution and link together.
* Use `sparse = "loadings"` for selected variables, `nonnegative = TRUE` for additive parts, or `ordered = TRUE` for localised mixtures on an ordered grid.

## Installation

The source package requires R 4.1 or later and a C++17 toolchain.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGMF", subdir = "autoGMF")
```

Users of `bestrankGMF` can switch to `library(autoGMF)` and `gmf()`. The old fitting function is retained as an alias. Refit previously serialised models to obtain current metadata and validation behaviour.

## A reproducible example

```r
library(autoGMF)
set.seed(329)
signal <- outer(rnorm(50), rnorm(15))
train <- signal + rnorm(length(signal))
test <- signal + rnorm(length(signal))
fit <- gmf(train, dispersion = 1, ic = "prediction")
fit$k
mean((predict(fit) - test)^2)
validate_terms(fit, test, control = "FWER")
validate_rank(test, predict(fit), 0:2, dispersion = 1)
```

The `prediction` criterion targets reconstruction. The `support` criterion targets detection of components and active entries. A selected rank is conditional on the model, noise calibration, criterion and search limit. It can change when the scientific question changes.

## Cancer cell line expression and held-out gene predictions

The NCI expression panel illustrates why the outcome matters. On 59 labelled profiles and 6,830 genes the two criteria retained 12 and 23 directions. When half the genes of a new cell line were hidden, the prediction and support rules reduced squared error by 24.2% and 28.6% relative to training means. Keeping all available training directions gave 32.1%. These are repeated split results for a particular prediction task. They do not measure recovery of a known biological rank.

![Cancer cell line expression and held-out gene predictions](autoGMF/man/figures/cancer-lines.png)

[Reproduce the analysis](https://github.com/tomwenseleers/autoGMF/blob/main/benchmarks/cancer_lines.R) · [Download the vector figure](https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/source/figures/cancer-lines.pdf) · [Browse the benchmark tables](https://github.com/tomwenseleers/autoGMF/tree/main/benchmarks/results)

## What can be tested?

`validate_terms()` compares the frozen prediction with a deletion on independent observations. `validate_rank()` tests Gaussian rank caps while allowing the directions to vary. An independent replicate must cover the same matrix or tensor positions. Set `control = "FWER"` to bound the probability of any false rejection or `control = "FDR"` to control the expected false discovery proportion. Choose the rule, weights and split in advance.

A positive `gain` favours retention. `confirmed` reports the decision for the stated null. Unknown nuisance parameters require a valid profile or likelihood upper bound. See the [inference guide](https://tomwenseleers.github.io/autoGMF/articles/validation.html) for the assumptions, including the limits of independent-cell likelihoods in biological data.

## Related models

[autoGMF](https://tomwenseleers.github.io/autoGMF/) fits matrices, [autoGTF](https://tomwenseleers.github.io/autoGTF/) fits tensors, and [autoGRRR](https://tomwenseleers.github.io/autoGRRR/) relates multivariate responses to predictors. Qualify shared function names with the package namespace if several packages are attached.

## Citation

Use `citation("autoGMF")` in R for the package citation. The [manuscript and source files](https://github.com/tomwenseleers/autoGMF/tree/main/autoGMF-paper) describe the method, assumptions and case studies.

## Acknowledgements

OpenAI Codex and Gemini assisted with code development and drafting the documentation. The author is responsible for the scientific claims and implementation.
