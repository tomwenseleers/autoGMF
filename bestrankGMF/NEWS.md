# bestrankGMF 0.2.3

* Replaced the Gaussian-centric `center` terminology with explicit `column_intercept` and `row_intercept` arguments (keeping `center` as a backward-compatible alias so `center = TRUE`, `"rows"`, and `"both"` continue to work identically).
* Preserved row and column names on fitted `U` and `V` factors.
* Added dependency-free compositional data analysis helpers: `clr_loadings()`, `fitted_compositions()`, and `coda_transform()` (`"clr"`, `"ilr"`, `"cac"`, `"alr"`).
* Added `ggplot2`-based `ordplot()`, `plot.bestrankGMF()`, and `autoplot.bestrankGMF()` ordination biplots, score plots, and rank-selection scree diagnostics (with confidence ellipses, convex hulls, spiders, CLR gauge support, and angular-sector `select_loadings = "extremes"`).
* Added a dedicated CoDA & Ordination vignette (`articles/compositional-ordination.Rmd`) and microbiome benchmark suite (`benchmarks/compositional_microbiome.R`).

# bestrankGMF 0.2.2

* Fixed integer overflow in the spectral variance estimate and singular value shrinkage for sparse matrices with more than 2,147,483,647 possible entries.
* Added examples using purified blood cell populations, gene aggregation by Kullback–Leibler divergence and binary Swimmer images.

# bestrankGMF 0.2.1

* Extended ordered fitting to Gaussian, binomial, quasi-binomial, Gamma, inverse Gaussian and fixed-size NB2 additive means. A scalar custom family can use bounded R callbacks.
* Added `gcms_id_spectra()` to retrieve and verify the external GCMS-ID archive and a reproducible 16-sample comparison.
* Made sparse score centring explicit, allowed compensated median shifts, aligned default ceilings with dense projected dimensions, and checked shrinkage eligibility for zero-rank fits.
* Reused the C++ step buffers, resolved floating-point ties in Gaussian screening and added direct tests of observed curvature and feasibility.

# bestrankGMF 0.2.0

* Unified `sparse` specification: accepts `FALSE`/`"none"`, `TRUE`/`"both"`, `"loadings"` (or `c(FALSE, TRUE)` for Sparse PCA with dense centred scores and sparse loadings), and `"scores"` (or `c(TRUE, FALSE)`).
* Extended `center = TRUE` beyond dense Gaussian SVD to signed general and sparse models (e.g., one-line Sparse PCA via `bestrankGMF(Y, sparse = "loadings", center = TRUE)`), with diagonal-screened starting directions for high-dimensional sparse loadings.
* Upgraded C++17 `coordinate_sweep()` kernel with:
  * Exact closed-form 1-D coordinate updates for Gaussian identity (dense, nonnegative, and $\ell_0$-sparse), eliminating backtracking and deviance evaluations.
  * Extended self-bounded log-curvature 1-pass certified Newton descent ($r \le 1.75$) from canonical log-Poisson and logit-Binomial to observed-Hessian log-Negative-Binomial and log-Gamma models.
  * Cache-friendly contiguous column-major memory traversal for score updates.
* Updated documentation, vignettes, and benchmarks to reflect the unified exponential-family matrix factorisation framework, Sparse PCA, and empirical runtime scaling.

# bestrankGMF 0.1.0.9000

* Initial release with automatic rank selection for Gaussian SVD, exponential-family GMF, sparse/nonnegative NMF, and windowed ordered Poisson deconvolution.
