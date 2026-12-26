# autoGMF 0.3.0

* Added **Per-Mode Shape Constraints (`shape = c("none", "unimodal", "logconcave")`)**:
  * Supports arbitrary per-mode combinations of unconstrained (`"none"`), exact $O(n)$ Stout prefix/suffix PAVA unimodal (`"unimodal"`), and exact $O(q)$ primal-dual active-set tridiagonal $\mathrm{LDL}^\top$ discrete log-concave / concave (`"logconcave"`) factors on both general cyclic EDF/NMF/GLRM fits and `ordered = TRUE` additive mixtures (including missing entries `NA`).
  * Automatically matches link geometry: enforces signed discrete concavity on log-link natural parameters ($\Delta^2 u \le 0$) and contiguous nonnegative discrete log-concavity ($\Delta^2 \log u \le 0$) on identity-link / nonnegative profiles, with exact deviance-safeguarded backtracking and full compatibility with split-sample universal inference (`validate_terms()`).
* Added **Generalised Low-Rank Model (GLRM) & Cross-Suite Harmonisation Extensions**:
  * Harmonised noise families via exact EM and CRT-Poisson Majorisation–Minimisation: Zero-Inflated Poisson (`gmf_zip()`), Zero-Inflated Negative Binomial (`gmf_zinb()` with EM $\theta$ profiling for scRNA-seq dropout), Overdispersed Dirichlet–Multinomial (`gmf_dm()`, zero pseudocounts), outlier-robust Student-$t$ (`gmf_student_t()`), left-censored Tobit (`gmf_tobit()`), and cumulative-logit ordinal (`gmf_ordinal()`).
  * Mixed-type data table factorisation (`family = list(...)` or direct `data.frame` input combining Gaussian, Poisson, binomial, ordinal, Student-$t$, and Tobit columns with native `NA`s), arbitrary entrywise precision `weights`, Simplex/Topic NMF (`simplex = TRUE`), and Archetypal Analysis (`archetypal = TRUE`).
  * Single-matrix confirmatory inference: `confirm_thinning()` (exact Poisson binomial count thinning) and `gmf_fission()` (exact Gaussian data fission) paired with `validate_terms()`.
* Added native matrix completion (`NA` support) across all factorisation families: **Stagewise Regularised EM-SVD** (screening rank increments on observed-only residuals with Gavish–Donoho optimal shrinkage) for incomplete dense signed Gaussian matrices, plus masked Fisher-weighted cyclic scoring for exponential-family GMF, Bregman NMF, sparse PCA, `scale = TRUE`, and ordered models.
* Added multi-omics completion (`breast.TCGA`, `nutrimouse`), diploid SNP genotype imputation (`binomial("logit"), trials = 2`), and naturally incomplete evolutionary comparative trait benchmarks (`ape::carnivora` + Revell phylogenetic GLS PCA).
* Rewrote the accompanying manuscript in JMLR format unifying classical, sparse, nonnegative, compositional, ordered, and missing-data matrix factorisations with a general product-of-simplices theorem and cross-disciplinary Rosetta Stone.
* Sparse validation now preserves contributions that the remaining directions cannot change. This can retain power under separation or a singular nuisance design. The `method` column identifies partial saturation.
* Count likelihood bounds now allow for rounding in the score near separation. A binomial group without a finite fitted logit can use the conservative saturated bound even when the computed score rounds to zero.
* `null = "subspace"` allows free amplitudes and nuisance covariates in log-Poisson, logit-binomial and log-negative-binomial deletion tests. `method` reports a conservative fallback if the likelihood cannot be certified. Response standardisation now allows a separate Gaussian validation variance per column.
* Added a molecular profile benchmark, entry masking examples and an independent Gaussian rank experiment. The paper separates prediction, support selection and tests of specified nulls.
* Renamed `bestrankGMF` to `autoGMF`. Use `gmf()` to fit a model. The previous fitter name has been removed.
* Use `validate_terms()` on independent observations with `control = "FWER"` for weighted Bonferroni or `control = "FDR"` for weighted e-BH. Signed deletion gains accompany likelihood-ratio evidence. Composite nulls use a likelihood supremum or an upper bound. Quasi-likelihood fits provide descriptive results.
* Added `validate_rank()` for Gaussian rank caps with optional regression and nuisance designs. See the validation vignette for assumptions.
* Deletion tests now support independent missing-cell masks and replacement offsets. The signed gain and simple log ratio retain their original meaning.
* Added a reproducible case study and a vector figure on the package site.

# autoGMF 0.2.3

* Replaced the Gaussian-centric `center` terminology with explicit `column_intercept` and `row_intercept` arguments (keeping `center` as a backward-compatible alias so `center = TRUE`, `"rows"`, and `"both"` continue to work identically).
* Preserved row and column names on fitted `U` and `V` factors.
* Added dependency-free compositional data analysis helpers: `clr_loadings()`, `fitted_compositions()`, and `coda_transform()` (`"clr"`, `"ilr"`, `"cac"`, `"alr"`).
* Added `ggplot2`-based `ordplot()`, `plot.autoGMF()`, and `autoplot.autoGMF()` ordination biplots, score plots, and rank-selection scree diagnostics (with confidence ellipses, convex hulls, spiders, CLR gauge support, and angular-sector `select_loadings = "extremes"`).
* Added a dedicated CoDA & Ordination vignette (`articles/compositional-ordination.Rmd`) and microbiome benchmark suite (`benchmarks/compositional_microbiome.R`).

# autoGMF 0.2.2

* Fixed integer overflow in the spectral variance estimate and singular value shrinkage for sparse matrices with more than 2,147,483,647 possible entries.
* Added examples using purified blood cell populations, gene aggregation by Kullback–Leibler divergence and binary Swimmer images.

# autoGMF 0.2.1

* Extended ordered fitting to Gaussian, binomial, quasi-binomial, Gamma, inverse Gaussian and fixed-size NB2 additive means. A scalar custom family can use bounded R callbacks.
* Added `gcms_id_spectra()` to retrieve and verify the external GCMS-ID archive and a reproducible 16-sample comparison.
* Made sparse score centring explicit, allowed compensated median shifts, aligned default ceilings with dense projected dimensions, and checked shrinkage eligibility for zero-rank fits.
* Reused the C++ step buffers, resolved floating-point ties in Gaussian screening and added direct tests of observed curvature and feasibility.

# autoGMF 0.2.0

* Unified `sparse` specification: accepts `FALSE`/`"none"`, `TRUE`/`"both"`, `"loadings"` (or `c(FALSE, TRUE)` for Sparse PCA with dense centred scores and sparse loadings), and `"scores"` (or `c(TRUE, FALSE)`).
* Extended `center = TRUE` beyond dense Gaussian SVD to signed general and sparse models (e.g., one-line Sparse PCA via `gmf(Y, sparse = "loadings", center = TRUE)`), with diagonal-screened starting directions for high-dimensional sparse loadings.
* Upgraded C++17 `coordinate_sweep()` kernel with:
  * Exact closed-form 1-D coordinate updates for Gaussian identity (dense, nonnegative, and $\ell_0$-sparse), eliminating backtracking and deviance evaluations.
  * Extended self-bounded log-curvature 1-pass certified Newton descent ($r \le 1.75$) from canonical log-Poisson and logit-Binomial to observed-Hessian log-Negative-Binomial and log-Gamma models.
  * Cache-friendly contiguous column-major memory traversal for score updates.
* Updated documentation, vignettes, and benchmarks to reflect the unified exponential-family matrix factorisation framework, Sparse PCA, and empirical runtime scaling.

# autoGMF 0.1.0.9000

* Initial release with automatic rank selection for Gaussian SVD, exponential-family GMF, sparse/nonnegative NMF, and windowed ordered Poisson deconvolution.
