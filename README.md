# bestrankGMF

**Unified Generalised Exponential-Family Matrix Factorisation with Automatic Best Rank Recovery**

[Examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html) · [CoDA & Ordination](https://tomwenseleers.github.io/bestrankGMF/articles/compositional-ordination.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGMF/reference/index.html)

---

`bestrankGMF` unifies classical and generalised matrix factorisations under a single penalised-deviance framework, selecting the optimal rank (or number of active components) automatically in one adaptive pass. The same function covers (1) truncated SVD and classical PCA (covariance, correlation, row-centred, and double-centred / AMMI), (2) sparse PCA and biclustering, (3) exponential-family PCA (EPCA / GLM-PCA), fixed-effects latent factor models, and covariate-adjusted or sparse GMF, (4) dense and sparse NMF across Bregman divergences, and (5) multi-family ordered additive mixtures.

Instead of $V$-fold cross-validation loops over candidate ranks $k = 1, \dots, K_{\max}$, multi-start cophenetic rank surveys, regularisation-path $\lambda$-grids, or cubic $O(k^3)$ IRLS solves, `bestrankGMF` combines:

1. **Separate criteria for prediction and detection**: `ic = "prediction"` targets mean-matrix reconstruction error (matching Gavish–Donoho hard thresholding exactly on Gaussian SVD), while `ic = "support"` targets component detection and sparse support recovery (with exact finite-sample bidiagonal Wishart calibration and Kraft support coding).
2. **Signal-weighted effective dimensions**: $\omega(S) = (1 - E_0/S)_+$ adjusts component penalties for uneven Fisher information across rows and columns above the noise edge $E_0$, avoiding overfitting under pure noise.
3. **Fast linear-in-rank C++17 computation with OpenMP**: matrix-free adaptive doubling Krylov partial SVD (`RSpectra`) on sparse inputs—supporting column intercepts (`column_intercept = TRUE`, alias `center = TRUE`), correlation PCA (`scale = TRUE`), row intercepts (`row_intercept = TRUE`), and `X`/`Z` design projections **without densifying**—paired with OpenMP-parallelised (`ncores` argument, default half of detected CPU cores) provably monotone one-step Newton/Fisher cyclic updates costing $O(np(k+q+r))$ per sweep on the general path, parallelised windowed updates on ordered 1-D grids, and `ggplot2`-based `ordplot()` / `plot()` ordination biplots.

---

## One Objective, Broad Families of Matrix Factorisations

For an $n \times p$ data matrix $Y$ from any exponential dispersion family or quasi-likelihood with smooth inverse link $h = g^{-1}$, fixed offset $O$, and optional row/column covariates $X \in \mathbb{R}^{n\times q}$ and $Z \in \mathbb{R}^{p\times r}$, `bestrankGMF()` models

$$\mu = h(\eta), \qquad \eta = O + c_0 \mathbf{1}_n \mathbf{1}_p^\top + X A^\top + B Z^\top + \sum_{d=1}^{k} u_d v_d^\top$$

and chooses the active component set $\mathcal{F}$ by minimising the scaled unit deviance (twice the weighted Bregman divergence) plus component-wise Fisher-information penalties:

$$Q_\bullet(\mathcal{F}) = \frac{D(Y, \widehat{\mu})}{\phi} + \sum_{d \in \mathcal{F}} C_\bullet(S_d, a_d, b_d, L_d), \qquad \bullet \in \{\mathrm{P}, \mathrm{S}\}.$$

Rather than being separate algorithms, five broad families of classical and modern matrix factorisations arise directly from the choice of noise distribution, link, centring/scaling, and constraints:

| Factorisation Family (Literature Names) | Representative Special Cases | Key `bestrankGMF(Y, ...)` Arguments | Solver & Rank Selection |
|---|---|---|---|
| **Truncated SVD & Classical PCA** | Truncated SVD, Covariance PCA, Correlation PCA, Row-Centred PCA, Double-Centred PCA / AMMI | `family = gaussian()` with `column_intercept` / `row_intercept` (or alias `center = TRUE \| "rows" \| "both"`); add `scale = TRUE` for correlation PCA | Adaptive doubling Krylov partial SVD (`RSpectra`), **matrix-free on sparse `dgCMatrix`** |
| **Sparse SVD, Sparse PCA & Biclustering** | Sparse PCA (covariance or correlation), Sparse-Score PCA, Sparse SVD / Biclustering | `family = gaussian()` with `sparse = "loadings"`, `"scores"`, or `"both"`; optional `column_intercept`, `row_intercept`, `scale = TRUE` | Exact $\ell_0$ Kraft-coded OpenMP C++17 cyclic + screening |
| **Exponential-Family PCA (EPCA / GLM-PCA), Compositional GLM-PCA & Sparse GMF** | Poisson PCA, **Exact Multinomial / Overdispersed Compositional GLM-PCA** (zero pseudocounts), Bernoulli / Logistic / Binomial PCA & MIRT, NB2 GLM-PCA (`gmf_nb()`), Gamma & Inverse-Gaussian PCA, Covariate-adjusted & Sparse GMF | Any EDF/quasi `family` + link; `row_intercept = TRUE, column_intercept = TRUE` for exact scale-invariant compositional ordination; covariates `X, Z`, `offset`, `trials`, `sparse` | OpenMP C++17 1-D Newton/Fisher ($O(npk)$), 1-step monotone descent |
| **Nonnegative & Sparse NMF Across Bregman Divergences** | Euclidean / Frobenius NMF (`gaussian()`), Generalised KL / I-divergence NMF (`poisson("identity")`), Itakura–Saito NMF (`Gamma("identity")`), Negative-Binomial NMF (`gmf_nb(link = "identity")`), Logistic / Binary NMF (`binomial("logit")`), plus Sparse NMF for every noise family | `nonnegative = TRUE` with chosen `family` & link (plus `offset = b` for additive Poisson/Gamma/NB2); optional `sparse = "loadings"\|"scores"\|"both"` | Exact closed-form HALS (Gaussian) or projected 1-D Fisher/Newton OpenMP C++17 cyclic |
| **Ordered / Localised Additive Mixtures** | Windowed spectral & chromatographic deconvolution ($K > p$) with shape-free profiles across 8 native variance families (Gaussian, Poisson, quasi-Poisson, NB2, Gamma, inverse Gaussian, binomial, quasi-binomial) | `ordered = TRUE, nonnegative = TRUE` on identity link, `scope = "local"\|"global"`, `radius` | OpenMP windowed 1-D Newton/Fisher updates + overlapping merges |

> **Notes on intercepts, CoDA & ordination scope:**
> - **Row & column intercepts (and Gaussian `center` alias):** `column_intercept = TRUE` (alias `center = TRUE`) fits one intercept per column ($\mathbf{1}_n \alpha^\top$); `row_intercept = TRUE` (alias `center = "rows"`) fits one intercept per row ($\beta \mathbf{1}_p^\top$); setting both to `TRUE` (alias `center = "both"`) yields double-centred PCA / AMMI under `gaussian()`, **exact Multinomial / Compositional GLM-PCA without pseudocounts** under `poisson("log")` or `gmf_nb(link = "log")` (via Baker's Poisson–Multinomial equivalence), and exact dilution-invariant compositional ordination under `Gamma("log")`. Extract exact zero-sum log-ratio loadings with `clr_loadings(fit)`, simplex compositions with `fitted_compositions(fit)`, and `ggplot2` biplots with `ordplot(fit)`.
> - **Additive vs. link-scale NMF:** Additive Poisson and Gamma NMF use the **identity** link over a positive background `offset = b` (using `Gamma("log")` instead factorises $\log \mu$). Under nonnegativity or sparsity, $k$ counts the active components, which can exceed the algebraic matrix rank (e.g., noiseless Swimmer has $\mathrm{rank} = 13$ but $\mathrm{rank}_+ = 16$).
> - **Ordination ecosystem coverage:** Together with [`bestrankGRDA`](https://tomwenseleers.github.io/bestrankGRDA/) (RDA, compositional/multinomial GRDA, Fisher & logistic discriminant analysis, db-RDA) and [`L0glm`](https://tomwenseleers.github.io/L0glm/), the suite directly covers PCA, RDA, LDA, and exact likelihood replacements for CA/RA, CCA, binary MCA, and pseudocount CLR/ILR/CAC count ordination (see the full PC-ORD & `ggord` mapping in [CoDA & Ordination](https://tomwenseleers.github.io/bestrankGMF/articles/compositional-ordination.html)). Distance-only or heuristic methods (NMDS, Bray–Curtis polar, DCA, FSO, Jombart Moran-`ppca`, `dpcoa`) and random-effects marginal GLLVMs lie outside scope.

---

## Selected Results Across Six Application Domains

### 1. Truncated SVD and High-Dimensional Sparse PCA

![Truncated SVD and high-dimensional Sparse PCA phase transitions](bestrankGMF/man/figures/signal.png)

- **Prediction vs. detection in Gaussian SVD (1,680 matrices)**: At signal $c = 2.4$, 199-draw bidiagonal Wishart detection (`ic = "support"`, $\alpha = 0.05$) recovers the exact rank in **201/240** cases (vs. `11` analytic support, `5` Chen–Li, `0` prediction/GD) with null false positives at `15/240` (`6.25%`). At the same signal level, `ic = "prediction"` gives the lowest Frobenius loss (**2.90** vs. `4.35` Wishart and `4.48` oracle true-rank SVD), showing that dropping weakly aligned spikes lowers estimation error.
- **High-dimensional Sparse PCA**: On $96 \times 960$ sparse spiked covariance matrices (36 active loadings), Kraft-coded `sparse = "loadings"` recovers `15/20` exact rank at $c = 1.3$ (above centred $c_{\mathrm{BBP}} = 1.005$, well below dense $c_{\mathrm{GD}} = 4.229$) and `20/20` at $c \ge 1.8$, cutting Frobenius loss by **6.6×–12.5×** at $c = 2.4$ (`0.314` vs. `2.073` dense GD and `3.921` Wishart). At $p = 7{,}680$, Sparse PCA (`prediction`) recovers components strictly below the dense BBP edge ($c = 0.8 < 1$), achieving **20/20 exact rank** (dense Wishart & GD: `0/20`), `0.988` variable $F_1$, `0.982` mean loading cosine, and `50/60` exact individual supports ([Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#sparse-pca)).

### 2. Single-Threaded Runtime Scaling

![Single-threaded empirical runtime scaling across SVD, GMF, NMF, and Sparse PCA](bestrankGMF/man/figures/scaling.png)

Median single-threaded post-warmup runtimes (R 4.5.0, 1 BLAS/OpenMP thread; [raw timings](https://github.com/tomwenseleers/bestrankGMF/blob/main/benchmarks/results/scaling_repeat.csv)):

- **Truncated SVD**: `1.16 s` vs. `12.09 s` for full SVD + GD on $3{,}000 \times 3{,}000$ (**10.5× faster**, exact $k = 5$); **94 ms** on an $8{,}000 \times 8{,}000$ (`0.5%` nonzero, 64M-entry) sparse matrix (exact $k = 5$).
- **Poisson GMF with $X, Z$ covariates**: `2.09 s` (exact $k = 3$) vs. `23.21 s` for 3-fold `sgdGMF` CV (`k = 4`, **11.1× faster**) and `2.34 s` for `sgdGMF` Onatski+AIRWLS at $400 \times 300$.
- **Euclidean & Poisson-KL NMF**: `0.163 s` (exact $k = 4$) vs. `0.620 s` for `RcppML` 3-rep CV (**3.8×**), `6.34 s` for `NNLM` 3-fold CV (**39×**), and `24.64 s` for `NMF` Lee rank surveys (**151×**, `k = 2`) at $240 \times 180$; Poisson-KL NMF selects exact $k = 4$ across all four sizes in `0.44–12.3 s` (**2.8×–10.8×** faster than `NNLM` MKL CV).
- **Matrix-free sparse PCA & correlation PCA (zero densification)**: On a $2{,}500 \times 2{,}500$ sparse matrix (`0.73 MB` vs. `47.7 MB` dense), matrix-free `center = TRUE, scale = TRUE` recovers exact $k = 5$ in **`23 ms`** vs. `2.65 s` for dense `scale()` + full SVD (**114× faster**). On a $94{,}655 \times 32{,}738$ sparse matrix (`18.2 MB` sparse vs. **`23.6 GB`** if densified), matrix-free centred PCA finishes in **`0.49 s`** and correlation PCA in **`2.07 s`** (`k = 5`). Across 40 heterogeneous-scale replicates (10 noise columns with $20\times$ larger SD), correlation PCA (`scale = TRUE`) recovers **40/40** exact rank vs. **0/40** for unscaled covariance PCA.
- **OpenMP multithreading (`ncores`)**: Compiled C++17 updates scale deterministically across CPU cores (default `ncores = max(1L, round(parallel::detectCores() / 2))`; `8` cores on a 16-core machine) with bit-for-bit identical ranks: on `8` cores vs. `1` core, **Itakura–Saito (Gamma) NMF** speeds up **3.9×** (`21.2 s` → **`5.48 s`** at $600 \times 450$), **Poisson-KL NMF** speeds up **3.7–3.8×** (`19.2 s` → **`5.23 s`**), **10,000-cell NB2-NMF** speeds up **3.3×** (`15.1 s` → **`4.62 s`**), and **Poisson GMF** speeds up **2.7–2.8×** (`2.08 s` → **`0.78 s`** at $400 \times 300$, **30×** faster than 3-fold `sgdGMF` CV).
- **High-dimensional Sparse PCA**: linear $O(np)$ scaling from **34 ms** ($p = 100$) to **275 ms** ($p = 2{,}000$).

### 3. Parts-Based Binary NMF: Swimmer Denoising and Limb Recovery

![Noisy binary Swimmer images, their reconstructions and the 16 fitted limb masks](bestrankGMF/man/figures/swimmer.png)

The noiseless $256 \times 1{,}024$ Swimmer image bank has ordinary rank `13` and nonnegative rank `16`. Under independent `1%` bit flips, sparse nonnegative logit-binomial `bestrankGMF()` recovered all **16/16** limb masks without supervision and corrected **all 2,682 flipped pixels with 0 errors across all 256 images** in two of four replicates (and maintained exact `16/16` limb recovery, Jaccard `1.000`, up to `10%` flip noise; [Binary Images](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#binary-images)).

### 4. Scaling to 94,655 Human Blood Cells (32,738 Genes, 163.4M Molecules)

![Nearest neighbours from the same blood population using all genes and using 11 negative-binomial NMF scores](bestrankGMF/man/figures/metagenes.png)

On the full 10-population human PBMC single-cell RNA-seq atlas ([Zheng et al., 2017](https://doi.org/10.1038/ncomms14049); `60,001,026` nonzeros), direct sparse SVD across all 32,738 genes takes `29.6 s`. Grouping genes into 64 KL-Bregman metagenes on a label-free pilot takes `3.57 s` (preserving every cell's exact UMI total and additive structure while shrinking `723 MB` sparse counts to `48.5 MB` dense), allowing NB2-NMF across **all 94,655 cells** to finish in **6.5 minutes** (`11` components; `9–10` in three converged pilots). Across balanced 400-cell evaluations, 10-nearest-neighbour same-population purity rises from **46.4%** (all 32,738 genes; `25.9%` among T cells) to **70.3%** after metagene grouping and **70.8%** in the 11 NB2-NMF dimensions (`54.7%` among T cells; [Single-Cell Analysis](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#scaling-to-94655-human-blood-cells)).

### 5. Reproducible GC/MS Deconvolution (16 Separate ~500-Peak Chromatograms)

![Fitted counts per sample and unmatched peaks for two layouts of the same 8,000 peaks](bestrankGMF/man/figures/chromatography.png)

Across 16 separate replicate GC/MS chromatograms ($10{,}000 \text{ scans} \times 550 \text{ mass channels}$ each, containing `479–517` peaks per sample drawn from 1,000 compounds in the public [GCMS-ID Natural Products Atlas](https://gcms-id.ca/downloads), `8,000` peak occurrences total across the 16 individual runs), identity-link Poisson `bestrankGMF(ordered = TRUE)`—fitted **sample by sample** with no peak-shape assumptions (`5.0 s` per chromatogram on 8 cores)—matched **7,995 / 8,000** peaks ($F_1 = 0.9977$, `MAE = 1.69` peaks/sample) under global Chen–Li on evenly spaced times. Under crowded retention-index co-elution, global prediction fitted `8,010` peaks with `7,147` one-to-one spectral+elution matches ($F_1 = 0.8928$, `13.7 s` per chromatogram on 8 cores), showing why joint spectral and profile matching is needed alongside peak counts ([GC/MS Benchmark](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html#reproducible-gcms-deconvolution)).

### 6. Pseudocount-Free Compositional Microbiome Ordination & `ordplot()`

![Overdispersed compositional microbiome benchmark](bestrankGMF/man/figures/coda_benchmark.png)

- **Controlled overdispersed CoDA simulation ($120 \times 250$, 63.8% zeros, 20× depth variation, true $k_0 = 3$, 10 reps)**: `bestrankGMF(Y, gmf_nb(link = "log"), row_intercept = TRUE, column_intercept = TRUE)` achieves **90% exact rank recovery** (median $\hat{k} = 3$), highest latent CLR subspace recovery (**$R^2 = 0.976$**), and minimal sequencing-depth leakage (**$R^2 = 0.057$**), whereas CLR-PCA ($\delta = 1, 0.01$), ILR-PCA ($\delta = 0.5$), and Centered Arcsine Contrast PCA (CAC-PCA; Zhang et al., 2024) all get **0% exact rank** ($\hat{k} = 4\text{--}12$), lower subspace $R^2$ (`0.857–0.924`), and up to **2.2×** more depth confounding (`0.122`).
- **Real 16S human microbiomes (zero pseudocounts)**: On HMP `diverse.16S` ($162 \times 1{,}554$, 85.5% zeros), NB2 Compositional GMF achieves **98.8% body-site 5-NN separation** with lower depth confounding (`0.184`) than CAC-PCA (`0.210`), Bray–Curtis PCoA (`0.230`), and NMDS (`0.250`); on `Koren.16S` ($43 \times 712$, 83.3% zeros), it hits **100.0% separation** at the most parsimonious rank ($k = 4$) in `1.0 s` while cutting depth confounding from `0.577` (CLR $\delta = 1$) to `0.382` ([CoDA & Ordination](https://tomwenseleers.github.io/bestrankGMF/articles/compositional-ordination.html)).

![HMP 16S NB2 Compositional GMF ordplot biplot](bestrankGMF/man/figures/hmp_nb2_ordplot.png)

---

## Information Criteria

| Criterion (`ic = ...`) | Goal | Theoretical Guarantee | Practical Role |
|---|---|---|---|
| `"prediction"` (default) | Minimise mean-matrix Bregman / Frobenius error | Exact equivalence to **Gavish–Donoho** hard thresholding ($\lambda_{\mathrm{GD}}$) on white Gaussian SVD | Best mean reconstruction; combine with `predict(fit, shrink = TRUE)` on signed dense fits |
| `"support"` | Detect true components & active supports | Finite-sample $\mathbb{P}(\hat{k} > k_0) \le \alpha$ on Gaussian SVD (analytic or bidiagonal Wishart via `null_draws`) | Higher power on weak components (`8/12` vs `0/12` on weak NB2 scRNA, `10/12` vs `2/12` on genotypes) |
| `"fgd"` | Constant Gavish–Donoho penalty | Matches `"prediction"` on white Gaussian SVD; equivalent to He & Gu column-$\ell_{2,0}$ NMF at $\lambda = \phi\lambda_{\mathrm{GD}}/4$ | Fixed-threshold baseline (not available for `ordered = TRUE`) |
| `"chen_li"` | Joint-likelihood factor count | Chen & Li $\max(m,l)\log(\min(m,l))$ penalty (+ Kraft support code $2L$ on sparse/ordered models) | Conservative high-signal factor-count reference |

> **Scope**: Exact finite-sample error-rate guarantees hold for white Gaussian SVD (known $\sigma^2$, fixed designs), single-search non-Gaussian scan envelopes, and split-sample conditional deletion tests (`validate_terms()`). For general non-Gaussian, sparse, nonnegative, and ordered fits, the criteria act as calibrated design objectives optimised by local C++17 cyclic search; neither guarantees a global optimum or exact recovery of every individual nonzero entry. See [Theory & Complexity](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html).

---

## Installation

The R package lives in the `bestrankGMF` subdirectory and requires a C++17 toolchain:

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGMF", subdir = "bestrankGMF")
```

---

## Quick-Start Examples

### Truncated SVD & PCA (Prediction vs. Wishart Support Calibration)

```r
library(bestrankGMF)
set.seed(12)
n <- 100
U <- qr.Q(qr(matrix(rnorm(2 * n), n)))
V <- qr.Q(qr(matrix(rnorm(2 * n), n)))
M <- U %*% diag(c(35, 14)) %*% t(V)
Y <- M + matrix(rnorm(n * n), n)

# 1. Prediction-optimal truncated SVD (exact Gavish–Donoho) + optimal shrinkage
pred <- bestrankGMF(Y, dispersion = 1, ic = "prediction")
mse_raw    <- mean((predict(pred) - M)^2)
mse_shrunk <- mean((predict(pred, shrink = TRUE) - M)^2)

# 2. Exact finite-sample Wishart support detection (499 bidiagonal draws)
supp <- bestrankGMF(Y, dispersion = 1, ic = "support", null_draws = 499)

# 3. Correlation PCA (standardised variables; matrix-free on sparse dgCMatrix)
cor_pca <- bestrankGMF(Y, center = TRUE, scale = TRUE)

c(pred_k = pred$k, supp_k = supp$k, cor_k = cor_pca$k,
  mse_raw = mse_raw, mse_shrunk = mse_shrunk)
```

### High-Dimensional Sparse PCA

```r
set.seed(12)
z <- rnorm(100)
Y <- outer(z, c(rep(2, 12), rep(0, 188))) + matrix(rnorm(20000), 100)

sp <- bestrankGMF(Y, center = TRUE, sparse = "loadings", dispersion = 1, ic = "prediction")
sp$k
which(rowSums(sp$V != 0) > 0)
```

### Exponential-Family GMF (Negative-Binomial Counts with Offset & Covariates)

```r
# counts: cells x genes UMI matrix; batch: cell batch vector
L <- rowSums(counts)
O <- matrix(log(L), nrow(counts), ncol(counts))
X <- model.matrix(~ batch)

fit_nb <- bestrankGMF(counts, family = gmf_nb(link = "log"), X = X, offset = O)
mu_hat <- predict(fit_nb, shrink = TRUE)   # separable-metric spectral shrinkage
```

### NMF Across Bregman Divergences (Euclidean, KL, Itakura–Saito, Binary)

```r
# Euclidean NMF (squared Frobenius error)
nmf_euc <- bestrankGMF(Y_pos, family = gaussian(), nonnegative = TRUE)

# Kullback–Leibler / I-divergence NMF over positive background b
nmf_kl  <- bestrankGMF(Y_cnt, family = poisson("identity"), nonnegative = TRUE, offset = b)

# Itakura–Saito NMF (additive Gamma variance V(mu) = mu^2)
nmf_is  <- bestrankGMF(Y_pos, family = Gamma("identity"), nonnegative = TRUE, offset = b)

# Parts-based sparse binary logistic NMF
nmf_bin <- bestrankGMF(Y_01,  family = binomial("logit"), nonnegative = TRUE, sparse = "both")
```

### Multi-Family Ordered Additive Mixtures (e.g. Chromatography / Spectroscopy)

```r
# 1-D ordered additive mixture (8 native exponential families supported on identity link)
fit_ord <- bestrankGMF(
  Y_chrom,
  family = poisson("identity"),
  nonnegative = TRUE,
  ordered = TRUE,
  scope = "global",
  radius = 40L,
  max_rank = 1500L
)
```

---

## Reproducibility

All benchmark tables and figures can be reproduced from the scripts in [`benchmarks/`](https://github.com/tomwenseleers/bestrankGMF/tree/main/benchmarks) and are verified by [`benchmarks/check_results.R`](https://github.com/tomwenseleers/bestrankGMF/blob/main/benchmarks/check_results.R). See [Examples](https://tomwenseleers.github.io/bestrankGMF/articles/examples.html), [Theory & Complexity](https://tomwenseleers.github.io/bestrankGMF/articles/calibration.html), and [Benchmarks](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html) for worked code, derivations, and detailed results.

## Citation

An article describing the methods implemented in `bestrankGMF` is in preparation. If you use the package before the article is formally published, we would appreciate a citation to the package:

Wenseleers T (2026). *bestrankGMF: Unified Generalised Exponential-Family Matrix Factorisation with Automatic Best Rank Recovery*. R package version 0.2.2, <https://tomwenseleers.github.io/bestrankGMF/>.

The [Authors and Citation page](https://tomwenseleers.github.io/bestrankGMF/authors.html#citation) also provides the citation in BibTeX format. Please also cite the methodological sources linked in the help pages where relevant.

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors’ own, and the authors take full responsibility for the work presented here.
