# autoGMF

**One unified exponential-family matrix factorisation framework with automatic rank selection, native matrix completion, zero-pseudocount compositional ordination, and split-sample universal inference**

[Examples](https://tomwenseleers.github.io/autoGMF/articles/examples.html) · [CoDA & Ordination](https://tomwenseleers.github.io/autoGMF/articles/compositional-ordination.html) · [Theory](https://tomwenseleers.github.io/autoGMF/articles/calibration.html) · [Benchmarks](https://tomwenseleers.github.io/autoGMF/articles/benchmarks.html) · [Inference](https://tomwenseleers.github.io/autoGMF/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGMF/reference/index.html) · [Preliminary Draft (PDF)](https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/autoGMF.pdf)

---

## Why `autoGMF`? One Statistical Framework Replaces a Fragmented Ecosystem

PCA, sparse PCA, biclustering, GLM-PCA, compositional microbiome ordination, Bregman NMF, matrix completion, and chromatographic peak deconvolution are routinely spread across incompatible packages with ad-hoc transformations and expensive cross-validation grids. `autoGMF::gmf()` unifies **all of them** inside one exponential-family model, one Fisher-information penalised-deviance objective, and one linear-in-rank $O(npk)$ OpenMP C++17 solver—automatically selecting the optimal rank (or active sparse/nonnegative component count) in a **single adaptive pass**:

| Factorisation Family | Special Cases Unified | One-Line `gmf()` Call | Scientific Domains |
|---|---|---|---|
| **1. SVD & Classical PCA** | Truncated SVD, covariance/correlation PCA, double-centred AMMI (matrix-free on sparse `dgCMatrix`) | `gmf(Y, center = TRUE, scale = TRUE)` | Transcriptomics, genomics, quantitative traits |
| **2. Sparse PCA & Biclustering** | High-dimensional $\ell_0$-sparse loadings ($p \gg n$), sparse scores, two-sided biclustering | `gmf(Y, sparse = "loadings", center = TRUE)` | Biomarker modules, gene co-expression, neuroimaging |
| **3. Exponential-Family GMF & SNP Imputation** | Poisson, NB2 (`gmf_nb()`), Binomial/Bernoulli logit (diploid SNPs, MIRT), Gamma, IG + covariates `X`, `Z`, `blocks` | `gmf(G/2, binomial("logit"), trials = 2, center = TRUE)` | scRNA-seq, GWAS ancestry & SNP imputation, count assays |
| **4. Zero-Pseudocount Compositional Ordination** | Exact Baker multinomial (`poisson`) & NB2 compositional GMF with zero pseudocounts | `gmf(Y, gmf_nb(), row_intercept = TRUE, column_intercept = TRUE)` | 16S/shotgun microbiomes, metagenomics, relative abundances |
| **5. Bregman NMF & Binary Parts** | Euclidean, KL/I-divergence, Itakura–Saito, NB2, and sparse binary logit NMF | `gmf(Y, poisson("identity"), nonnegative = TRUE)` | Metagenes, mutational signatures, spectroscopy, parts-based imaging |
| **6. Native Matrix Completion (`NA`)** | Stagewise regularised EM-SVD (Gaussian) & masked Fisher scoring across EDF/NMF/sparse/ordered | `gmf(Y_with_NA, ...)` | Multi-omics block imputation, missing traits, SNP imputation |
| **7. Ordered & Shape-Constrained Mixtures** | Localised peak deconvolution ($K > p$) across 8 native EDFs + per-mode exact $O(n)$ unimodal & $O(q)$ log-concave shape constraints (`shape`) | `gmf(Y, poisson("identity"), nonnegative = TRUE, ordered = TRUE, shape = c("logconcave", "none"))` | 10,000-scan GC/MS & LC/MS chemometrics, smooth unimodal time series |
| **8. Extended GLRMs & Harmonised Families** | ZIP/ZINB scRNA-seq (`gmf_zinb()`), overdispersed DM microbiome (`gmf_dm()`), Student-$t$ (`gmf_student_t()`), Tobit LOD (`gmf_tobit()`), ordinal (`gmf_ordinal()`), mixed-type `data.frame`/`list`, entrywise `weights`, `simplex`/`archetypal` NMF, direct 10x `.mtx`/`.mtx.gz`/`.h5`/`.h5ad` I/O (`read_10x()`) | `gmf("filtered_feature_bc_matrix.h5", gmf_nb())` / `gmf(df, family = list(...))` | scRNA-seq dropout, 10x Genomics atlases, clinical mixed tables, metabolomics LOD |
| **9. Native Complex Matrices & Audio Source Separation** | Dense `complex` matrices & zero-densification `complex_sparse()`, $\beta=2$ complex Ginibre calibration, Complex EM-SVD `NA` completion, mixed real/shape/sparse complex modes, Complex Student-$t$, complex universal inference, COLA `stft_matrix()`/`istft_signal()`, and Mono/Multichannel Complex NMF (`complex_nmf()`) | `gmf(Y_complex)` / `complex_nmf(stft_4mic)` | Undersampled MRI $k$-space, raw unphased NMR FID, bioacoustic bat & speech separation |

Choose `ic = "prediction"` (default) to minimise mean-matrix reconstruction error (exact Gavish–Donoho equivalence on Gaussian SVD, paired with `predict(fit, shrink = TRUE)`), or `ic = "support"` to detect latent components and sparse supports above noise (with analytic Gordon or finite-sample bidiagonal Wishart calibration via `null_draws`).

---

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  c("autoGMF", "RSpectra"),
  repos = c("https://tomwenseleers.github.io/autoGMF",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoGMF)
```

**autoGMF 0.3.0** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoGMF/bin/windows/contrib/4.5/autoGMF_0.3.0.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoGMF/bin/windows/contrib/4.6/autoGMF_0.3.0.zip) · [Source](https://tomwenseleers.github.io/autoGMF/src/contrib/autoGMF_0.3.0.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGMF", subdir = "autoGMF")
```

### Optional Cross-Platform GPU Acceleration (`gpu = TRUE / "auto"`) & HPC Threading

`gmf()` supports optional **OpenCL 1.2+ GPU acceleration** (`gpu = FALSE` default, `gpu = TRUE`, or `gpu = "auto"` for large dense matrices) with **zero compile-time GPU SDK**, **zero extra R package dependencies**, and **automatic CPU fallback** whenever no GPU is available:

- **Windows:** Works out of the box with standard NVIDIA GeForce/RTX, AMD Radeon, or Intel Arc/Iris graphics drivers (`OpenCL.dll` in `System32`). No CUDA toolkit or Visual Studio is required.
- **Linux (including HPC clusters such as KU Leuven VSC `wICE`/`mindwell`):** Requires the system OpenCL ICD loader (`ocl-icd-libopencl1`) and your vendor's ICD runtime (`nvidia-opencl-icd` / `rocm-opencl-runtime` / `intel-opencl-icd` / `mesa-opencl-icd`). On VSC GPU nodes, `/usr/lib64/libOpenCL.so.1` and `/etc/OpenCL/vendors/nvidia.icd` are preinstalled system-wide (and `$EBROOTCUDA/lib64/libOpenCL.so.1` is also probed automatically).
- **macOS:** Uses the preinstalled system `OpenCL.framework`—no extra driver installation needed.
- **Check locally or on a cluster:** Run `autoGMF::gpu_available()` and `autoGMF::gpu_info()`.
- **Cluster CPU & BLAS threading:** `autoGMF` automatically respects `SLURM_CPUS_PER_TASK`, `OMP_NUM_THREADS`, `PBS_NUM_PPN`, and Linux cgroup quotas (avoiding oversubscription on 72–192 core HPC nodes) and coordinates FlexiBLAS, OpenBLAS, oneMKL, and BLIS threads dynamically at runtime.
- **Extended factorisation controls:** `gmf()` also supports **Semi-NMF** (`nonnegative = c(FALSE, TRUE)`), **box upper bounds** (`upper_bound`), **angular decorrelation** (`angular`), **sparse Graph-Laplacian smoothness** (`graph_U`, `graph_V`, `graph_lambda`), **Tweedie** (`tweedie(1.5)`) and convex **Huber** (`huber(1.345)`) families, **automatic distribution diagnostics** (`auto_family(Y)`), and **out-of-sample frozen-loading projection** (`project(fit, newdata)` / `predict(fit, newdata = ..., type = "scores")`).

---

## Showcase 1: Pseudocount-Free Compositional Microbiome Ordination

Microbiome 16S count tables combine 60–90% exact zeros with 10–100× sequencing-depth differences. Setting `row_intercept = TRUE` and `column_intercept = TRUE` fits exact zero-native compositional GMF—no arbitrary pseudocounts, no distorted log-ratios—and plots publication-ready biplots with `ordplot()`.

On the Human Microbiome Project 16S dataset (`diverse.16S`, 162 samples × 1,554 OTUs, 85.5% zeros), NB2 Compositional GMF achieves **98.8% 5-NN body-site accuracy** (and **100%** on `Koren.16S` while cutting sequencing-depth confounding by 34% vs. CLR-PCA); in overdispersed simulations, it recovers the exact rank in **90%** of replicates vs. **0%** for CLR-PCA, ILR-PCA, CAC-PCA, and Poisson multinomial GMF.

![HMP 16S Microbiome NB2 Compositional GMF Ordination Biplot](autoGMF/man/figures/hmp_nb2_ordplot.png)

```r
library(autoGMF)

# Zero-pseudocount NB2 compositional ordination + publication-ready biplot
fit_coda <- gmf(otu_counts, family = gmf_nb(),
                row_intercept = TRUE, column_intercept = TRUE)
ordplot(fit_coda, groups = body_site, ellipses = TRUE,
        loadings = TRUE, top_loadings = 10, select_loadings = "extremes")

# Extract zero-sum CLR loadings and predicted simplex compositions
L_clr <- clr_loadings(fit_coda)
P_hat <- fitted_compositions(fit_coda)
```

---

## Showcase 2: Multi-Omics Completion, Diploid SNP Imputation & Evolutionary Traits

Leave missing entries natively as `NA`—no ad-hoc zero filling or listwise deletion. For incomplete Gaussian matrices, `autoGMF` runs **Stagewise Regularised EM-SVD** (screening each rank increment on observed-only residuals with Gavish–Donoho shrinkage), achieving **100% exact rank recovery all the way to 60% missingness** in under 0.2 s while preventing block-missing explosion on multi-omics assays.

* **Multi-omics completion (`breast.TCGA`, `nutrimouse`):** Automatic rank selection nearly doubles 20% MCAR $R^2$ on TCGA (`0.393` vs. `0.200` for 2-PC) and more than doubles whole-lipidomics block imputation on `nutrimouse` (`0.288` vs. `0.136`).
* **Simulated diploid SNP imputation ($240 \times 300$, 4-population admixture):** Binomial-logit `gmf()` (`trials = 2`) recovers exact ancestry rank $k = 3$ in **100%** of runs up to 40% missing genotypes, outperforming Gaussian GMF and allele-frequency mean on allele probability $R^2$ (`0.943`), hard-called 0/1/2 accuracy (`61.3%`), and binomial log-likelihood.
* **Evolutionary comparative biology (`ape::carnivora`, 23.8% natural NAs):** Imputes missing life-history traits across all 112 carnivore species at standardised 5-fold CV $R^2 = \mathbf{0.702}$ (log $R^2 = 0.945$) vs. taxonomic family mean (`0.339`), unlocking full-sample Revell phylogenetic GLS PCA without discarding 80% of species!

![Multi-Family Matrix Completion, Diploid SNP Imputation, Multi-Omics, and Carnivore Traits](autoGMF/man/figures/completion_multiomics.png)

```r
library(autoGMF)
set.seed(42)

# (A) Matrix completion with 30% missing entries (Stagewise Regularised EM-SVD)
U <- matrix(rnorm(100 * 3), 100, 3); V <- matrix(rnorm(80 * 3), 80, 3)
Y <- tcrossprod(U, V) + matrix(rnorm(8000, sd = 0.8), 100, 80)
mask <- sample.int(length(Y), round(0.30 * length(Y)))
Y_na <- Y; Y_na[mask] <- NA
fit_na <- gmf(Y_na, center = TRUE)
c(selected_rank = fit_na$k, heldout_r2 = cor(predict(fit_na, shrink = TRUE)[mask], Y[mask])^2)

# (B) Diploid SNP imputation (allele dosages G in {0, 1, 2} with missing calls)
fit_snp <- gmf(G_with_na / 2, family = binomial("logit"), trials = 2, column_intercept = TRUE)
```

### Predicting genotypes across chromosomes

**How well can we predict genotypes on two missing chromosomes per person?** We fitted 22,000 SNPs in 1000 Genomes Phase 3 and the Human Genome Diversity Project (HGDP) and scored **6,859,267 withheld genotypes**. Binomial `autoGMF` selected **11 and 14 factors**. It reduced mean squared dosage error by **13.07% and 14.14%** relative to the SNP means, improving on validation-selected, mean-imputed PLINK PCA on **43 of 44 cohort–chromosome comparisons**.

For predicting allele counts, Gaussian `autoGMF` with missing entries selected **10 and 16 factors**, the same dimensions a separate validation search chose for PCAone EMU. The Gaussian fit gave slightly lower dosage errors. EMU was faster. For predicting genotype probabilities, binomial `autoGMF` gave lower log loss than either of these alternatives in both cohorts.

![Binomial rank selection and held-out chromosome prediction in the two human genotype panels](autoGMF/man/figures/genomes_gmf.png)

[Compare accuracy and computing times](https://tomwenseleers.github.io/autoGMF/articles/benchmarks.html#human-genomes) · [Reproduce the benchmark](https://github.com/tomwenseleers/autoGMF/tree/main/benchmarks/population_genetics) · [Read the paper](https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/autoGMF.pdf)

---

## Showcase 3: Extreme Speed, Single-Cell Scale & Chemometrics

Avoiding cross-validation grids and cubic $O(k^3)$ inversions delivers order-of-magnitude speedups with bit-for-bit deterministic OpenMP C++17 parallelism:

* **Single-cell RNA-seq scale (94,655 Zheng PBMC cells × 32,738 genes):** Matrix-free sparse correlation PCA executes in **2.07 s** (`18.2 MB` sparse vs. `23.6 GB` dense OOM; `0.49 s` centred, `0.36 s` uncentred), while 64 KL metagenes + nonnegative NB2 `autoGMF` lift cell-type purity from `46.4%` to **70.8%** (and within-T-cell purity from `25.9%` to **54.7%**).
* **Benchmark speedups:** **11–14×** faster than full SVD, **9–15×** faster than `sgdGMF` 3-fold CV, **36×** faster than `NNLM`, and **139×** faster than `NMF` stability surveys, with **2.8–3.9×** deterministic OpenMP speedups on 8 cores.
* **Chemometrics & per-mode shape constraints (`shape = c("unimodal" | "logconcave", "none")`):** Single $10{,}000\text{ scans} \times 550\text{ mass channels}$ chromatogram deconvolved in **5.0 s**, matching **7,995/8,000** planted peaks ($F_1 = 0.9977$). Optional per-mode `"unimodal"` (exact $O(n)$ Stout prefix/suffix PAVA) and `"logconcave"` (exact $O(q)$ tridiagonal $\mathrm{LDL}^\top$ discrete log-concave / concave) shape constraints work natively across general EDF/NMF/GLRM fits and `ordered = TRUE` deconvolution:

```r
# General Poisson-KL NMF or 10,000-scan ordered GC/MS with exact log-concave / unimodal profiles
fit_nmf_lc <- gmf(Y, poisson("identity"), nonnegative = TRUE, shape = c("logconcave", "none"))
fit_ord_lc <- gmf(Y, poisson("identity"), nonnegative = TRUE, ordered = TRUE,
                  shape = c("logconcave", "none"), radius = 40L)
```

![Computational Scaling Across Dense SVD, Sparse PCA, Exponential-Family GMF, and NMF](autoGMF/man/figures/scaling.png)

---

## Showcase 4: Native Complex-Valued Matrices & Multichannel Bioacoustic Source Separation

`gmf()` natively accepts dense R `complex` matrices and zero-densification `complex_sparse(re, im)` containers (matrix-free $2n \times 2p$ Hermitian `RSpectra::svds`) using circularly symmetric complex Gaussian deviance, $\beta = 2$ complex Ginibre/Wishart thresholds, Complex Stagewise EM-SVD `NA` completion, mixed real/nonnegative/shape modes, modulus $\ell_0$ sparsity, Complex Student-$t$/Huber IRLS, and exact split-sample complex `validate_terms()`. For audio/bioacoustic STFT mixtures (`stft_matrix()` / `istft_signal()`), `complex_nmf()` implements compiled OpenMP Complex Generalised KL, Complex Itakura–Saito, Kameoka phase-aware Euclidean MM, and exact Duong–Vincent–Gribonval / Ozerov–Févotte **Multichannel Complex Spatial–Spectral IS-NMF** ($M$-microphone arrays):

* **Undersampled complex MRI $k$-space completion (`128×128`, 54% missing):** CV-free **`autoGMF` Complex EM-SVD** achieves **`44.81 dB` PSNR** (`NRMSE = 0.0282`, phase $r = 0.9994$ in `1.05 s`), beating zero-filled IFFT (`39.36 dB`) and oracle-rank `softImpute` Re/Im split (`39.45 dB`, **+5.36 dB / 1.85× lower error**).
* **Raw unphased complex NMR FID (`256×40`, 4 metabolites):** Mixed-mode `nonnegative = c(FALSE, TRUE)` recovers exact `k = 4/4` (`4/4` confirmed by complex `validate_terms()`) with concentration correlation **`r = 0.950`** (`0.08 s`), vs. `0.636` for magnitude-only `RcppML` NMF on $|Y|$.
* **Automatic-$k$ Cocktail-Party Audio Unmixing (`complex_nmf(S_arr, k = NULL)`):** Combines exact $\beta=2$ Complex Wishart spatial-covariance source-count inference with AuxIVA-warm-started ILRMA and spatial-fingerprint harmonic consolidation. On a 6-mic 4-species European bat mixture (*N. noctula*, *P. pipistrellus*, *M. daubentonii*, *R. ferrumequinum*), it automatically recovers exact **`4/4` species in `1.10 s`** (**Mean SDR = `+13.74 dB`**, **SIR = `+37.31 dB`**, **SAR = `+14.22 dB`**, up to `+29.84 dB` SDR on *R. ferrumequinum*). On a challenging **10-source overlapping cocktail party** (12-mic 3D array), it automatically infers exact **`10/10` sources in `3.58 s`** (**Mean SDR = `+1.16 dB`**, **SIR = `+26.84 dB`**, **Min SDR = `−6.94 dB`**), outperforming oracle-$k$ `fastICA` (`−11.89 dB`), `rTensor` CP (`−13.71 dB`), `RcppML` (`−15.73 dB`), and `NNLM` (`−18.77 dB`) by **`+13.0` to `+19.9 dB` SDR** and **`+28.3` to `+36.5 dB` SIR**.

![Complex MRI k-Space Completion and Automatic-k Cocktail-Party Audio Unmixing](autoGMF/man/figures/fig_complex_gmf.png)

```r
library(autoGMF)

# (A) Native complex MRI k-space completion (CV-free Complex Stagewise EM-SVD)
fit_mri <- gmf(Y_kspace_with_na, ic = "prediction")

# (B) Raw unphased complex NMR FID (complex spectra + nonnegative real concentrations)
fit_nmr <- gmf(Y_nmr_complex, nonnegative = c(FALSE, TRUE))

# (C) Automatic-k multichannel cocktail-party unmixing (k = NULL infers exact source count!)
S_arr <- array(0 + 0i, dim = c(257L, n_frames, M_mics))
for (m in seq_len(M_mics)) S_arr[, , m] <- stft_matrix(mic_wav[[m]], n_fft = 512L, hop = 128L)
sep <- complex_nmf(S_arr, k = NULL, ncores = 8L)
src1_wav <- istft_signal(sep$sources[[1L]], hop = 128L)
```

---

## Showcase 5: Extended GLRM Modalities & Single-Matrix Confirmation

Beyond classical exponential-family GMF, `autoGMF` natively covers the remaining Generalised Low-Rank Model (GLRM) modalities and single-matrix confirmatory inference:
* **Zero-inflated scRNA-seq (`gmf_zinb()`, `gmf_zip()`):** Recovers true 40% technical dropout (`mean_pi0 = 0.39`) and held-out expression structure (`r = 0.8744`) in `0.28 s`.
* **Overdispersed Dirichlet–Multinomial (`gmf_dm()`):** Pseudocount-free compositional ordination (`simplex r = 0.9631` in `0.07 s`) via exact CRT-Poisson MM.
* **Outlier-robust (`gmf_student_t()`) & LOD-censored (`gmf_tobit()`):** Under 8% gross spikes + 10% NA, Student-$t$ cuts imputation RMSE **13.1×** vs. Gaussian GMF (`0.159` vs. `2.08`, exact $\widehat k = 2$).
* **Mixed-type tables (`family = list(...)`, `gmf_ordinal()`), entrywise `weights`, `simplex` & `archetypal` NMF:** Recovers latent spaces across 5 simultaneous data modalities + NA at canonical `r = 0.9764`, and fits exact simplex/topic NMF (`r = 0.9974`, `max|rowSum-1| = 2.2e-16`).
* **Single-matrix confirmation (`confirm_thinning()`, `gmf_fission()`):** Exact finite-sample FWER/FDR component validation from a single count or Gaussian matrix when no external replicate exists.

## Showcase 5: Exact Finite-Sample Split-Sample Universal Inference

Because adaptive rank selection invalidates naïve in-sample p-values, `autoGMF` pairs estimation with exact finite-sample **split-sample universal inference** (`validate_terms()`, `validate_rank()`) controlling **FWER** (weighted Bonferroni) or **FDR** (weighted e-BH) under composite nulls (`"fixed"`, `"scale"`/`"size"`, `"subspace"`):

```r
library(autoGMF)
set.seed(329)
signal <- outer(rnorm(50), rnorm(15))
train  <- signal + rnorm(length(signal))
val    <- signal + rnorm(length(signal))

fit <- gmf(train, dispersion = 1, ic = "prediction")
validate_terms(fit, val, null = "subspace", control = "FWER")
validate_terms(fit, val, null = "subspace", control = "FDR")
validate_rank(val, predict(fit), ranks = 0:2, dispersion = 1)
```

---

## The Unified `auto`-Suite

* **[autoGMF](https://tomwenseleers.github.io/autoGMF/)** — Unsupervised two-way exponential-family matrix factorisation, mixed-type GLRMs, sparse PCA, compositional GLM-PCA, Bregman/simplex/archetypal NMF, ordered mixtures, and matrix completion.
* **[autoGTF](https://tomwenseleers.github.io/autoGTF/)** — Order-$M$ exponential-family tensor factorisation (CP/PARAFAC, sparse CP, sparse COO tensors, NTF, ordered 3-way PARAFAC, and complete/masked EM-HOOI Tucker completion).
* **[autoGRRR](https://tomwenseleers.github.io/autoGRRR/)** — Supervised exponential-family reduced-rank regression, constrained & partial ordination, $q > n$ sparse/ridge multi-omics, discriminant analysis, phylogenetic GLS RRR, and missing-response completion.
* **[autoGLM](https://tomwenseleers.github.io/autoGLM/)** — Unified best subset and best subset of groups selection across GLMs, GLMMs, phylogenetic GLS/GLMMs, clustered/phylogenetic GEEs, and sparse deconvolution with selective and universal inference.
* **[autoCluster](https://tomwenseleers.github.io/autoCluster/)** — Exponential-family mixture clustering, sparse feature-selecting clustering, Latent Block Model co-clustering, and Bregman hierarchical channel aggregation unified as constrained matrix factorisation.

## Citation

To cite **autoGMF** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoGMF")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoGMF/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoGMF: Generalised Matrix Factorisation with Automatic Rank Selection*. R package version 0.3.0, <https://tomwenseleers.github.io/autoGMF/>.

```bibtex
@Manual{autogmf_pkg,
  title  = {autoGMF: Generalised Matrix Factorisation with Automatic Rank Selection},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.3.0},
  url    = {https://tomwenseleers.github.io/autoGMF/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoGMF: A Unified Exponential-Family Matrix Factorisation Framework with Automatic Rank Selection, Matrix Completion, and Universal Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/autoGMF.pdf>.

```bibtex
@Misc{autogmf_paper,
  title        = {autoGMF: A Unified Exponential-Family Matrix Factorisation Framework with Automatic Rank Selection, Matrix Completion, and Universal Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoGMF/blob/main/autoGMF-paper/autoGMF.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.