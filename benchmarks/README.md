# Reproducing the benchmarks

Run the scripts from the repository root with `autoGMF` installed. See [the data notes](DATA.md) for attribution and availability. To verify the numerical summaries without fitting any models, run

```sh
Rscript --vanilla benchmarks/check_results.R
```

## Predicting genotypes across chromosomes

[1000 Genomes Phase 3 and HGDP](population_genetics/README.md) includes the PLINK filters, exact masks, two-stage rank comparisons and a transfer test at additional loci. For the figures alone, run `Rscript --vanilla benchmarks/population_genetics/figures.R benchmarks/population_genetics/results runs/genomes`. Use a private working directory outside the repository to analyse genotypes.

## Predicting gene expression in the NCI panel

```sh
Rscript --vanilla benchmarks/cancer_lines.R
Rscript --vanilla benchmarks/plot_matrix_diagnostics.R
Rscript --vanilla benchmarks/split_validation.R
```

The first command checks the source data, fits the cancer cell line models and draws the study figure. An optional first argument specifies a persistent input directory. Use `plot_cancer_lines.R` to redraw it from the supplied tables without downloading data. Predictions for a withheld profile use one half of its genes as anchors and are evaluated only on the other half. The diagnostic plots use the package thresholds and the archived cell-neighbour tables.

The final script fits a single component on one or sixteen simulated 12 by 10 training matrices and compares rank caps on a further independent replicate. The rows of `results/split_validation.csv` distinguish a nonzero fitted count from a rejection for known or unknown noise variance. They are separate from the historical `confirmation` benchmark below.

## Swimmer and single-cell counts

From the repository root, with `Matrix`, `RSpectra`, `clue`, `digest` and `ragg` installed, use the following R commands. The first call downloads the ten filtered 10x count matrices. The Tabula Muris archive is about 393 MB. The files are cached under `inputs/`.

```r
source("benchmarks/gallery.R")
source("benchmarks/metagenes.R")
blood <- read_pbmc()
mouse <- read_tissues()
check_swimmer()                # 24 independent pixel-flip experiments
pbmc_benchmarks(blood)         # links, criteria and balanced samples
pbmc_scale(blood)              # full data, gene panels and neighbour comparisons
write.csv(pbmc_repeat(blood), "benchmarks/results/pbmc_repeat.csv", row.names = FALSE)
gallery(mouse, blood)          # plot the saved results and regenerate the small examples
tissue_benchmarks(mouse)       # known-rank controls and measured cells
```

For the large example alone, `pbmc_scale(blood, full_panels=FALSE)` omits the slower 400-cell comparisons with thousands of individual genes. The complete run uses a sparse matrix with 60,001,026 nonzero counts. The two count models use 64 dense columns after aggregation. Never convert the whole cell-by-gene matrix to a dense matrix for this example. The [data notes](DATA.md) describe the comparisons.

The [grouping](results/pbmc_grouping.csv), [count-model timings](results/pbmc_scale.csv) and [sparse SVD timing](results/pbmc_sparse.csv) are single wall-clock measurements in R 4.5.0 on Windows, with Matrix 1.7-6 and RSpectra 0.16-2. We set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to one before starting R. Some fits ran concurrently. The primary count fits used 0.2.1. The three [additional full-data fits](results/pbmc_repeat.csv) and the full sparse SVD used 0.2.2, which corrects integer overflow in the spectral calculations. Timings and fitted solutions can vary with hardware, numerical libraries and initialisation.

## The 16 GC/MS samples

The only external data needed for this experiment are the predicted spectra and retention indices downloaded by `gcms_id_spectra()`. Install `digest` and `clue`, then run

```sh
Rscript --vanilla benchmarks/atlas.R
```

There are six fits per sample in each of two layouts. The script reuses completed CSV files under `runs/atlas`. For separate workers, pass disjoint sample numbers as arguments, e.g. `Rscript --vanilla benchmarks/atlas.R 1 3 5 7`. Cache the verified archive before starting concurrent workers. After all workers finish, rerun without arguments to check and pool the 192 fits. To compare versions, use a fresh output directory with `run_atlas(output=...)` and pass it to `collect_atlas(output=...)`. The [archived table](results/atlas.csv) and [totals](results/atlas_summary.csv) are based on the 0.2.0 Poisson solver and the new importer. Repeating sample 1 in both layouts with 0.2.1 gave the same counts and matches in all 12 fits. Wall times include concurrent workers.

## Gaussian models, ordered families and elapsed time

```sh
Rscript --vanilla benchmarks/cutoffs.R
Rscript --vanilla benchmarks/sparse_pca.R
Rscript --vanilla benchmarks/sparse_wide.R
Rscript --vanilla benchmarks/loadings.R
Rscript --vanilla benchmarks/ordered_families.R
Rscript --vanilla benchmarks/scaling.R
```

* `cutoffs.R` computes the separation point, the hard threshold and the two sparse penalties. `sparse_pca.R` uses 20 replicates per strength and four methods. The archived 640 rows are from 0.2.0. Rerunning these on 0.2.1 reproduced all counts and the losses and F1 scores to numerical precision.
* `sparse_wide.R` is a follow-up on 96 by 7,680 matrices with fresh seeds. `loadings.R` reruns the two Gaussian simulations to assess individual loading vectors by maximum total absolute cosine, verifies the fitted counts against the published tables, and reports cosine, Jaccard similarity and the number of exactly recovered sets. Missing terms receive zero credit. The union-of-variables F1 is a different measure. The dense comparator for that measure ranks the variables and keeps 36 when a component is present.
* `ordered_families.R` checks the ordered solver on eight additive variance models, using specified backgrounds, trial totals and dispersions. These are high-signal checks of the fitting and loss calculations.
* `scaling.R` writes `scaling_repeat.csv`. The old `scaling.csv` is a historical timing run. The repeat used R 4.5.0 on Windows, with `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` set to 1 before starting R. Each timing is the median of one to three post-warm-up observations on one matrix, using batches for fast calls. The budgets, offsets and refits differ. For example, the NMF survey starts at two components and the NNLM cross-validation timings omit a final refit. Use these times to judge the size of feasible problems on similar hardware.

## Other simulations and measured spectra

Use these optional packages as needed. [Historical versions](results/versions.csv) and [review versions](results/versions_review.csv) are recorded separately. Some dependencies may need to be installed from their archives.

```r
install.packages(c("RSpectra", "sgdGMF", "R.matlab", "clue", "digest",
                   "irlba", "rsvd", "RcppML", "NMF", "NNLM",
                   "ragg", "ggplot2", "dplyr", "tidyr", "patchwork", "scales"))
```

```sh
Rscript --vanilla benchmarks/run.R families
Rscript --vanilla benchmarks/run.R spikes ablation confirmation
Rscript --vanilla benchmarks/run.R panels blocks parts lcd spectra svd
Rscript --vanilla benchmarks/figures.R
```

The runner writes to `runs/results`. `run.R all` also includes the full `atlas.R` experiment. The additional stand-alone scripts listed above run separately. The figure script reads the archived `benchmarks/results` tables and re-fits the first 10% Swimmer replicate from the public input. It writes the PNGs for the package and local manuscript. The original simulation grid, panels, confirmation, ablations, images, spectral data and SVD package comparisons use the initial archived results. See the scripts for the exact options and the [benchmark article](https://tomwenseleers.github.io/autoGMF/articles/benchmarks.html) for interpretation.

| Task | Design | Primary endpoint |
|---|---|---|
| `families` | 36 family/link settings, three alternatives and two nulls per setting | Rank, loss recomputed from the returned means |
| `spikes` | Two Gaussian designs, three aspect ratios, seven strengths, 40 seeds | Exact rank, normalised squared Frobenius loss, top-36 loading overlap on sparse spikes |
| `panels` | 60 simulated matrices, seeds 11–18 | Rank and per-cell twice marginal KL, with `sgdGMF` baselines |
| `blocks` | 20 linked genotype matrices, same development seeds | Block sign adjustment and downstream trait regressions |
| `confirmation` | 90 matrices, independent seeds 41–52 | Rank, twice marginal KL, replicate deviance |
| `ablation` | 72 additional cell matrices, seeds 101–112 | Nominal dimensions, unconditional participation, adaptive interpolation |
| `parts` | 16 separable mixtures and 16 noisy Swimmer imagesets | Rank and matched loading masks |
| `lcd` | 12 draws per flip rate on the public display matrix | Rank and matched masks under logit Bernoulli and logit Gaussian |
| `spectra` | Two scenes, synthetic remixes and a fluorescence tensor | Count, reconstruction error, projection on the fitted score space |
| `svd` | Dense and sparse matrices with a clear spectral gap | Elapsed time and relative singular value error |
| `chromatography` | 16 samples, 1,000 compounds, 8,000 peaks and two retention layouts | Count errors and one-to-one matches |

The two nonzero signal intensities share latent factors within each seed. The two genotype models share structure. Strengths in the spike study use paired draws. Treat seed as the independent unit within a condition. Results across methods and intensities are paired. The experiments are exploratory and have no preregistered primary test. The SVD and runtime scripts are dedicated timing studies. Other results may include concurrent jobs.

The `sgdGMF` comparisons use `sgdgmf.rank` with `type.reg = "glm"`, then `sgdgmf.fit` with AIRWLS and at most 50 iterations when the selected count lies in 1–7. Outside this interval the selected number is reported unchanged and model risk is missing. All 60 OHT ranks were outside the interval. Its risks are absent. An estimated common size and an omission of both nuisance designs are separate controls. For negative-binomial risk use the exact mean-to-mean formula in `simulate.R`. All log scores use natural logarithms.


## When the optimisation budget changes the answer

Repeating the effective-dimension experiment with version 0.3.0 on Windows gave the archived counts in 431 of 432 fits. The exception was the adaptive prediction fit at seed 105, standard depth variation and amplitude 0.55. The data were generated with three components. With six sweeps, the C++ routine kept two on one, two and four threads, while the R routine kept one. The second component reduced the compiled criterion by about 0.17 on a scale of 40,060. In R it increased the criterion by about 0.23. The negative-binomial C++ routine can take an observed-curvature Newton step and the R routine uses Fisher scoring. Their finite optimisation paths can differ. At 12 and 24 sweeps both kept two.

Run [the sensitivity check](ablation_sensitivity.R) with `Rscript --vanilla benchmarks/ablation_sensitivity.R`. It writes a separate table to `runs/results/`. The case was selected after comparing the runs. It illustrates numerical sensitivity near a tie. The original ablation table and exact-recovery counts are retained.

## Building the documentation

Use `Rscript --vanilla tools/build_site.R` from the repository root with `pkgdown` and the current package installed. This regenerates `docs/`, including the validation vignette, repository links and reference redirects.
