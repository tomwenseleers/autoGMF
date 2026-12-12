# Reproducing the benchmarks

Run the scripts from the repository root with `bestrankGMF` installed. The [archived tables](results) contain the results behind the [benchmark article](https://tomwenseleers.github.io/bestrankGMF/articles/benchmarks.html). Raw measurements are excluded. [Data sources and input requirements](DATA.md) describe what can be regenerated directly.

```r
install.packages(c("RSpectra", "sgdGMF", "R.matlab", "clue", "ragg",
                   "irlba", "rsvd", "RcppML"))
```

```sh
Rscript --vanilla benchmarks/run.R families
Rscript --vanilla benchmarks/run.R spikes ablation confirmation
Rscript --vanilla benchmarks/run.R all
Rscript --vanilla benchmarks/figures.R
```

The runner writes to `runs/results`. The figure script reads the archived `benchmarks/results` tables and writes package figures. Use a fresh checkout for a new run if you change the software or simulation settings. The runner reuses individual completed CSV files. The packages for the SVD comparison have version-dependent interfaces. The recorded versions are in `results/versions.csv`. For performance experiments run one process and set `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to one before starting R.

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
| `chromatography` | Five independently simulated libraries with 500 of 1,000 spectra | One-to-one component recovery |
| `svd` | Dense and sparse matrices with a clear spectral gap | Elapsed time and relative singular value error |

The two genomics intensities share latent factors within each seed. The two genotype models share structure. Strengths in the spike study use paired draws. Treat seed as the independent unit within a condition. Results across methods and intensities are paired. The experiments are exploratory and have no preregistered primary test. Wall times outside the dedicated SVD study include concurrent jobs and should not be used to rank implementations.

The `sgdGMF` comparisons use `sgdgmf.rank` with `type.reg = "glm"`, then `sgdgmf.fit` with AIRWLS and at most 50 iterations when the selected count lies in 1–7. Outside this interval the selected number is reported unchanged and model risk is missing. All 60 OHT ranks were outside the interval. Its risks are absent. An estimated common size and an omission of both nuisance designs are separate controls. For negative-binomial risk use the exact mean-to-mean formula in `simulate.R`. All log scores use natural logarithms.

The ordered test also records 16 earlier synthetic archive matrices, five library-pool mixtures and one additional full-library mixture. The fixed Chen–Li rows for these sets come from the earlier solver with the same algorithm. A rerun through the package on one pool and one archive matrix reproduced all 12 counts and matched totals across the three criteria and two scopes. The independent public simulation can be run without these inputs. The calibration study used R 4.5 on 64-bit Windows. Some fits used the equivalent pre-optimisation implementation of rectangle deletion.

