# Data and attribution

* The [LCD digit matrix](https://assets.datacamp.com/production/repositories/655/datasets/effd1557b8146ab6e620a18d50c9ed82df990dce/lcd-digits.csv) contains 100 binary observations on 104 pixels. Its seven variable column patterns define the reference masks. Matrix rank is seven.
* The [Swimmer matrix distributed with cvanmf](https://github.com/apduncan/cvanmf/tree/main/src/cvanmf/data/swimmer) is read as foreground 39 against background 1. Its four limbs have four positions each. The 256 observations exhaust their Cartesian product. Both binary datasets use independent symmetric flips. Uncorrupted reference masks are used only for scoring by one-to-one maximum Jaccard matching. Constant torso pixels are removed from the Swimmer comparison. Unmatched reference parts score zero. Additional fitted parts affect the reported count.
* [Samson and Jasper Ridge](https://github.com/gaetanosettembre/data_unmixing/tree/29774c39f00d385b1d7898a8b1f26b3710aa036b/Datasets) come from the repository accompanying [Settembre, Esposito and Del Buono](https://doi.org/10.1186/s40323-025-00313-6). Pixel-by-band matrices and reference mixtures are separate experiments. The latter combine published abundance and endmember matrices with independent Gaussian noise of SD 0.01. The nonnegative solver uses 600 evenly spaced pixels with a search ceiling of ten. Both measured fits hit that ceiling.
* The [Dorrit fluorescence data](https://ucphchemometrics.com/dorrit-eem/) contain four chemical constituents. The downloaded MATLAB array has dimensions 27 by 121 by 24. Unfolding along the sample dimension and excluding wavelengths missing in any sample leaves 2,109 columns. No scatter correction or tensor model was used. See [Riu and Bro](https://doi.org/10.1016/S0169-7439(02)00090-4).
* The download scripts check MD5 hashes for reproducibility. A changed file triggers an error. Retrieve the corresponding version from its source and observe its distribution terms.
* All cell, genotype, association, anchor, spike and public chromatography examples are synthetic. No human genomic data, raw chromatograms or library spectra are distributed here.

## Optional archival chromatography inputs

`run_chrom()` generates five public simulations by default. To reproduce the additional experiments supply your own matching inputs. The loader reads an experiment directory via `GMF_ARCHIVE` with `input/sample_001.cdf` through `sample_016.cdf`, a checksum manifest `inputs.csv` and `truth.rds`. It expects 10,000 scans by 550 channels and a verified count lattice. The pool cases use `GMF_SPECTRA` pointing to `simulatedSpectra.rda`, and `GMF_SIMULATOR` pointing to `simulateGCMS.R` with the interface used by `chromatography.R`. Archived inputs require `ncdf4`. Source and version differences can change the results.

```r
source("benchmarks/chromatography.R")
run_chrom(c(sprintf("sample_%03d", 1:16), paste0("pool_", 321:325), "sim_123"))
```

Each fitted term can match at most one planted term. Both time and spectral cosine similarities must reach 0.70. Matching maximises cardinality first and the sum of similarity products second. Micro F1 is twice the total matches divided by the sum of true and fitted counts. With 500 sources and 258 channels the ordinary matrix rank cannot exceed 258. These experiments score identifiable components under support restrictions.

