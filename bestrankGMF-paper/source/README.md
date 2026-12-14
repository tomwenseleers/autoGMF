# Unified Generalised Exponential-Family Matrix Factorisation with Automatic Best Rank Recovery

IEEE Transactions on Signal Processing submission manuscript (13 pages).

## Compiling the LaTeX Source

From this `source/` directory, run `pdflatex` three times to resolve all cross-references, theorem numbers, and citations:

```bash
pdflatex main.tex
pdflatex main.tex
pdflatex main.tex
```

All required files are self-contained in this directory:
- `main.tex` (master document)
- `model.tex`, `theory.tex`, `extensions.tex`, `algorithm.tex`, `experiments.tex`, `applications.tex`, `discussion.tex`, `references.tex`
- `figures/` (`framework.png`, `prediction.png`, `signal.png`, `exponential_ablation.png`, `parts_nmf.png`, `chromatography.png`, `scaling.png`)

The compiled manuscript PDF is available one directory up at `../bestrankGMF.pdf`, and an Overleaf-ready archive of this folder is at `../bestrankGMF-LaTeX.zip`. The R/C++17 package is in `../../bestrankGMF/` and reproducible benchmarks are in `../../benchmarks/`.
