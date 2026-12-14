# Unified Generalised Exponential-Family Tensor Factorisation with Automatic Best Rank Recovery

IEEE Transactions on Signal Processing submission manuscript (9 pages).

## Compiling the LaTeX Source

From this `source/` directory, run `pdflatex` three times to resolve all cross-references, theorem numbers, and citations:

```bash
pdflatex main.tex
pdflatex main.tex
pdflatex main.tex
```

All required files are self-contained in this directory:
- `main.tex` (master document)
- `model.tex`, `theory.tex`, `algorithm.tex`, `experiments.tex`, `discussion.tex`, `references.tex`
- `figures/` (`fig1_edge_and_snr.pdf`, `fig2_families_and_completion.pdf`, `fig3_applications.pdf`, `fig4_scaling.pdf`, plus 300-dpi PNG copies)

The compiled manuscript PDF is available one directory up at `../bestrankGTF.pdf`, and an Overleaf-ready archive of this folder is at `../bestrankGTF-LaTeX.zip`. The R/C++17 package is in `../../bestrankGTF/` and reproducible benchmarks are in `../../benchmarks/`.
