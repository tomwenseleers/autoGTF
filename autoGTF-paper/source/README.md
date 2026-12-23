# Rank Selection and Validation for Generalised Tensor Factorisation

Research preprint using the official [JMLR style](https://github.com/JmlrOrg/jmlr-style-file). The preprint option omits journal volume, article number and editorial metadata. Version 0.3.0 of the accompanying R package is used for the new analyses.

## Build

In this directory run `latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex`. The inputs include a local BibTeX database and all figures. A clean TeX Live installation with the usual mathematics and graphics collections, BibTeX and latexmk is sufficient. The archive `autoGTF-LaTeX.zip` contains a flattened main file and only its required inputs. The repository keeps separate source sections for editing.

## Reproduce the main analyses

Install [autoGTF](https://github.com/tomwenseleers/autoGTF/tree/main/autoGTF) first. From the repository root run

```sh
Rscript --vanilla benchmarks/interferon.R
Rscript --vanilla benchmarks/crossed_matches.R
Rscript --vanilla benchmarks/split_validation.R
Rscript --vanilla benchmarks/plot_tensor_diagnostics.R
Rscript --vanilla benchmarks/check_results.R
```

The paired interferon example uses the Kang et al. (2018) counts and annotations from the Bioconductor muscData collection, GSE96583, record EH2259. It requires SingleCellExperiment and Matrix. The main data scripts accept an optional cache directory as their first argument and check input file hashes. Raw public data are retrieved from the providers. Small result tables under `benchmarks/results` and the plotting scripts allow figure regeneration without another data download. Existing simulation and timing tables are retained as reproducibility records. Hardware and library versions affect timings.

To rebuild the other simulations run the numbered scripts in `benchmarks` from 01 to 05 in order. Script 05 uses ggplot2 and gridExtra. It can also read the saved summary tables and plotting objects. The chromatographic and fluorescence examples are simulated. The expression analysis uses observed counts. The article distinguishes a CP component count, an unfolding screen and the jointly feasible dimensions of a Tucker core.
