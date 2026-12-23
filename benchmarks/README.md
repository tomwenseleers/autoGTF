## Reproducing the tensor analyses

Run commands from the repository root with `autoGTF` installed. The [paper](../autoGTF-paper/autoGTF.pdf) and [validation guide](https://tomwenseleers.github.io/autoGTF/articles/validation.html) describe the targets. The tables in `results/` contain fitted summaries. To check the saved tables without running any models use

```sh
Rscript --vanilla benchmarks/check_results.R
```

### Paired blood samples, an exact approximation problem and independent validation

```sh
Rscript --vanilla benchmarks/interferon.R
Rscript --vanilla benchmarks/crossed_matches.R
Rscript --vanilla benchmarks/split_validation.R
Rscript --vanilla benchmarks/plot_tensor_diagnostics.R
```

* The blood example needs `SingleCellExperiment` from Bioconductor and `Matrix`. It downloads the counts and annotations of [Kang et al.](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) via [ExperimentHub record EH2259](https://experimenthub.bioconductor.org/fetch/2259) from the `muscData` collection. An optional first argument supplies a cache directory for `Kang18.rda` (MD5 `b890d4b6a805f6f7be00e89927d4b34e`). The code uses the supplied donor and cell-type labels, applies the gene filter within training, and separates within-donor cell splits from leave-one-donor-out prediction. The raw counts are retrieved separately. The `screened` and `tucker` columns are the separate unfolding ranks and the feasible joint dimensions.
* The crossed-match script constructs exact lower bounds, checks the analytic prediction threshold and evaluates ordinary and tighter solver settings. The target is adapted from [Feng, Sections 12.7 and 13.2](https://arxiv.org/abs/2612.21913). The approximation bound uses matrix singular values for a partition of the modes.
* Independent Gaussian arrays with a common expected value are used to test rank caps zero and one. A training fit and an independent likelihood-ratio rejection have separate columns. The experiment uses one or sixteen training arrays and one validation array throughout.

### Simulations and figures

Run `01_null_and_edge.R`, `02_gaussian_cp_sparse_tucker.R`, `03_edf_ntf_completion.R` and `04_applications_and_scaling.R` in that order. The chemical signals in script 04 are simulated. The OpenMP timings depend on the machine. Run `05_make_figures.R` with `ggplot2` and `gridExtra` for these panels. The saved plot objects and summaries allow this last step on its own.

To regenerate the three new panels offline, run `plot_interferon.R` and `plot_tensor_diagnostics.R`. These scripts read the saved summary tables and generate vector figures for the paper and raster versions for the documentation. Regeneration overwrites the corresponding summaries or figures. Work in a separate checkout if comparing versions.

## Building the documentation

Use `Rscript --vanilla tools/build_site.R` from the repository root with `pkgdown` and the current package installed. This regenerates `docs/`, including the validation vignette, repository links and reference redirects.
