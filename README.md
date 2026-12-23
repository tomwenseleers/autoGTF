# autoGTF

**Generalised tensor factorisation with automatic rank selection**

[Examples](https://tomwenseleers.github.io/autoGTF/articles/examples.html) · [Inference](https://tomwenseleers.github.io/autoGTF/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGTF/reference/index.html) · [Paper](https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf) · [Source](https://github.com/tomwenseleers/autoGTF/tree/main/autoGTF-paper/source)

A gene-by-donor-by-cell-type array keeps three sources of variation separate. `gtf()` can describe it using a sum of products of one profile per mode (CP), or estimate a separate dimension per mode and how these interact (Tucker).

* Fit Gaussian, Poisson, binomial, negative-binomial, Gamma and other generalised CP models, with optional sparsity, nonnegativity, mode effects and missing entries.
* Try `model = "tucker"` for complete Gaussian arrays. Use `ordered_mode` for localised additive mixtures.
* `cp_error_bound()` gives a lower bound on squared approximation error. `cp_rank_lower()` gives a simultaneous lower bound on signal rank under independent Gaussian noise with known standard deviation.

## Installation

The source package requires R 4.1 or later and a C++17 toolchain.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGTF", subdir = "autoGTF")
```

Users of `bestrankGTF` can switch to `library(autoGTF)` and `gtf()`. The old fitting function is retained as an alias. Refit previously serialised models to obtain current metadata and validation behaviour.

## A reproducible example

```r
library(autoGTF)
set.seed(329)
signal <- outer(outer(rnorm(12), rnorm(10)), rnorm(8))
train <- signal + rnorm(length(signal))
test <- signal + rnorm(length(signal))
fit <- gtf(train, dispersion = 1, ic = "prediction")
fit$k
validate_terms(fit, test, control = "FWER")
validate_rank(test, predict(fit), 0:2, dispersion = 1)
cp_error_bound(train, 0:3)
```

The `prediction` criterion targets reconstruction. The `support` criterion targets detection of components and active entries. A selected rank is conditional on the model, noise calibration, criterion and search limit. It can change when the scientific question changes.

## Paired interferon response and prediction across cells and donors

A paired analysis of interferon stimulation used eight donors, six cell types and 1,000 genes. The main split selected 13 CP components for prediction and 16 for support. Increasing the search cap from 24 to 36 gave the same ranks. A simple cell-type mean gave slightly lower error for new donors. Disjoint groups of cells from the same donor answer a different question from leaving the whole donor out.

![Paired interferon response and prediction across cells and donors](autoGTF/man/figures/interferon.png)

[Reproduce the analysis](https://github.com/tomwenseleers/autoGTF/blob/main/benchmarks/interferon.R) · [Download the vector figure](https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/source/figures/interferon.pdf) · [Browse the benchmark tables](https://github.com/tomwenseleers/autoGTF/tree/main/benchmarks/results)

## What can be tested?

`validate_terms()` compares the frozen prediction with a deletion on independent observations. `validate_rank()` tests Gaussian rank caps while allowing the directions to vary. An independent replicate must cover the same matrix or tensor positions. Set `control = "FWER"` to bound the probability of any false rejection or `control = "FDR"` to control the expected false discovery proportion. Choose the rule, weights and split in advance.

A positive `gain` favours retention. `confirmed` reports the decision for the stated null. Unknown nuisance parameters require a valid profile or likelihood upper bound. See the [inference guide](https://tomwenseleers.github.io/autoGTF/articles/validation.html) for the assumptions, including the limits of independent-cell likelihoods in biological data.

## Related models

[autoGMF](https://tomwenseleers.github.io/autoGMF/) fits matrices, [autoGTF](https://tomwenseleers.github.io/autoGTF/) fits tensors, and [autoGRRR](https://tomwenseleers.github.io/autoGRRR/) relates multivariate responses to predictors. Qualify shared function names with the package namespace if several packages are attached.

## Citation

Use `citation("autoGTF")` in R for the package citation. The [manuscript and source files](https://github.com/tomwenseleers/autoGTF/tree/main/autoGTF-paper) describe the method, assumptions and case studies.

## Acknowledgements

OpenAI Codex and Gemini assisted with code development and drafting the documentation. The author is responsible for the scientific claims and implementation.
