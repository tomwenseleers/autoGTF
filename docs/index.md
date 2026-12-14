# bestrankGTF — Unified Generalised Exponential-Family Tensor Factorisation with Automatic Best Rank Recovery

`bestrankGTF` brings five major classes of low-rank tensor
factorisations into a single Fisher-information penalised deviance
framework with automatic best rank recovery: (1) Gaussian Canonical
Polyadic (CP / PARAFAC) decomposition and multilinear Tucker / HOSVD /
HOOI with optional Bro–Smilde across-mode centring, (2) sparse CP and
tensor biclustering with entrywise \ell_0 support selection on any
subset of modes, (3) generalised exponential-family CP (GCP) across
arbitrary dispersion families, link functions, additive mode main
effects, and missing entries (`NA` tensor completion), (4) dense and
sparse nonnegative tensor factorisation (NTF) across Bregman divergences
(Euclidean, generalised Kullback–Leibler, Itakura–Saito,
negative-binomial, and binary logistic), and (5) ordered-mode localised
additive nonnegative CP mixtures (automatic-rank 3-way PARAFAC) for
multi-sample chromatographic and spatiotemporal tensors.

Instead of grid-searching ranks via V-fold cross-validation or solving
cubic O(k^3) Khatri–Rao systems, `bestrankGTF` selects the optimal rank
(or multilinear rank tuple) in a single warm-started pass using compiled
OpenMP C++17 linear-in-rank 1-D cyclic Fisher/Newton updates.

## Mathematical Overview

For an order-M response tensor \mathcal{Y} \in \mathbb{R}^{n_1 \times
\dots \times n_M} (optionally with missing entries `NA` given weight w =
0) from an exponential dispersion family with inverse link h and
dispersion \phi, the CP linear predictor is

\eta\_{i_1 \dots i_M} = O\_{i_1 \dots i_M} + c_0 + \sum\_{m \in
\mathcal{M}} \beta^{(m)}\_{i_m} + \sum\_{q=1}^{k} d_q \prod\_{m=1}^{M}
u^{(m)}\_{i_m, q}, \qquad \\u^{(m)}\_{\cdot, q}\\\_2 = 1.

Two calibrated criteria separate mean-tensor reconstruction from
component detection:

- **Prediction risk (`ic = "prediction"`)**: combines the mode-wise
  Fisher-information degrees of freedom d_1 = \sum\_{m=1}^M a_m with the
  Sudakov–Fernique injective-norm edge E_0 = (\sum\_{m=1}^M
  \sqrt{a_m})^2 and excess coupling R_0 = E_0 - d_1: Q\_{\mathrm{pred}}
  = 2\\\left(d_1 + \frac{R_0^2}{2\tau} + C\right), \qquad \tau =
  \frac{g + \sqrt{\max(0, g^2 - R_0^2)}}{2}, \quad g = \max(R_0, S -
  d_1), where S is the component’s squared Fisher strength and C =
  \sum\_{m \in \mathcal{S}}(\log n_m + \log\binom{n_m}{s_m}) is the
  Kraft code for sparse modes. At M = 2, this reduces algebraically to
  Gavish–Donoho optimal hard thresholding; for any M \ge 2 and large S,
  it approaches 2(d_1 + C).
- **Component & support recovery (`ic = "support"`)**: uses the
  finite-sample Sudakov–Fernique + Borell–TIS bound Q\_{\mathrm{sup}} =
  \left(\sum\_{m=1}^{M} \sqrt{a_m} + \sqrt{2(C +
  \log(1/\alpha))}\right)^2, which guarantees \mathbb{P}(\hat{k} \> 0
  \mid \text{null}) \le \alpha for every order M \ge 2 and arbitrary
  rectangular shape (n_1,\dots,n_M). Tighter empirical calibration
  tailored to the exact tensor shape is also available via OpenMP
  white-tensor Monte Carlo (`null_draws = 39`).

## Five Unified Tensor Factorisation Families

| Family | Key Arguments | Representative Special Cases |
|:---|:---|:---|
| **1. Gaussian CP & Multilinear Tucker** | `family = gaussian()`, `model = "cp"` or `"tucker"`, `center` | CP / PARAFAC (M \ge 2), Bro–Smilde centred CP, automatic multilinear-rank HOSVD / HOOI |
| **2. Sparse CP & Tensor Biclustering** | `sparse = TRUE`, logical vector, or mode indices | Mode-sparse CP, tensor biclustering / co-clustering, high-dimensional spike detection below the dense edge |
| **3. Generalised Exponential-Family CP (GCP)** | Arbitrary `family` / [`gtf_nb()`](https://tomwenseleers.github.io/bestrankGTF/reference/gtf_nb.md), `main_effects`, `trials`, `NA` | Poisson CP, Bernoulli / Binomial logistic CP, NB2 CP (auto \theta), Gamma CP, missing-data tensor completion |
| **4. Dense & Sparse Bregman NTF** | `nonnegative = TRUE` + EDF/link + optional `sparse` | Euclidean NTF, generalised KL / Poisson NTF, Itakura–Saito / Gamma NTF, NB2 NTF, binary NTF |
| **5. Ordered-Mode Localised CP (PARAFAC)** | `ordered_mode = m`, `nonnegative = TRUE`, identity link | Multi-sample 3-way GC/MS & LC/MS deconvolution across 8 native exponential families |

## Key Verified Benchmarks

- **Null Calibration (M = 2, 3, 4)**: 0.0% false positives across 120
  pure white-noise tensors for analytic `prediction` and `support`, and
  3.3% (\le 5\\) for white-tensor MC `support`, whereas naive tensor
  Chen–Li overfits 77%–100% of moderate 3-way and 4-way nulls.
- **12 Exponential-Family GCP & Bregman NTF Models**: 72/72 (100%) exact
  nulls and 143/144 (99.3%) exact signal rank recovery across Gaussian
  (M=3,4), Centred CP, Poisson-log (with and without main effects),
  Binomial, Bernoulli, NB2 (auto \theta), Gamma-log, Euclidean NTF,
  Poisson-KL NTF, and Itakura–Saito Gamma NTF (0.12–0.46\text{ s} per
  tensor).
- **Sparse CP Below the Dense Edge (`24 x 50 x 50`)**: at amplitude d_0
  = 17 (below the dense Sudakov–Fernique edge 19.04), dense CP fails
  (0\\ exact, R^2 = 0.05) while Kraft-coded sparse CP recovers exact
  rank 91.7\\ of the time with R^2 = 0.81.
- **Missing-Data Tensor Completion (`0%`–`60%` `NA`)**: 100% exact rank
  recovery across Gaussian CP, Poisson-log GCP, and Poisson-KL NTF up to
  60% missing entries, achieving held-out R^2 = 0.920 (Gaussian), 0.848
  (Poisson-log), and 0.992 (Poisson-KL NTF) at 60% missingness.
- **Multi-Sample 3-Way GC/MS Simultaneous PARAFAC (`12 x 1200 x 100`,
  1.44M cells, 60 overlapping compounds)**: exact 60/60 compound recall
  and precision, spectral cosine 1.0000, sample quantification r =
  0.9999, reconstruction R^2 = 0.9999 in 24.8\text{ s} (8 OpenMP
  threads).
- **Fluorescence EEM Spectroscopy with Masked Rayleigh Scatter
  (`30 x 45 x 30`, 22.7% `NA`)**: exact 4/4 fluorophores in 0.77\text{
  s}, emission/excitation cosines 0.9990 / 0.9994, overall R^2 = 0.9992,
  and masked-region R^2 = 0.9271.
- **OpenMP Multithreading**: bit-for-bit identical results across thread
  counts (`max |diff| = 0`), with up to 3.83\times speedup at 8 threads
  on Poisson-KL and Itakura–Saito NTF.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("tomwenseleers/bestrankGTF", subdir = "bestrankGTF")
```

## Quick Start

``` r

library(bestrankGTF)

# 1. 3-way Gaussian CP with automatic rank selection
fit_cp <- bestrankGTF(Y_gauss, ic = "prediction")

# 2. Automatic multilinear-rank Tucker / HOSVD / HOOI
fit_tuck <- bestrankGTF(Y_gauss, model = "tucker", ic = "prediction")

# 3. Sparse CP (sparse loadings on modes 2 and 3)
fit_sp <- bestrankGTF(Y_gauss, sparse = c(2L, 3L), ic = "prediction")

# 4. Poisson-log GCP with additive mode-1 main effects and missing values (NA)
fit_pois <- bestrankGTF(Y_counts_with_NA, family = poisson("log"),
                        main_effects = 1L, ic = "prediction")

# 5. Itakura-Saito Gamma NTF
fit_is <- bestrankGTF(Y_pos, family = Gamma("identity"),
                      nonnegative = TRUE, offset = 0.5, ic = "prediction")

# 6. 3-way multi-sample GC/MS simultaneous PARAFAC (ordered mode 2 = retention scans)
fit_gc <- bestrankGTF(Y_gcms, family = poisson("identity"), nonnegative = TRUE,
                      ordered_mode = 2L, radius = 16L, ic = "prediction")

# 7. Independent split-sample confirmation test
validate_terms(fit_cp, Y_heldout)
```

## Citation

If you use `bestrankGTF` in your research, please cite:

> Wenseleers, T. (2026). *Unified Generalised Exponential-Family Tensor
> Factorisation with Automatic Best Rank Recovery*. R package version
> 0.1.0, <https://tomwenseleers.github.io/bestrankGTF/>.

You can also retrieve the BibTeX entry directly in R via
`citation("bestrankGTF")`.

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon
were used to optimize and refactor code and help draft the
documentation. The key ideas and methodological decisions are the
authors’ own, and the authors take full responsibility for the work
presented here.
