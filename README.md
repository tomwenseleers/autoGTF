# bestrankGTF

**Unified Generalised Exponential-Family Tensor Factorisation with Automatic Best Rank Recovery**

[Examples](https://tomwenseleers.github.io/bestrankGTF/articles/examples.html) · [Theory & Complexity](https://tomwenseleers.github.io/bestrankGTF/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/bestrankGTF/articles/benchmarks.html) · [Function Reference](https://tomwenseleers.github.io/bestrankGTF/reference/index.html) · [Changelog](https://tomwenseleers.github.io/bestrankGTF/news/index.html)

---

`bestrankGTF` unifies classical and generalised multi-way tensor factorisations of arbitrary order $M \ge 2$ under a single Fisher-information penalised-deviance framework, selecting the optimal rank (or multilinear rank tuple) automatically in one warm-started pass. The same function covers (1) Gaussian Canonical Polyadic (CP / PARAFAC) decomposition and multilinear Tucker / HOSVD / HOOI with optional Bro–Smilde across-mode centring, (2) sparse CP and tensor biclustering with entrywise $\ell_0$ support selection on any subset of modes, (3) generalised exponential-family CP (GCP) across arbitrary dispersion families, link functions, additive mode main effects, and missing-data tensor completion (`NA`), (4) dense and sparse nonnegative tensor factorisation (NTF) across Bregman divergences, and (5) ordered-mode localised additive nonnegative CP mixtures (automatic-rank 3-way PARAFAC).

Instead of $V$-fold cross-validation loops over candidate ranks $k = 1, \dots, K_{\max}$, heuristic core-consistency diagnostics (CORCONDIA), or $O(Nk^2 + k^3)$ Khatri–Rao normal-equation solves, `bestrankGTF` combines:

1. **Separate criteria for prediction and detection**: `ic = "prediction"` targets mean-tensor reconstruction error (reducing algebraically to exact Gavish–Donoho hard thresholding at $M = 2$ and approaching $2\sum_{m=1}^M n_m$ at high signal-to-noise ratio), while `ic = "support"` controls null overestimation via a provable finite-sample Sudakov–Fernique / Borell–TIS injective-norm envelope (with optional OpenMP white-tensor Monte Carlo calibration via `null_draws` and Kraft-coded sparsity).
2. **Mode-wise Fisher participation & native missing-data invariance**: signal-weighted Fisher participation ratios adjust effective mode dimensions for uneven information across counts, proportions, and missing observations (`NA` entries carry weight $w = 0$), paired with an information-fraction slice guard against unobserved-corner spikes under block-structured missingness.
3. **Linear-in-rank OpenMP C++17 computation**: left/right Kronecker factorisation delivers exact 1-D monotone Newton/Fisher cyclic updates costing $O(Nk)$ per sweep with zero Khatri–Rao inversions and bit-for-bit deterministic parallelism across CPU cores (`ncores` argument, default half of detected cores), alongside compiled windowed updates for 3-way ordered-mode PARAFAC.

---

## One Objective, Five Broad Families of Tensor Factorisations

For an order-$M$ tensor $\mathcal{Y} \in (\mathbb{R} \cup \{\mathrm{NA}\})^{n_1 \times \dots \times n_M}$ ($N = \prod_{m=1}^M n_m$) from any exponential dispersion family or quasi-likelihood with smooth inverse link $h = g^{-1}$, known offset $\mathcal{O}$, observation weights $w_{\mathbf{i}}$ ($w_{\mathbf{i}} = 0$ on missing `NA` cells), and optional additive mode-wise main effects $\beta^{(m)}_{i_m}$, `bestrankGTF()` models

$$\mu_{\mathbf{i}} = h(\eta_{\mathbf{i}}), \qquad \eta_{\mathbf{i}} = O_{\mathbf{i}} + c_0 + \sum_{m \in \mathcal{M}} \beta^{(m)}_{i_m} + \sum_{q=1}^{k} d_q \prod_{m=1}^{M} u^{(m)}_{i_m, q}, \qquad \|u^{(m)}_{\cdot, q}\|_2 = 1$$

and selects the active component set automatically by minimising the scaled unit deviance plus component-wise Fisher-information penalties:

$$Q_\bullet(\Theta) = \frac{1}{\phi}\sum_{\mathbf{i} \in \Omega} w_{\mathbf{i}}\, d\!\bigl(\mathcal{Y}_{\mathbf{i}},\, h(\eta_{\mathbf{i}})\bigr) + \sum_{q=1}^{k} Q_{\bullet, q}, \qquad \bullet \in \{\mathrm{pred}, \mathrm{sup}\}.$$

Five broad families of classical and modern tensor factorisations arise directly from the choice of noise distribution, link, centring, and constraints:

| Tensor Factorisation Family | Representative Special Cases | Key `bestrankGTF(Y, ...)` Arguments | Solver & Rank Selection |
|---|---|---|---|
| **1. Gaussian CP & Multilinear Tucker** | Standard CP / PARAFAC ($M \ge 2$), Bro–Smilde across-mode centred CP, automatic multilinear-rank Tucker / HOSVD / HOOI | `family = gaussian()` with `model = "cp"` or `"tucker"`; optional `center` (mode indices) | OpenMP C++17 $O(Nk)$ HALS + Sudakov–Fernique / MC IC, or unfolding spectral IC + HOOI |
| **2. Sparse CP & Tensor Biclustering** | Mode-sparse CP, tensor biclustering / co-clustering, sub-edge sparse tensor PCA | `family = gaussian()` with `sparse = TRUE`, logical vector, or mode indices | Exact $\ell_0$ Kraft-coded OpenMP C++17 cyclic + diagonal-screened starts |
| **3. Generalised Exponential-Family CP (GCP) & Completion** | Poisson CP (`poisson("log")`), Bernoulli / Binomial logistic CP (`binomial("logit")`), NB2 CP (`gtf_nb()`), Gamma & Inverse-Gaussian CP, missing-data tensor completion | Any EDF / quasi `family` + link; optional `main_effects`, `offset`, `trials`, `sparse`, and `NA` entries | OpenMP C++17 1-D Newton/Fisher ($O(Nk)$), 1-step monotone log-curvature descent |
| **4. Dense & Sparse Bregman NTF (NCP)** | Euclidean NTF (`gaussian()`), Generalised KL NTF (`poisson("identity")`), Itakura–Saito NTF (`Gamma("identity")`), NB2 NTF (`gtf_nb(link = "identity")`), Logistic Binary NTF (`binomial("logit")`) | `nonnegative = TRUE` with chosen `family` & link (plus `offset` for additive Poisson/Gamma/NB2); optional `sparse` and `NA` | Projected 1-D OpenMP C++17 cyclic (provably free of border-rank degeneracy) |
| **5. Ordered-Mode Localised CP (3-Way PARAFAC)** | Simultaneous multi-sample GC/MS and LC/MS deconvolution with sparse contiguous elution windows across 8 native variance families | `ordered_mode = m, nonnegative = TRUE` on identity link, `scope = "local"\|"global"`, `radius` | Compiled OpenMP windowed 3-way updates + TIC quiet-scan baseline & peak merges |

---

## Selected Results Across Benchmarks and Applications

### 1. Random-Tensor Noise Edge, Null Control, Gaussian CP, and Sparse CP

![White-tensor injective norm edge, null control, Gaussian CP SNR sweep, and Sparse CP below the dense edge](bestrankGTF/man/figures/fig1_edge_and_snr.png)

- **Exact finite-sample noise calibration ($M = 2, 3, 4$)**: Across 9 balanced and rectangular tensor shapes, the empirical white-tensor rank-1 norm stays tightly below the Sudakov–Fernique envelope $\sum_m \sqrt{n_m}$ and Borell–TIS 95% bound. Across 120 pure white-noise tensors, analytic `prediction` and `support` achieve **0.0%** false positives and white-tensor Monte Carlo `support` averages **3.3%** ($\le 5\%$), whereas naive tensor Chen–Li overfits **77%–100%** of moderate 3-way and 4-way nulls.
- **3-way Gaussian CP ($20 \times 22 \times 24$, true $k = 3$)**: At weak amplitude $d_0 = 14$, `prediction` lowers MSE over 3-fold CV (`0.0322` vs `0.0384`) and white-tensor MC `support` reaches **93.3%** exact rank recovery (`100%` at $d_0 \ge 18$), while BIC stays at `0%` through $d_0 = 22$. On 3-way multilinear Tucker ($25 \times 20 \times 30$, rank $(3, 2, 4)$), both `prediction` and `support` achieve **20/20** exact null and **20/20** exact signal recovery (vs `0/20` for BIC).
- **Sparse CP below the dense edge ($24 \times 50 \times 50$, 12% nonzero modes 2–3)**: Strictly below the dense Sudakov–Fernique edge ($d_{\mathrm{SF}} = 19.04$) at $d_0 = 17$, dense CP collapses (`0%` exact, $R^2 = 0.05$) whereas Kraft-coded sparse CP recovers **91.7%** exact rank with $R^2 = 0.81$ (**5× lower MSE**).

### 2. Twelve Exponential-Family GCP & Bregman NTF Models and Missing-Data Completion

![12 exponential-family GCP and Bregman NTF models and missing-data tensor completion](bestrankGTF/man/figures/fig2_families_and_completion.png)

- **Multi-family recovery (216 tensors across 12 families)**: **72/72 (100%)** exact null recovery and **143/144 (99.3%)** exact signal rank recovery across Gaussian ($M = 3, 4$), Centred CP, Poisson-log (with and without additive mode main effects), Binomial-logit, Bernoulli-logit, auto-$\theta$ NB2-log, Gamma-log, Euclidean NTF, Poisson-KL NTF, and Itakura–Saito Gamma NTF, all in **0.12–0.46 s** per tensor.
- **Missing-data tensor completion (`0%–60%` `NA`, 144 tensors)**: **100% exact rank recovery** across Gaussian CP, Poisson-log GCP, and Poisson-KL NTF all the way to **60% missing entries**, achieving held-out completion $R^2 = 0.920$ (Gaussian CP), $0.848$ (Poisson-log GCP), and **$0.992$** (Poisson-KL NTF) at 60% missingness.

### 3. Multi-Sample 3-Way GC/MS Simultaneous PARAFAC & Fluorescence EEM Spectroscopy

![3-way GC/MS simultaneous PARAFAC and Fluorescence EEM with masked Rayleigh scatter](bestrankGTF/man/figures/fig3_applications.png)

- **Multi-sample 3-way GC/MS simultaneous PARAFAC** ($12 \text{ samples} \times 1{,}200 \text{ scans} \times 100 \text{ m/z} = 1.44\text{M cells}$, 60 asymmetric co-eluting compounds): recovers **60/60 exact compounds** (`100%` recall, `100%` precision), spectral cosine **`1.0000`**, multi-sample quantification correlation **`r = 0.9999`**, and tensor reconstruction **`R2 = 0.9999`** in **`24.8 s`** (8 OpenMP threads).
- **3-way Fluorescence EEM with physical scatter masking** ($30 \text{ samples} \times 45 \text{ emission} \times 30 \text{ excitation}$, `22.7%` Rayleigh and second-order scatter masked as `NA`): recovers exact **$k = 4$ fluorophores** in **`0.77 s`**, with emission/excitation cosines **`0.9990 / 0.9994`**, sample concentration correlation **`r = 0.9991`**, overall **`R2 = 0.9992`**, and masked-band **`R2 = 0.9271`**.

### 4. OpenMP Multi-Core Scaling (Bit-for-Bit Deterministic)

![OpenMP multi-core runtime and speedup](bestrankGTF/man/figures/fig4_scaling.png)

All compiled C++17 kernels preserve identical thread-independent summation order (`max |diff| = 0` and identical selected rank $k$ across 1–8 threads), reaching **`3.83×`** speedup on Poisson-KL NTF (`14.39 s → 3.76 s`) and **`3.64×`** on Itakura–Saito Gamma NTF (`13.53 s → 3.72 s`) at 8 threads.

---

## Information Criteria

| Criterion (`ic = ...`) | Goal | Theoretical Property | Practical Role |
|---|---|---|---|
| `"prediction"` (default) | Minimise mean-tensor Bregman / Frobenius risk | Exact **Gavish–Donoho** equivalence at $M = 2$; Mallows $C_p$ limit $2(\sum_m a_m + C)$ at high SNR | Best overall reconstruction across CP, GCP, NTF, and Tucker |
| `"support"` | Detect true components & active supports | Finite-sample $\mathbb{P}(\hat{k} > 0 \mid \text{null}) \le \alpha$ via Sudakov–Fernique + Borell–TIS (or white-tensor MC via `null_draws`) | Higher detection power on weak signals (`93.3%` exact at $d_0=14$ with `null_draws = 39`) |
| `"bic"` | Classical Bayesian information criterion | $(\sum_m s_m - (M-1))\log|\Omega| + 2C$ | Conservative reference baseline (tends to underfit weak/moderate signals) |
| `"chen_li"` | Matrix Chen–Li analogue | $\max_m(s_m)\log(\prod_{\ell \ne m^*} s_\ell) + 2C$ | Reference baseline demonstrating why matrix-style penalties under-penalise moderate order-$M$ tensors |

---

## Installation

The R package lives in the `bestrankGTF` subdirectory and requires a C++17 toolchain:

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/bestrankGTF", subdir = "bestrankGTF")
```

---

## Quick Start

```r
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

---

## Citation

If you use `bestrankGTF` in your research, please cite:

> Wenseleers, T. (2026). *Unified Generalised Exponential-Family Tensor Factorisation with Automatic Best Rank Recovery*. R package version 0.1.0, https://tomwenseleers.github.io/bestrankGTF/.

You can also retrieve the BibTeX entry directly in R via `citation("bestrankGTF")`.

---

## Acknowledgements

OpenAI Codex, using GPT-6.3 Astra and GPT-6.2 Sol, and Gemini 4 Neon were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
