# autoGTF

**One unified order-$M$ exponential-family tensor factorisation framework with automatic CP and multilinear Tucker rank selection, Masked EM-HOOI tensor completion, multi-cut unfolding certificates, and split-sample universal inference**

[Examples](https://tomwenseleers.github.io/autoGTF/articles/examples.html) · [Theory](https://tomwenseleers.github.io/autoGTF/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/autoGTF/articles/benchmarks.html) · [Inference](https://tomwenseleers.github.io/autoGTF/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGTF/reference/index.html) · [JMLR Paper (PDF)](https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf)

---

## Why `autoGTF`? One Statistical Framework for Multi-Way Data

Multi-way arrays (tensors) arise naturally across genomics (*genes × donors × cell types*), longitudinal community ecology (*sites × sampling dates × taxa*), and chemometrics (*samples × retention scans × mass channels*, or *samples × emission × excitation*). Flattening a tensor discards multi-way structure and destroys Kruskal uniqueness, while naive matrix rank penalties commit **77–100% false positives** on white-noise tensors.

`autoGTF::gtf()` unifies **CP/PARAFAC**, **sparse tensor co-clustering**, **12-family Generalised CP (GCP)**, **Bregman Nonnegative Tensor Factorisation (NTF)**, **ordered 3-way GC/MS PARAFAC**, and **complete + Masked EM-HOOI multilinear Tucker completion** inside one random-tensor calibrated penalised-deviance objective (Sudakov–Fernique / Borell–TIS spectral edge $E_0 = (\sum_m \sqrt{a_m})^2$) and a linear-in-rank $O(Nk)$ OpenMP C++17 Kronecker solver (zero $O(k^3)$ Khatri–Rao inversions):

| Tensor Family | Special Cases Unified | One-Line `gtf()` Call | Scientific Domains |
|---|---|---|---|
| **1. Gaussian CP / PARAFAC** | Order-$M$ automatic CP with Bro–Smilde centring (`center`) or mode `main_effects` | `gtf(Y, ic = "prediction")` | Multi-donor scRNA-seq, neuroimaging, spatio-temporal data |
| **2. Complete & Masked EM-HOOI Tucker** | Automatic multilinear rank $(r_1,\dots,r_M)$ with feasible core $r_m \le \prod_{l\neq m} r_l$ and native `NA` completion | `gtf(Y_with_NA, model = "tucker")` | Multi-way imputation, missing field surveys, tensor denoising |
| **3. Sparse CP & Co-Clustering** | Mode-wise $\ell_0$ Kraft-coded sparsity on any mode subset (`sparse`) | `gtf(Y, sparse = c(FALSE, TRUE, TRUE))` | Localised multi-tissue gene modules, ecological hotspots |
| **4. Generalised Exponential-Family CP (GCP)** | Poisson, NB2 (`gtf_nb()`), Binomial/Bernoulli logit, Gamma, IG + `main_effects`, `offset`, `NA` | `gtf(Y, poisson("log"), main_effects = 3)` | Ecological count cubes, binary interaction networks, omics |
| **5. Bregman Nonnegative Tensor Factorisation** | Euclidean, KL/I-divergence, Itakura–Saito, NB2, binary logit NTF | `gtf(Y, poisson("identity"), nonnegative = TRUE)` | Fluorescence EEM with Rayleigh scatter masks, ecological guilds |
| **6. Ordered & Shape-Constrained 3-Way PARAFAC** | Dense or zero-copy $O(\mathrm{nnz})$ sparse COO/CSF 3-way mixtures + per-mode exact unimodal / log-concave shape constraints (`shape`) | `gtf(csf_Y, poisson("identity"), nonnegative = TRUE, ordered_mode = 1, shape = c("logconcave", "none", "none"))` | 88M-cell multi-sample GC/MS & LC/MS (`10,000 × 550 × 16`), 2D GC×GC–MS |
| **7. Harmonised Families & Sparse COO/CSF Tensors** | ZIP/ZINB (`gtf_zinb()`), mode-wise DM (`gtf_dm()`), Student-$t$ (`gtf_student_t()`), COO `sparse_tensor()`, CSF `csf_tensor()`, and `confirm_thinning()` | `gtf(Y, gtf_zinb())` / `gtf(as_csf_tensor(Y))` | Multi-donor scRNA-seq dropout, longitudinal DM microbiomes, sparse cubes |

---

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  c("autoGTF", "RSpectra"),
  repos = c("https://tomwenseleers.github.io/autoGTF",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoGTF)
```

**autoGTF 0.3.0** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoGTF/bin/windows/contrib/4.5/autoGTF_0.3.0.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoGTF/bin/windows/contrib/4.6/autoGTF_0.3.0.zip) · [Source](https://tomwenseleers.github.io/autoGTF/src/contrib/autoGTF_0.3.0.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages(c("remotes", "RSpectra"))
remotes::install_github("tomwenseleers/autoGTF", subdir = "autoGTF")
```

---

## Showcase 1: Ecological Multi-Way Tensors & Masked EM-HOOI Tucker Completion

In longitudinal community ecology and ecotoxicology, monitoring produces 3-way tensors of *sites × sampling dates × taxa* that frequently suffer from both sporadic taxon counts and **entire missing field surveys**.

On the classic aquatic mesocosm dataset `vegan::pyrifos` (12 experimental ditches × 11 sampling weeks × 75 aquatic invertebrate taxa, 55.7% zeros), unsupervised `autoGTF` recovers the chlorpyrifos insecticide dose gradient across ditches at **$|r| = 0.945$** alongside the sharp post-treatment crash-and-recovery trajectory without ever seeing dose labels! In 5-fold completion holding out either 20% random observations or **entire missing ditch-week surveys** (all 75 taxa absent simultaneously), **Masked EM-HOOI Tucker** achieves held-out $R^2 = \mathbf{0.664 / 0.665}$ (matching Nonnegative CP `0.667 / 0.650`) and beats week×species means (`0.596 / 0.595`). On simulated $(3, 2, 4)$ Tucker tensors, Masked EM-HOOI recovers the **exact multilinear rank tuple in 100% of runs up to 40% missingness** while running **5–10× faster** than automatic CP (`0.04–0.08 s`).

![Masked EM-HOOI Tucker Completion and Real 3-Way Ecological Mesocosm Analysis](autoGTF/man/figures/eco_tensor_tucker.png)

```r
library(autoGTF)
set.seed(1)

# Automatic multilinear-rank Masked EM-HOOI Tucker completion (30% missing)
Y_na <- Y_tucker
mask <- sample.int(length(Y_na), round(0.30 * length(Y_na)))
Y_na[mask] <- NA

fit_tucker <- gtf(Y_na, model = "tucker", ic = "prediction")
fit_tucker$ranks   # automatically recovered feasible multilinear rank (r1, r2, r3)
cor(predict(fit_tucker)[mask], Y_tucker[mask])^2

# 3-way ecological mesocosm with species main effects (no dose labels needed)
fit_eco <- gtf(pyrifos_tensor, main_effects = 3L, ic = "prediction")
```

---

## Showcase 2: Analytical Chemistry — 60-Peak Co-Eluting 3-Way GC/MS & Rayleigh-Masked EEM

* **Simultaneous 3-way GC/MS PARAFAC:** Across a $12\text{ samples} \times 1{,}200\text{ scans} \times 100\text{ mass channels}$ Poisson ion-count tensor (`1.44 million` entries) containing 60 asymmetric compounds (including 12 closely co-eluting pairs separated by just 5 scans), `gtf(ordered_mode = 2, nonnegative = TRUE, family = poisson("identity"))` resolves **all 60/60 compounds in 24.8 s** (8 threads) with **mean spectral cosine 0.99999** and **abundance correlation $r = 0.99985$**!
* **1,000-compound 88M-cell zero-copy sparse CSF GC/MS & shape constraints (`10,000 × 550 × 16`, each compound absent in half of the 16 samples, 8,000 compound–sample instances, 400 closely co-eluting within 2–5 scans):** Stored natively as a `29.2 MB` `csf_tensor()` (vs. `671 MB` dense, `nnz = 2.09M`, 2.38% nonzero), all modes recover **998/1,000 compounds (`99.8%` recall, `99.9%` absent-sample specificity)**. Under `ic = "support"`, `shape = c("unimodal", "none", "none")` cuts false positives by **76%** (`54 → 13`, $F_1 = \mathbf{0.9925}$, co-eluting cosine `0.9991`, sample abundance $r = 0.9992$, `0.59%` median area error, `0.0%` multi-peak artefacts, `90.8 s` on 6 threads), while `shape = c("logconcave", "none", "none")` runs **2× faster** than unconstrained (`63.5 s` vs. `124.2 s`) with the highest trace-peak cosine (`0.9992`) and full 88M-cell $R^2 = \mathbf{0.99984}$ (`0.0%` multi-peak artefacts).
* **Fluorescence EEM with 22.7% structured Rayleigh scatter mask:** Nonnegative Gaussian CP (`nonnegative = TRUE`) automatically recovers **all 4/4 fluorophores in 0.77 s**, achieving overall $R^2 = \mathbf{0.9992}$ and imputing the masked scatter bands at **$R^2 = 0.9271$**.

![1,000-Compound 88M-Cell Sparse CSF GC/MS Shape-Constraint Benchmark](autoGTF/man/figures/gcms_shape_1000.png)

![60-Peak 3-Way GC/MS PARAFAC Deconvolution and Rayleigh-Masked Fluorescence EEM](autoGTF/man/figures/fig3_applications.png)

---

## Showcase 3: Multi-Donor Single-Cell Genomics, Exact Certificates & OpenMP Scaling

* **Paired multi-donor interferon-$\beta$ scRNA-seq (Kang et al., 1,000 genes × 8 donors × 6 immune cell types):** Automatically separates pan-lineage interferon programmes (*IFIT1*) from monocyte-specific chemokines (*CXCL10*), enforces the exact feasible Tucker core $(12, 3, 4)$ from raw mode screens $(13, 3, 4)$, and matches the 6,000-parameter gene×cell-type mean within `0.002` RMSE using 8 shared trilinear programmes for unseen donors.
* **Linear-in-rank $O(Nk)$ Kronecker OpenMP scaling:** Replacing $O(k^3)$ Khatri–Rao solves with Left/Right Kronecker sweeps delivers up to **3.83× deterministic OpenMP speedups** (1→8 cores) across Poisson-KL NTF, Gamma Itakura–Saito NTF, Poisson-log GCP, and ordered GC/MS PARAFAC.
* **Exact multi-cut unfolding certificates & split-sample universal inference:** Because tensor CP rank is NP-hard and subject to border-rank degeneracy, `cp_error_bound()` and `cp_rank_lower()` exploit every matrix unfolding cut to certify deterministic lower bounds valid on the border-rank closure (verified to machine precision on Feng's exact 4-way crossed-identity tensor!), powering exact finite-sample FWER/FDR control in `validate_terms()` and `validate_rank()`.

![Linear-in-Rank O(Nk) OpenMP Multithreading Speedups Across Tensor Families](autoGTF/man/figures/fig4_scaling.png)

```r
library(autoGTF)
set.seed(329)
signal <- outer(outer(rnorm(12), rnorm(10)), rnorm(8))
train  <- signal + rnorm(length(signal))
val    <- signal + rnorm(length(signal))

fit <- gtf(train, dispersion = 1, ic = "prediction")
cp_error_bound(train, 0:3)                                       # multi-cut unfolding lower bound
validate_terms(fit, val, null = "subspace", control = "FWER")    # exact finite-sample FWER
validate_rank(val, predict(fit), ranks = 0:2, dispersion = 1)    # composite CP rank-cap test
```

---

## Showcase 4: Harmonised Multi-Way Families, Sparse COO Tensors & Count Thinning

* **3-Way ZINB scRNA-seq (`gtf_zinb()`, `gtf_zip()`):** Nails exact 35% technical dropout (`pi0 = 0.35`) and recovers the latent multi-way expression tensor at `r = 0.9835` in `0.41 s`.
* **3-Way Mode-Wise Dirichlet–Multinomial (`gtf_dm(mode = 3)`):** Pseudocount-free longitudinal microbiome tensor factorisation (`simplex r = 0.9684` in `0.11 s`) via exact CRT-Poisson MM.
* **Outlier-Robust Student-$t$ (`gtf_student_t(4)`) & Sparse COO Tensors (`sparse_tensor()`):** Recovers exact signal under 6% gross spikes (`r = 0.9994`, exact $\widehat k = 1$ in `0.02 s`) and completes coordinate-list sparse tensors (`r = 0.9998` in `0.06 s`).
* **Single-tensor Poisson count thinning (`confirm_thinning()`):** Exact finite-sample FWER/FDR validation of CP components from a single count tensor without an external replicate.

## The Unified Five-Package Suite

* **[autoGMF](https://tomwenseleers.github.io/autoGMF/)** — Unsupervised two-way exponential-family matrix factorisation, mixed-type GLRMs, sparse PCA, compositional GLM-PCA, Bregman/simplex/archetypal NMF, ordered mixtures, and matrix completion.
* **[autoGTF](https://tomwenseleers.github.io/autoGTF/)** — Order-$M$ exponential-family tensor factorisation (CP/PARAFAC, sparse CP, sparse COO tensors, NTF, ordered 3-way PARAFAC, and complete/masked EM-HOOI Tucker completion).
* **[autoGRRR](https://tomwenseleers.github.io/autoGRRR/)** — Supervised exponential-family reduced-rank regression, constrained & partial ordination, $q > n$ sparse/ridge multi-omics, discriminant analysis, phylogenetic GLS RRR, and missing-response completion.
* **[autoSelect](https://tomwenseleers.github.io/autoSelect/)** — Unified best subset and best subset of groups selection across GLMs, phylogenetic GLS, clustered/phylogenetic GEEs, and sparse deconvolution with selective and universal inference.
* **[autoCluster](https://tomwenseleers.github.io/autoCluster/)** — Exponential-family mixture clustering, sparse feature-selecting clustering, Latent Block Model co-clustering, and Bregman hierarchical channel aggregation unified as constrained matrix factorisation.

## Citation

Run `citation("autoGTF")` in R, or cite the accompanying JMLR preprint: [autoGTF.pdf](https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf) ([LaTeX source](https://github.com/tomwenseleers/autoGTF/tree/main/autoGTF-paper/source)).

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
