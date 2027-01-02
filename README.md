# autoGTF

**One unified order-$M$ exponential-family tensor factorisation framework with automatic CP and multilinear Tucker rank selection, Masked EM-HOOI tensor completion, multi-cut unfolding certificates, and split-sample universal inference**

[Examples](https://tomwenseleers.github.io/autoGTF/articles/examples.html) · [Theory](https://tomwenseleers.github.io/autoGTF/articles/theory.html) · [Benchmarks](https://tomwenseleers.github.io/autoGTF/articles/benchmarks.html) · [Inference](https://tomwenseleers.github.io/autoGTF/articles/validation.html) · [Reference](https://tomwenseleers.github.io/autoGTF/reference/index.html) · [Preliminary Draft (PDF)](https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf)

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
| **8. Native Complex-Valued Tensors (CP & Tucker)** | Order-$M$ `complex` CP (OpenMP $O(Nk)$ Kronecker sweeps, mixed real/nonneg/shape modes, modulus $\ell_0$ sparsity, Complex Student-$t$), Complete & Masked EM-HOOI Complex Tucker, and complex split-sample `validate_terms()` | `gtf(Y_complex, nonnegative = c(F, F, T))` / `gtf(Y_complex, model = "tucker")` | 64-ch human EEG Hermitian CSD tensors, complex MRI/NMR spectroscopy, bioacoustics |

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

### Optional Cross-Platform GPU Acceleration (`gpu = TRUE / "auto"`) & HPC Threading

`gtf()` supports optional **OpenCL 1.2+ GPU acceleration** (`gpu = FALSE` default, `gpu = TRUE`, or `gpu = "auto"` for large dense CP/GCP/NTF tensors) with **zero compile-time GPU SDK**, **zero extra R package dependencies**, and **automatic CPU fallback** whenever no GPU is available:

- **Windows:** Works out of the box with standard NVIDIA GeForce/RTX, AMD Radeon, or Intel Arc/Iris graphics drivers (`OpenCL.dll` in `System32`). No CUDA toolkit or Visual Studio is required.
- **Linux (including HPC clusters such as KU Leuven VSC `wICE`/`mindwell`):** Requires the system OpenCL ICD loader (`ocl-icd-libopencl1`) and your vendor's ICD runtime (`nvidia-opencl-icd` / `rocm-opencl-runtime` / `intel-opencl-icd` / `mesa-opencl-icd`). On VSC GPU nodes, `/usr/lib64/libOpenCL.so.1` and `/etc/OpenCL/vendors/nvidia.icd` are preinstalled system-wide (and `$EBROOTCUDA/lib64/libOpenCL.so.1` is also probed automatically).
- **macOS:** Uses the preinstalled system `OpenCL.framework`—no extra driver installation needed.
- **Check locally or on a cluster:** Run `autoGTF::gpu_available()` and `autoGTF::gpu_info()`.
- **Cluster CPU & BLAS threading:** `autoGTF` automatically respects `SLURM_CPUS_PER_TASK`, `OMP_NUM_THREADS`, `PBS_NUM_PPN`, and Linux cgroup quotas and coordinates FlexiBLAS, OpenBLAS, oneMKL, and BLIS threads dynamically at runtime.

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

## Showcase 2: Per-Mode Shape Constraints & 1,000-Compound 88M-Cell Sparse CSF GC/MS

Any subset of tensor modes can be constrained to exact $O(n_m)$ **unimodal** (`"unimodal"`, Stout prefix/suffix PAVA) or exact $O(q)$ **discrete log-concave / concave** (`"logconcave"`, primal–dual active-set tridiagonal $\mathrm{LDL}^\top$) profiles across both general CP/GCP/NTF (e.g. 2D GC×GC–MS with `shape = c("logconcave", "logconcave", "none")`) and dense or **zero-copy $O(\mathrm{nnz})$ sparse COO/CSF** `ordered_mode` PARAFAC (`sparse_tensor()`, `csf_tensor()`).

On a strictly trilinear **`10,000` scans × `550` $m/z$ channels × `16` samples** Poisson GC/MS tensor (**`88.0M` cells**, `671 MB` dense) containing **`1,000` asymmetric EMG compounds** (each absent in half of the 16 samples, `8,000` instances, `400` closely co-eluting within 2–5 scans, `250` trace peaks), storing the cube natively as a `csf_tensor()` uses just **`29.2 MB` RAM** (`nnz = 2.09M`, 2.38% nonzero) and fits with zero dense allocation (`materialize = FALSE`):

| Criterion (`ic`) | Elution `shape` | Time (6 thr) | $\widehat{k}$ | Matched / 1,000 | FP | $F_1$ | Co-Eluting Cos | Trace Cos | Full 88M $R^2$ | Multi-Peak Artefacts |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `support` | `none` | 124.2 s | 1,052 | 998 | 54 | 0.9727 | 0.9975 | 0.9981 | 0.99984 | 4.4% |
| `support` | `unimodal` | 90.8 s | **1,011** | 998 | **13** | **0.9925** | **0.9991** | 0.9992 | 0.99971 | **0.0%** |
| `support` | `logconcave` | **63.5 s** | 1,051 | 998 | 53 | 0.9732 | 0.9989 | **0.9992** | **0.99984** | **0.0%** |

All modes recover **998/1,000 compounds (`99.8%` recall)** with **`99.9%` absent-sample specificity**. Enforcing shape constraints eliminates all multi-peak artefacts (`4.4% → 0.0%`) and cuts elution-profile error on co-eluting and trace peaks by **60–65%**; `shape = "unimodal"` cuts false positives by **76%** ($F_1 = \mathbf{0.9925}$, `0.59%` median area error), while `shape = "logconcave"` runs **2× faster** (`63.5 s` vs. `124.2 s`) with exact 88M-cell $R^2 = \mathbf{0.99984}$.

![1,000-Compound 88M-Cell Sparse CSF GC/MS Shape-Constraint Benchmark](autoGTF/man/figures/gcms_shape_1000.png)

```r
library(autoGTF)

# (A) Zero-copy 88M-cell sparse CSF 3-way GC/MS with unimodal or log-concave elution profiles
csf_gc <- csf_tensor(indices, counts, dims = c(10000L, 550L, 16L))  # 29.2 MB vs 671 MB dense!
fit_uni <- gtf(csf_gc, family = poisson("identity"), nonnegative = TRUE,
               ordered_mode = 1L, shape = c("unimodal", "none", "none"),
               ic = "support", radius = 15L, materialize = FALSE, ncores = 6L)
fit_lc  <- gtf(csf_gc, family = poisson("identity"), nonnegative = TRUE,
               ordered_mode = 1L, shape = c("logconcave", "none", "none"),
               ic = "support", radius = 15L, materialize = FALSE, ncores = 6L)
predict(fit_uni, indices = list(4000:4035, 1:50, 1:16))  # reconstruct any scan slice on demand

# (B) 3-way 2D GCxGC-MS (GC1 x GC2 x m/z): double log-concave elution modes + free mass spectra
fit_2d <- gtf(Y_gcxgc, family = poisson("identity"), nonnegative = TRUE,
              shape = c("logconcave", "logconcave", "none"))
```

* **60-peak co-eluting 3-way GC/MS PARAFAC & Rayleigh-masked fluorescence EEM:** On $12 \times 1{,}200 \times 100$ dense GC/MS (`1.44M` entries, 12 co-eluting pairs separated by 5 scans), `ordered_mode = 2` resolves **all 60/60 compounds in 24.8 s** (mean spectral cosine `0.99999`, abundance $r = 0.99985$). On $30 \times 45 \times 30$ fluorescence EEM with 22.7% structured Rayleigh scatter masked as `NA`, nonnegative Gaussian CP recovers **all 4/4 fluorophores in 0.77 s** (overall $R^2 = \mathbf{0.9992}$, masked-band $R^2 = \mathbf{0.9271}$).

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

## Showcase 5: Native Complex-Valued Tensors — Real 64-Channel Human EEG, Complex NMR & Cocktail-Party Unmixing

`gtf()` natively factorises arbitrary-order $M \ge 2$ R `complex` arrays via compiled OpenMP $O(Nk)$ Left/Right Kronecker sweeps (`model = "cp"`) and Complex HOSVD/HOOI & Masked EM-HOOI (`model = "tucker"`) with $\beta = 2$ complex Sudakov–Fernique calibration, per-mode real/nonnegative/shape constraints, phase-invariant modulus $\ell_0$ sparsity, Complex Student-$t$/Huber IRLS for impulsive artefact rejection, and exact complex split-sample universal inference (`validate_terms()`):

* **Real 64-Channel Human EEG Hermitian Cross-Spectral Density (`eegkitdata::eegdata`, `64 × 64 × 18`):** Trained on trials 1–2 and evaluated on held-out trials 3–4, mixed-mode **Complex `autoGTF` CP** (`nonnegative = c(FALSE, FALSE, TRUE)`, `sparse = c(TRUE, TRUE, FALSE)`) isolates physiological Delta/Theta and $10\text{ Hz}$ Alpha bands, achieves the best held-out CSD NRMSE (`0.398` vs. `0.404` `rTensor` Re/Im and `0.465` power-only CP) and highest inter-electrode imaginary phase-lag recovery (**`r = 0.673`** vs. `0.000` for power-only `RcppML` NMF), confirms **6/6 networks** via held-out universal inference (FWER `0.05`, $p < 10^{-300}$), and distinguishes Alcoholic vs. Control occipital phase coherence at **`AUC = 0.780`**.
* **Complex Tensor Completion & Artefact Robustness:** Complex Masked EM-HOOI Tucker (`model = "tucker"`) and Complex Student-$t$ CP (`gtf_student_t(4)`) recover exact multi-way phase structure under missing slices (`NA`) and impulsive sensor spikes, while companion [`autoGMF::complex_nmf()`](https://tomwenseleers.github.io/autoGMF/reference/complex_nmf.html) solves multi-microphone cocktail-party unmixing (automatically inferring the exact number of vocalising species/sources).

![Real 64-Channel Human EEG Complex CSD, Unphased Complex NMR, and Cocktail-Party Benchmarks](autoGTF/man/figures/fig_complex_gtf.png)

```r
library(autoGTF)

# (A) Complex 3-way EEG Cross-Spectral Density (sparse complex scalp + nonnegative freqs)
fit_eeg <- gtf(CSD_train, model = "cp", nonnegative = c(FALSE, FALSE, TRUE),
               sparse = c(TRUE, TRUE, FALSE), ic = "prediction", ncores = 8L)
validate_terms(fit_eeg, CSD_val, control = "FWER", alpha = 0.05)

# (B) Robust Complex Student-t CP and Complex Masked EM-HOOI Tucker completion
fit_rob <- gtf(Y_eeg_artefacts, family = gtf_student_t(4), ic = "prediction")
fit_tk  <- gtf(Y_complex_with_na, model = "tucker", ic = "prediction")
```

---

## The Unified `auto`-Suite

* **[autoGMF](https://tomwenseleers.github.io/autoGMF/)** — Unsupervised two-way exponential-family matrix factorisation, mixed-type GLRMs, sparse PCA, compositional GLM-PCA, Bregman/simplex/archetypal NMF, ordered mixtures, and matrix completion.
* **[autoGTF](https://tomwenseleers.github.io/autoGTF/)** — Order-$M$ exponential-family tensor factorisation (CP/PARAFAC, sparse CP, sparse COO tensors, NTF, ordered 3-way PARAFAC, and complete/masked EM-HOOI Tucker completion).
* **[autoGRRR](https://tomwenseleers.github.io/autoGRRR/)** — Supervised exponential-family reduced-rank regression, constrained & partial ordination, $q > n$ sparse/ridge multi-omics, discriminant analysis, phylogenetic GLS RRR, and missing-response completion.
* **[autoGLM](https://tomwenseleers.github.io/autoGLM/)** — Unified best subset and best subset of groups selection across GLMs, GLMMs, phylogenetic GLS/GLMMs, clustered/phylogenetic GEEs, and sparse deconvolution with selective and universal inference.
* **[autoCluster](https://tomwenseleers.github.io/autoCluster/)** — Exponential-family mixture clustering, sparse feature-selecting clustering, Latent Block Model co-clustering, and Bregman hierarchical channel aggregation unified as constrained matrix factorisation.

## Citation

To cite **autoGTF** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoGTF")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoGTF/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoGTF: Generalised Tensor Factorisation with Automatic Rank Selection*. R package version 0.3.0, <https://tomwenseleers.github.io/autoGTF/>.

```bibtex
@Manual{autogtf_pkg,
  title  = {autoGTF: Generalised Tensor Factorisation with Automatic Rank Selection},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.3.0},
  url    = {https://tomwenseleers.github.io/autoGTF/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoGTF: A Unified Exponential-Family Tensor Factorisation Framework with Automatic Rank Selection, Tensor Completion, and Universal Inference*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf>.

```bibtex
@Misc{autogtf_paper,
  title        = {autoGTF: A Unified Exponential-Family Tensor Factorisation Framework with Automatic Rank Selection, Tensor Completion, and Universal Inference},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoGTF/blob/main/autoGTF-paper/autoGTF.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.