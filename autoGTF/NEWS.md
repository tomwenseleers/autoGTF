# autoGTF 0.3.0

* Added **Per-Mode Shape Constraints (`shape = c("none", "unimodal", "logconcave")`) & Zero-Copy Sparse COO/CSF `ordered_mode`**:
  * Per-mode exact $O(n_m)$ Stout prefix/suffix PAVA unimodal (`"unimodal"`) and exact $O(q)$ primal-dual active-set tridiagonal $\mathrm{LDL}^\top$ discrete log-concave / concave (`"logconcave"`) constraints across general order-$M$ CP/GCP/NTF/harmonised fits (e.g., 2D GC$\times$GC--MS with `shape = c("logconcave", "logconcave", "none")`) and 3-way `ordered_mode` PARAFAC.
  * Added Smith--Karypis Compressed Sparse Fiber containers (`csf_tensor()`, `as_csf_tensor()`, `as_coo_tensor()`, and `print.sparse_tensor()`).
  * Implemented a native zero-copy $O(\mathrm{nnz})$ C++17 sparse CSF `ordered_mode` engine (`tensor_sparse_ordered_sweep()`, `tensor_sparse_ordered_drop_delta()`) using exact Poisson factored zero-sum and Gaussian sparse MTTKRP/Gram identities, interval-colored bit-for-bit deterministic OpenMP sweeps, compact $O(n_c n_s)$ slice offsets (`materialize = FALSE`), and exact slice prediction via `predict(fit, indices = ...)`.
  * Benchmarked on an 88M-cell (`10,000 × 550 × 16`) trilinear GC/MS CSF tensor with **1,000 EMG compounds** (each absent in half of the 16 samples, 8,000 instances, 400 closely co-eluting within 2–5 scans; `29.2 MB` CSF vs. `671 MB` dense): all modes recover **998/1,000 compounds** (`99.9%` absent-sample specificity); under `ic = "support"`, `shape = c("unimodal", "none", "none")` cuts false positives by **76%** (`54 -> 13`, $F_1 = 0.9925$, `0.0%` multi-peak artefacts, `90.8 s`), while `shape = c("logconcave", "none", "none")` runs **2× faster** (`63.5 s` vs. `124.2 s`) with highest trace-peak cosine (`0.9992`) and full 88M-cell $R^2 = 0.99984$.
* Added **Cross-Suite Harmonised Families, Sparse COO Tensors, and Single-Tensor Count Thinning**:
  * Zero-Inflated Poisson (`gtf_zip()`), Zero-Inflated Negative Binomial (`gtf_zinb()` with EM $\theta$ profiling for multi-donor scRNA-seq tensors), mode-wise Overdispersed Dirichlet–Multinomial (`gtf_dm(mode)` via exact CRT-Poisson MM without pseudocounts), and outlier-robust Student-$t$ (`gtf_student_t()`).
  * Native coordinate-list sparse tensor support (`sparse_tensor(indices, values, dims, missing_as_na)`) and `Matrix::dgCMatrix` unpacking.
  * Single-tensor exact Poisson count thinning confirmation (`confirm_thinning()`) paired with `validate_terms()`.
* Added **Masked EM-HOOI** (`model = "tucker"` with native `NA` entries) for automatic multilinear-rank Tucker tensor completion via $\rho$-scaled unfolding screening, feasible core clamping ($r_m \le \prod_{l\neq m} r_l$), monotone EM-HOOI updates, and iterative masked-residual re-screening.
* Fixed missing-entry (`NA`) handling in compiled 3-way `ordered_mode` PARAFAC fits.
* Added a real 3-way longitudinal aquatic mesocosm benchmark (`vegan::pyrifos`, 12 ditches × 11 weeks × 75 taxa) and Masked EM-HOOI vs. CP tensor completion experiments, and rewrote the accompanying manuscript in JMLR format.
* Sparse validation now preserves contributions that the remaining directions cannot change. This can retain power under separation or a singular nuisance design. The `method` column identifies partial saturation.
* Count likelihood bounds now allow for rounding in the score near separation. A binomial group without a finite fitted logit can use the conservative saturated bound even when the computed score rounds to zero.
* `null = "subspace"` allows free amplitudes and nuisance covariates in log-Poisson, logit-binomial and log-negative-binomial deletion tests. `method` reports a conservative fallback if the likelihood cannot be certified.
* Tucker screening now reports the individual `unfolding_ranks` and feasible joint `ranks`. Predictions retain the supplied offset. Added a paired interferon example, a crossed-table solver check and an independent Gaussian rank experiment.
* Renamed `bestrankGTF` to `autoGTF`. Use `gtf()` to fit a model. The previous fitter name has been removed.
* Use `validate_terms()` on independent observations with `control = "FWER"` for weighted Bonferroni or `control = "FDR"` for weighted e-BH. Signed deletion gains accompany likelihood-ratio evidence. Composite nulls use a likelihood supremum or an upper bound. Quasi-likelihood fits provide descriptive results.
* Added `validate_rank()` for Gaussian rank caps with optional regression and nuisance designs. See the validation vignette for assumptions.
* Added `cp_error_bound()`, `cp_rank_lower()` and `tensor_prediction_threshold()`. The scalar crossing assumes fixed dimensions and code length.
* Added a reproducible case study and a vector figure on the package site.

# autoGTF 0.1.0

* Initial release of `autoGTF`: unified generalised exponential-family tensor factorisation for arbitrary order $M \ge 2$ with automatic rank selection in a single warm-started pass.
* Implemented compiled OpenMP-parallelised C++17 arbitrary-order cyclic scoring (`tensor_coordinate_sweep`) using left/right Kronecker factorisation with $O(Nk)$ per-sweep complexity, zero Khatri–Rao inversions, exact closed-form Gaussian HALS, self-bounded log-curvature one-step monotone Newton descent, safeguarded backtracking, and bit-for-bit thread determinism (`ncores` argument, default half of detected cores).
* Derived and implemented finite-sample Sudakov–Fernique and Borell–TIS random-tensor noise calibration (`tensor_component_price()`, `tensor_noise_edge()`), recovering exact Gavish–Donoho hard thresholding at $M = 2$ and providing optional OpenMP white-tensor Monte Carlo calibration (`null_draws`).
* Added native missing-entry (`NA`) support across CP, GCP, and Bregman NTF with an information-fraction slice guard preventing unobserved-corner spikes under block-structured missingness (e.g. fluorescence EEM Rayleigh scatter bands).
* Added automatic multilinear-rank Tucker / HOSVD / HOOI (`model = "tucker"`) with Bro–Smilde across-mode centring (`center`), mode-wise additive slab main effects (`main_effects`), mode-wise Kraft-coded $\ell_0$ sparsity (`sparse`), and compiled 3-way windowed ordered-mode nonnegative CP (`ordered_mode`) for simultaneous multi-sample GC/MS PARAFAC deconvolution.
* Added split-sample likelihood-ratio deletion confirmation tests (`validate_terms()`) supporting missing entries in held-out tensors.
