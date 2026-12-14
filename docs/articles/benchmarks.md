# Benchmarks & Applications

All results below are generated directly by the reproducible scripts in
`benchmarks/` (`01_null_and_edge.R` through `05_make_figures.R`) and
verified by `benchmarks/check_results.R`.

## 1. White-Tensor Noise Edge, Null Control, Gaussian CP, and Sparse CP

![White-tensor noise edge, null control, Gaussian CP recovery, and
Sparse CP below the dense edge](figures/fig1_edge_and_snr.png)

White-tensor noise edge, null control, Gaussian CP recovery, and Sparse
CP below the dense edge

- Across 9 balanced and rectangular tensor shapes of order M = 2, 3, 4,
  the empirical rank-1 norm stays tightly below the analytic
  Sudakov–Fernique and Borell–TIS bounds.
- Under pure white noise (120 tensors across 4 shapes), analytic
  `prediction` and `support` achieve **0.0%** false positives and
  white-tensor Monte Carlo `support` averages **3.3%** (\le 5\\),
  whereas naive tensor Chen–Li overestimates 77%–100% of moderate 3-way
  and 4-way nulls.
- On 3-way Gaussian CP (20 \times 22 \times 24, true k = 3),
  `prediction` matches or improves on 3-fold CV while `support` with
  white-tensor Monte Carlo reaches **93.3%** exact recovery even at weak
  amplitude d_0 = 14.
- On high-dimensional Sparse CP (24 \times 50 \times 50, 12% nonzero
  loadings on modes 2–3), Kraft-coded sparsity detects components
  strictly below the dense Sudakov–Fernique edge (91.7\\ exact and R^2 =
  0.81 at d_0 = 17, where dense CP gets 0\\ exact and R^2 = 0.05).
- On multilinear Tucker (25 \times 20 \times 30, true rank (3, 2, 4)),
  both `prediction` and `support` achieve **100%** exact recovery on
  null and signal tensors (20/20 each), whereas BIC misses all signal
  tensors (0/20).

## 2. Twelve Exponential-Family GCP & Bregman NTF Models and Missing-Data Completion

![12 exponential-family GCP & Bregman NTF models and missing-data tensor
completion](figures/fig2_families_and_completion.png)

12 exponential-family GCP & Bregman NTF models and missing-data tensor
completion

- Across 12 exponential-family GCP and Bregman NTF models (Gaussian
  M=3,4, centred CP, Poisson-log with and without additive mode main
  effects, Binomial-logit, Bernoulli-logit, auto-\theta NB2-log,
  Gamma-log, Euclidean NTF, Poisson-KL NTF, and Itakura–Saito Gamma
  NTF), `bestrankGTF` achieves **72/72 (100%)** exact null recovery and
  **143/144 (99.3%)** exact signal rank recovery in 0.12–0.46\text{ s}
  per tensor.
- Under missing-data tensor completion from 0% to 60% `NA` entries,
  Gaussian CP, Poisson-log GCP, and Poisson-KL NTF maintain **100%**
  exact rank recovery across all 144 replicates, with held-out R^2 =
  0.920 (Gaussian), 0.848 (Poisson-log), and 0.992 (Poisson-KL NTF) even
  at 60% missingness.

## 3. Multi-Sample 3-Way GC/MS PARAFAC & Fluorescence EEM Spectroscopy

![3-way GC/MS simultaneous PARAFAC and Fluorescence EEM with masked
Rayleigh scatter](figures/fig3_applications.png)

3-way GC/MS simultaneous PARAFAC and Fluorescence EEM with masked
Rayleigh scatter

- **3-Way Multi-Sample GC/MS Simultaneous PARAFAC** (12 \text{ samples}
  \times 1{,}200 \text{ scans} \times 100 \text{ m/z} = 1.44\text{M
  cells}, 60 overlapping co-eluting compounds): recovers **60/60** exact
  compounds (100% recall, 100% precision), spectral cosine 1.0000,
  multi-sample abundance correlation r = 0.9999, and overall R^2 =
  0.9999 in 24.8\text{ s} (8 OpenMP threads).
- **3-Way Fluorescence EEM with Physical Scatter Masking** (30 \text{
  samples} \times 45 \text{ emission} \times 30 \text{ excitation},
  22.7% Rayleigh and second-order scatter masked as `NA`): recovers
  exact k = 4 fluorophores in 0.77\text{ s} with emission/excitation
  cosines 0.9990 / 0.9994, sample concentration correlation r = 0.9991,
  overall R^2 = 0.9992, and masked-region R^2 = 0.9271.

## 4. OpenMP Multi-Core Scaling

![OpenMP multi-core runtime and speedup](figures/fig4_scaling.png)

OpenMP multi-core runtime and speedup

All OpenMP kernels preserve exact thread-independent summation order
(`max |diff| = 0` across 1–8 threads), delivering up to **3.83\times**
speedup on Poisson-KL NTF and **3.64\times** on Itakura–Saito Gamma NTF
at 8 threads.
