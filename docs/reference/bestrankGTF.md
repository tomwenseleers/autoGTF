# Unified Generalised Exponential-Family Tensor Factorisation with Automatic Best Rank Recovery

Fits low-rank tensor factorisations of arbitrary order \\M \ge 2\\ under
arbitrary exponential dispersion families, differentiable link
functions, and quasi-likelihoods while automatically recovering the
optimal rank (CP rank \\k\\, Tucker multilinear rank
\\(r_1,\dots,r_M)\\, or active sparse/nonnegative/localised component
count) in a single adaptive pass without cross-validation grids or cubic
\\O(k^3)\\ Khatri–Rao inversions.

## Usage

``` r
bestrankGTF(
  y,
  family = gaussian(),
  model = c("cp", "tucker"),
  nonnegative = FALSE,
  sparse = FALSE,
  max_rank = NULL,
  intercept = NULL,
  offset = NULL,
  trials = 1,
  dispersion = NULL,
  ic = c("prediction", "support", "bic", "chen_li"),
  alpha = 0.05,
  center = FALSE,
  main_effects = NULL,
  ordered_mode = NULL,
  scope = c("local", "global"),
  radius = 40L,
  peak_cutoff = 6,
  null_draws = 0L,
  sweeps = NULL,
  cycles = 2L,
  anchors = 3L,
  rounds = 1L,
  init = NULL,
  tol = 1e-06,
  ridge_guard = TRUE,
  materialize = NULL,
  compiled = TRUE,
  bounds = NULL,
  ncores = NULL
)
```

## Arguments

- y:

  Numeric array of order \\M \ge 2\\. Missing entries (`NA`) are
  supported natively on the CP/GCP/NTF path (treated as zero-weight
  cells).

- family:

  A scalar R GLM family object or constructor, or
  [`gtf_nb()`](https://tomwenseleers.github.io/bestrankGTF/reference/gtf_nb.md).

- model:

  Either `"cp"` (Canonical Polyadic / PARAFAC, default) or `"tucker"`
  (multilinear HOSVD/HOOI for complete Gaussian identity tensors).

- nonnegative:

  Logical; constrain all factor matrices to be nonnegative.

- sparse:

  Entrywise \\\ell_0\\ sparsity specification: `FALSE` for dense
  factors, `TRUE` for sparsity on all modes, a length-\\M\\ logical
  vector, or integer mode indices in `1..M`.

- max_rank:

  Positive integer search ceiling (or length-\\M\\ vector for
  `model = "tucker"`). Defaults to
  `min(20L, floor(prod(dims) / (2 * sum(dims))))` for general CP, `dims`
  for Tucker, or `ceiling(dims[ordered_mode] / 3)` for ordered-mode
  fits.

- intercept:

  Logical or `NULL`. Include a scalar intercept. Defaults to `TRUE` for
  non-Gaussian or non-identity CP fits without offsets or main effects,
  and `FALSE` for Gaussian identity and ordered fits.

- offset:

  Scalar or array matching `dim(y)` on the link scale (mean scale for
  ordered identity-link fits).

- trials:

  Positive integer binomial trial totals (scalar or matching array).

- dispersion:

  Positive dispersion scale \\\phi\\. If `NULL`, estimated automatically
  via balanced-matricisation spectral median (complete Gaussian) or a
  provisional pilot fit.

- ic:

  Information criterion: `"prediction"` (mean-tensor reconstruction
  error, matching Gavish–Donoho at \\M=2\\), `"support"` (component
  detection with Sudakov–Fernique / Borell–TIS or white-tensor Monte
  Carlo control), `"bic"`, or `"chen_li"`.

- alpha:

  Upper tail level in `(0, 1)` for `ic = "support"`.

- center:

  Bro–Smilde across-mode centring for signed Gaussian identity fits
  without missing values: `FALSE` (none), `TRUE` (mode 1), length-\\M\\
  logical vector, or integer mode indices.

- main_effects:

  Mode-wise additive slab intercepts \\\beta^{(m)}\_{i_m}\\ for
  arbitrary exponential-family CP fits: `NULL`/`FALSE` (none),
  length-\\M\\ logical vector, or integer mode indices.

- ordered_mode:

  Optional mode index in `1..3` for 3-way localised nonnegative
  identity-link CP (automatic-rank PARAFAC).

- scope:

  Penalty scope for `ordered_mode`: `"local"` (windowed) or `"global"`.

- radius:

  Half-width in slices along `ordered_mode` for local windows.

- peak_cutoff:

  Positive Pearson-score proposal threshold for ordered fits.

- null_draws:

  Number of white-Gaussian tensor Monte Carlo draws for empirical
  `ic = "support"` calibration (0 uses the analytic Sudakov–Fernique /
  Borell–TIS envelope).

- sweeps:

  Maximum joint cyclic refit passes per stage.

- cycles:

  Mode-update cycles per cyclic sweep.

- anchors:

  Number of additional starting directions in each birth step.

- rounds:

  Proposal rounds for `ordered_mode` fits.

- init:

  Optional starting list with `factors` (list of \\M\\ matrices),
  optional `d`, and optional scalar `a`.

- tol:

  Relative convergence tolerance.

- ridge_guard:

  Logical; reject border-rank collinear degeneracy swaps in
  unconstrained real CP (\\M \ge 3\\).

- materialize:

  Logical or `NULL`; store full reconstructed `eta` and `mu` arrays in
  the returned object.

- compiled:

  Logical; use compiled C++17 OpenMP kernels when available.

- bounds:

  Optional length-2 numeric predictor range `c(lo, hi)`.

- ncores:

  Positive integer number of OpenMP threads. Leave `NULL` to use
  `max(1L, round(parallel::detectCores() / 2))`.

## Value

An object of class `"bestrankGTF"`.

## Details

Five broad tensor factorisation families arise as special cases of one
Fisher-information penalised-deviance objective:

1.  **Gaussian CP & Multilinear Tucker / HOSVD / HOOI**:
    `family = gaussian("identity")` with `model = "cp"` (automatic CP
    rank via Sudakov–Fernique / white-tensor calibration) or
    `model = "tucker"` (automatic multilinear rank via unfolding
    Gavish–Donoho / Gordon–Bonferroni thresholds + HOOI), with optional
    Bro–Smilde across-mode centring (`center`).

2.  **Sparse CP & Tensor Biclustering / Co-clustering**: entrywise
    \\\ell_0\\ sparsity on any subset of modes via `sparse` (logical
    scalar, length-\\M\\ logical vector, or mode indices) with
    Kraft-coded combinatorial support penalties.

3.  **Generalised Exponential-Family CP (GCP) & Missing-Data Tensor
    Completion**: arbitrary exponential dispersion families or
    quasi-likelihoods—including Poisson CP (`poisson("log")`),
    Bernoulli/binomial logistic CP (`binomial("logit")`),
    negative-binomial CP
    ([`gtf_nb()`](https://tomwenseleers.github.io/bestrankGTF/reference/gtf_nb.md)),
    Gamma CP (`Gamma("log")`), and inverse-Gaussian CP—with optional
    additive mode main effects (`main_effects`), binomial `trials`,
    `offset`s, entrywise sparsity, and native missing-entry (`NA`)
    handling.

4.  **Nonnegative & Sparse Nonnegative Tensor Factorisation (NTF /
    Bregman NCP)**: `nonnegative = TRUE` under Euclidean (`gaussian`),
    generalised KL (`poisson("identity")`), Itakura–Saito
    (`Gamma("identity")`), negative-binomial
    (`gtf_nb(link = "identity")`), or logistic binary
    (`binomial("logit")`) losses, provably free of CP border-rank
    degeneracy.

5.  **Ordered-Mode Localised Nonnegative CP (Automatic-Rank PARAFAC)**:
    `ordered_mode = m` with `nonnegative = TRUE` on the identity link
    across 8 native exponential families for 3-way chromatographic or
    spatiotemporal tensors with localised overlapping profiles along
    mode `m`.
