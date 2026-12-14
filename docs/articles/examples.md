# Examples & Workflows

`bestrankGTF` fits five broad classes of low-rank tensor factorisations
with automatic rank recovery through one unified function,
[`bestrankGTF()`](https://tomwenseleers.github.io/bestrankGTF/reference/bestrankGTF.md).
Below are self-contained examples covering each class.

## 1. Gaussian CP & Multilinear Tucker / HOSVD / HOOI

``` r

library(bestrankGTF)
set.seed(1)

# Simulate a 3-way rank-3 Gaussian CP tensor (18 x 20 x 22)
dims <- c(18L, 20L, 22L)
U <- lapply(dims, function(n) { M <- matrix(rnorm(n * 3L), n, 3L); sweep(M, 2L, sqrt(colSums(M^2)), "/") })
S <- array(0, dim = dims)
d_true <- c(38, 32, 27)
for (q in 1:3) S <- S + d_true[q] * outer(outer(U[[1]][, q], U[[2]][, q]), U[[3]][, q])
Y <- S + array(rnorm(length(S)), dim = dims)

fit_cp <- bestrankGTF(Y, ic = "prediction", ncores = 2L)
fit_cp
#> bestrankGTF  CP | gaussian / identity | dims = 18 x 20 x 22
#> 3 components | prediction | compiled Fisher CP
#> Scaled deviance 7447.31  penalty 409.0987  criterion 7856.409

# Multilinear Tucker / HOSVD / HOOI with automatic multilinear rank (r1, r2, r3)
fit_tuck <- bestrankGTF(Y, model = "tucker", ic = "prediction")
fit_tuck
#> bestrankGTF  TUCKER | gaussian / identity | dims = 18 x 20 x 22
#> Multilinear rank (2, 2, 3) | prediction | HOSVD/HOOI
#> Scaled deviance 8077.67  penalty 274  criterion 8351.67
```

## 2. Sparse CP & Tensor Biclustering

Setting `sparse` to a logical vector or mode indices applies entrywise
\ell_0 selection with Kraft-coded combinatorial support penalties:

``` r

set.seed(2)
dims_s <- c(20L, 35L, 35L)
Us <- lapply(seq_along(dims_s), function(m) {
  M <- matrix(0, dims_s[m], 3L)
  for (q in 1:3) {
    idx <- if (m == 1L) seq_len(dims_s[m]) else sample.int(dims_s[m], 6L)
    M[idx, q] <- rnorm(length(idx))
  }
  sweep(M, 2L, sqrt(colSums(M^2)), "/")
})
Ss <- array(0, dim = dims_s)
for (q in 1:3) Ss <- Ss + 25 * outer(outer(Us[[1]][, q], Us[[2]][, q]), Us[[3]][, q])
Ys <- Ss + array(rnorm(length(Ss)), dim = dims_s)

fit_sp <- bestrankGTF(Ys, sparse = c(2L, 3L), ic = "prediction", ncores = 2L)
summary(fit_sp)
#> bestrankGTF  CP | gaussian / identity | dims = 20 x 35 x 35
#> 3 components | prediction | compiled Fisher CP
#> Scaled deviance 23898.44  penalty 368.9269  criterion 24267.37
#> Dispersion: 1.04406 (spectral)  | OpenMP threads: 2 
#>  component weight nnz_m1 nnz_m2 nnz_m3 strength penalty
#>          1  26.13     20      3      4    654.0   110.1
#>          2  25.41     20      5      5    618.5   129.2
#>          3  24.53     20      5      5    576.4   129.6
```

## 3. Generalised Exponential-Family CP (GCP) & Missing-Data Completion

Missing entries (`NA`) are handled natively as zero-weight cells in the
C++17 coordinate updates and Fisher-information calibration:

``` r

set.seed(3)
eta_p <- 1.2 + S / 2.2
Yp <- array(rpois(length(eta_p), exp(eta_p)), dim = dims)
mask <- sample.int(length(Yp), round(0.25 * length(Yp)))
Yp_na <- Yp
Yp_na[mask] <- NA

fit_p <- bestrankGTF(Yp_na, family = poisson("log"), ic = "prediction", ncores = 2L)
fit_p
#> bestrankGTF  CP | poisson / log | dims = 18 x 20 x 22
#> 3 components | prediction | compiled Fisher CP | 25.0% missing
#> Scaled deviance 6301.542  penalty 447.8031  criterion 6749.345
cat("Held-out linear predictor correlation:", round(cor(eta_p[mask], fit_p$eta[mask]), 4), "\n")
#> Held-out linear predictor correlation: 0.94
```

## 4. Bregman Nonnegative Tensor Factorisation (NTF)

Setting `nonnegative = TRUE` selects Euclidean (`gaussian`), generalised
KL (`poisson("identity")`), Itakura–Saito (`Gamma("identity")`),
negative-binomial (`gtf_nb(link = "identity")`), or binary logistic
(`binomial("logit")`) NTF:

``` r

set.seed(4)
Un <- lapply(dims, function(n) {
  M <- matrix(runif(n * 3L, 0.05, 1), n, 3L)
  sweep(M, 2L, sqrt(colSums(M^2)), "/")
})
mu_n <- array(0.5, dim = dims)
for (q in 1:3) mu_n <- mu_n + c(360, 310, 260)[q] * outer(outer(Un[[1]][, q], Un[[2]][, q]), Un[[3]][, q])
Y_kl <- array(rpois(length(mu_n), mu_n), dim = dims)

fit_kl <- bestrankGTF(Y_kl, family = poisson("identity"), nonnegative = TRUE,
                      offset = 0.5, ic = "prediction", ncores = 2L)
fit_kl
#> bestrankGTF  CP | poisson / identity | dims = 18 x 20 x 22
#> 3 components | prediction | compiled Fisher CP
#> Scaled deviance 8137.494  penalty 360.2649  criterion 8497.759
```

## 5. Ordered-Mode 3-Way PARAFAC & Independent Confirmation

For multi-sample chromatographic or temporal tensors, `ordered_mode`
fits localised contiguous profiles along the ordered axis while sharing
sparse spectra and nonnegative sample scores jointly across all samples:

``` r

set.seed(5)
nt <- 120L; nc <- 20L; ns <- 5L; K <- 8L
apices <- round(seq(12, 108, length.out = K))
mu_gc <- array(0.5, dim = c(ns, nt, nc))
for (q in seq_len(K)) {
  tq <- exp(-0.5 * ((seq_len(nt) - apices[q]) / 2.5)^2); tq[tq < 1e-3] <- 0
  cq <- rep(0, nc); cq[sample.int(nc, 4L)] <- runif(4L, 25, 65)
  sq <- runif(ns, 0.6, 1.8)
  mu_gc <- mu_gc + array(as.numeric(outer(as.numeric(outer(sq, tq)), cq)), dim = c(ns, nt, nc))
}
Y_gc <- array(rpois(length(mu_gc), mu_gc), dim = c(ns, nt, nc))

fit_gc <- bestrankGTF(Y_gc, family = poisson("identity"), nonnegative = TRUE,
                      ordered_mode = 2L, radius = 12L, ic = "prediction", ncores = 2L)
fit_gc
#> bestrankGTF  CP | poisson / identity | dims = 5 x 120 x 20
#> 8 components | prediction | compiled ordered CP
#> Scaled deviance 14630.93  penalty 990.7196  criterion 15621.65
```

Independent split-sample deletion tests confirm retained components
without post-selection optimism:

``` r

Y_val <- S + array(rnorm(length(S)), dim = dims)
validate_terms(fit_cp, Y_val)
#>   component   weight deviance_drop df       p_value        p_holm confirmed
#> 1         1 39.60022     1339.4297  1 3.052705e-293 9.158116e-293      TRUE
#> 2         2 33.01450      894.1806  1 1.806707e-196 3.613414e-196      TRUE
#> 3         3 27.04820      642.5921  1 9.124066e-142 9.124066e-142      TRUE
```
