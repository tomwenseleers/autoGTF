# Compute the noise edge for an order-M Gaussian tensor

Computes either the provable finite-sample Sudakov–Fernique / Borell–TIS
squared injective-norm envelope or a finite-sample white-tensor Monte
Carlo quantile using compiled OpenMP rank-1 alternating least squares.

## Usage

``` r
tensor_noise_edge(
  dims,
  alpha = 0.05,
  draws = 0L,
  n_starts = 4L,
  seed = 1L,
  ncores = NULL
)
```

## Arguments

- dims:

  Positive integer vector of mode dimensions \\(n_1,\dots,n_M)\\.

- alpha:

  Upper tail probability in `(0, 1)`.

- draws:

  Number of white-Gaussian tensor Monte Carlo draws. Zero returns the
  analytic Sudakov–Fernique / Borell–TIS envelope.

- n_starts:

  Number of random starts per Monte Carlo tensor.

- seed:

  Integer RNG seed for deterministic Monte Carlo calibration.

- ncores:

  Number of OpenMP threads (defaults to half the detected cores).

## Value

A list with `edge` (squared noise bulk edge), `support_threshold`
(squared upper-`alpha` quantile), and `draws` (vector of simulated
squared norms when `draws > 0`).
