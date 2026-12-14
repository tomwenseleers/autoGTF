# Calculate the penalty for retaining a rank-one tensor component

Evaluates the adaptive prediction-risk or component-support penalty for
a single rank-one order-\\M\\ tensor component of squared Fisher
strength `strength`. For matrices (\\M = 2\\), `ic = "prediction"`
reduces algebraically to Gavish–Donoho optimal hard thresholding and
`ic = "support"` reduces to Gordon–Davidson–Szarek white-Wishart
control. For arbitrary tensor order \\M \ge 2\\, both criteria
generalise directly via the Sudakov–Fernique injective-norm edge \\E_0 =
(\sum\_{m=1}^M \sqrt{a_m})^2\\ and mode-wise Fisher participation
fractions.

## Usage

``` r
tensor_component_price(
  dims,
  strength,
  ic = c("prediction", "support"),
  fractions = NULL,
  code = 0,
  alpha = 0.05,
  null_edge = NULL
)
```

## Arguments

- dims:

  Numeric vector of positive mode dimensions \\(s_1,\dots,s_M)\\ (or an
  \\M \times k\\ matrix with one column per component).

- strength:

  Numeric vector of squared Fisher strengths \\S_q \ge 0\\.

- ic:

  Either `"prediction"` or `"support"`.

- fractions:

  Optional \\M \times k\\ matrix (or length-\\M\\ vector) of mode-wise
  Fisher participation fractions in `(0, 1]`. Defaults to 1.

- code:

  Nonnegative natural-log combinatorial support code length(s).

- alpha:

  Upper tail probability in `(0, 1)` for `"support"`.

- null_edge:

  Optional positive scalar replacing the analytic noise bulk edge (e.g.
  from
  [`tensor_noise_edge`](https://tomwenseleers.github.io/bestrankGTF/reference/tensor_noise_edge.md)
  with `draws > 0`).

## Value

A data frame with `strength`, `df` (sum of effective mode dimensions),
`edge`, `code`, and `component` penalty.
