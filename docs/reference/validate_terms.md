# Split-sample likelihood-ratio deletion tests for fitted tensor components

Evaluates each retained rank-one CP component on an independent held-out
tensor `y` (of matching dimensions, optionally with missing `NA`
entries) by computing the exact held-out deviance increase when that
component is removed, yielding a distribution-free confirmation test
free of post-selection optimism.

## Usage

``` r
validate_terms(object, y, trials = NULL, offset = NULL, alpha = 0.05)
```

## Arguments

- object:

  A fitted `bestrankGTF` object (`model = "cp"`).

- y:

  Held-out numeric array of the same dimensions as the training tensor.
  Missing values (`NA`) are ignored automatically.

- trials:

  Optional binomial trial totals (scalar or matching array). Defaults to
  `object$trials`.

- offset:

  Optional offset tensor on the link scale. Defaults to `object$offset`.

- alpha:

  Significance level for Holm-adjusted confirmation flags.

## Value

A data frame with one row per component giving `component`, `weight`
(\\d_q\\), `deviance_drop` (scaled deviance increase upon deletion),
`df`, `p_value`, `p_holm`, and `confirmed`.
