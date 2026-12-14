# Reconstruct fitted values or linear predictors from a bestrankGTF object

Reconstruct fitted values or linear predictors from a bestrankGTF object

## Usage

``` r
# S3 method for class 'bestrankGTF'
predict(object, indices = NULL, type = c("response", "link"), ...)
```

## Arguments

- object:

  A fitted `bestrankGTF` object.

- indices:

  Optional list of length \\M\\ specifying index subsets along each mode
  (use `NULL` elements to include all indices in that mode).

- type:

  Either `"response"` (fitted means) or `"link"` (linear predictors).

- ...:

  Reserved for S3 compatibility.

## Value

A numeric array of reconstructed values.
