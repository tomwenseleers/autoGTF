# Negative-binomial family with optional pilot size estimation

Negative-binomial family with optional pilot size estimation

## Usage

``` r
gtf_nb(theta = NULL, link = "log")
```

## Arguments

- theta:

  Positive NB2 size parameter. Leave `NULL` to estimate one common size
  parameter from a provisional pilot fit.

- link:

  Link function accepted by
  [`negative.binomial`](https://rdrr.io/pkg/MASS/man/negative.binomial.html).

## Value

An ordinary GLM family object tagged for use in
[`bestrankGTF`](https://tomwenseleers.github.io/bestrankGTF/reference/bestrankGTF.md).
