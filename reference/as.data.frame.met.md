# Performance metrics as a data frame

Converts the result of
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
to a data frame with one row per rule and metric.

## Usage

``` r
# S3 method for class 'met'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  An object of class `"met"`, see
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md).

- row.names, optional:

  Not used.

- ...:

  Not used.

## Value

A data frame with the columns `hcr`, `metric`, `loCI`, `mu`, `upCI`,
`se` and `n`.
