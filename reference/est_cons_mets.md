# Stability of the performance metrics with the number of replicates

`est_cons_mets()` estimates the performance metrics from random subsets
of the replicates, to check whether the number of replicates suffices
for the metrics to be stable. All rules use the same replicates (they
share the noise, see
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)).

## Usage

``` r
est_cons_mets(
  mse,
  dat,
  mets = "all",
  sampleSizes = c(0.1, 0.25, 0.5, 0.75, 1),
  ...
)
```

## Arguments

- mse:

  MSE results, see
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- dat:

  Data list with reference points, see
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).

- mets:

  Metrics, see
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md).
  Default `"all"`.

- sampleSizes:

  Proportions of the replicates to sample. Default
  `c(0.1, 0.25, 0.5, 0.75, 1)`.

- ...:

  Further arguments of
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md).

## Value

A list with one element per sample size, each the output of
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
for that subset.
