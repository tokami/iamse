# Production curves

`plot_iamse_prod()` draws the production curves estimated by
[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md):
surplus production against total biomass, the median and, for stochastic
curves, the interval over replicates. One curve for each combination of
time-varying processes, labelled by its years; a point marks MSY and a
cross \\B\_{lim}\\.

## Usage

``` r
plot_iamse_prod(prod, cols = NULL, labs = NULL, leg.pos = "topright")
```

## Arguments

- prod:

  Result of
  [`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md).

- cols:

  Colours of the curves. Default
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

- labs:

  Labels of the curves. Default: their years.

- leg.pos:

  Legend position. Default `"topright"`.

## Value

Invisibly `NULL`.

## See also

[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md)
