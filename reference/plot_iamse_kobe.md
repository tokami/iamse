# Kobe plot of an MSE

`plot_iamse_kobe()` shows the stock status, \\B/B\_{MSY}\\ against
\\F/F\_{MSY}\\: the median trajectory of each harvest control rule over
the projection (a point marks its end) and, in navy, the historical
period. The quadrants are tinted: overfished and subject to overfishing
(top left), and neither (bottom right).

## Usage

``` r
plot_iamse_kobe(
  dat,
  set,
  resMSE,
  hcrs = NULL,
  hist = 10,
  cols = NULL,
  xlim = NULL,
  ylim = NULL,
  plot.legend = TRUE,
  leg.pos = "topright"
)
```

## Arguments

- dat, set, resMSE:

  Data, settings and result of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- hcrs:

  Names or positions of the rules to plot. Default: all.

- hist:

  Number of the last historical years to draw. Default `10`; `0` for
  none.

- cols:

  Colours of all rules. Default
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

- xlim, ylim:

  Axis limits.

- plot.legend:

  Logical; legend. Default `TRUE`.

- leg.pos:

  Legend position. Default `"topright"`.

## Value

Invisibly `NULL`.

## See also

[`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md),
[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md)
