# Distributions over replicates

`plot_iamse_boxplot()` compares the harvest control rules by the
distribution over replicates of a quantity averaged over years, by
default over the projection: one box per rule (median, quartiles,
whiskers to 1.5 times the interquartile range).

## Usage

``` r
plot_iamse_boxplot(
  dat,
  set,
  resMSE,
  quant = "CW",
  rel = FALSE,
  years = NULL,
  stat = mean,
  hcrs = NULL,
  cols = NULL,
  ylab = NULL,
  ylim = NULL,
  main = NULL,
  horizontal = FALSE
)
```

## Arguments

- dat, set, resMSE:

  Data, settings and result of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- quant:

  Quantity, see
  [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).
  Default `"CW"`.

- rel:

  Logical; relative to the reference points. Default `FALSE`.

- years:

  Years to average over. Default: the projection.

- stat:

  Function that summarises the years of a replicate. Default
  [`mean()`](https://rdrr.io/r/base/mean.html).

- hcrs:

  Names or positions of the rules to plot. Default: all.

- cols:

  Colours of all rules. Default
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

- ylab, ylim, main:

  Axis label, limits and title.

- horizontal:

  Logical; horizontal boxes. Default `FALSE`.

## Value

Invisibly, the values (replicates x rules).

## See also

[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md),
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
