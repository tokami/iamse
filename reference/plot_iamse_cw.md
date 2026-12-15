# Catch, biomass and fishing mortality of an MSE

Time series of catch (`plot_iamse_cw()`), total biomass
(`plot_iamse_b()`) and fishing mortality (`plot_iamse_f()`) for each
harvest control rule: median and 95% and 50% intervals over replicates.
They are
[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md)
with `quant = "CW"`, `"TSB"` and `"FM"`; see there for the further
arguments (`...`), e.g. `rel = TRUE` for catch / MSY, B / Bmsy and F /
Fmsy.

## Usage

``` r
plot_iamse_cw(
  dat,
  set,
  resMSE,
  trendline = FALSE,
  uncert = TRUE,
  med = TRUE,
  hcrs = NA,
  ylim = NULL,
  plot.legend = NULL,
  labs = NULL,
  cols = NULL,
  yaxt = "s",
  xaxt = "s",
  lty.trend = 3,
  leg.pos = "topleft",
  leg.ncol = 1,
  leg.cex = 0.85,
  leg.bg = NA,
  ylab = NULL,
  xlab = "Year",
  ...
)

plot_iamse_b(
  dat,
  set,
  resMSE,
  trendline = FALSE,
  uncert = TRUE,
  med = TRUE,
  hcrs = NA,
  ylim = NULL,
  plot.legend = NULL,
  labs = NULL,
  cols = NULL,
  yaxt = "s",
  xaxt = "s",
  lty.trend = 3,
  leg.pos = "topleft",
  leg.ncol = 1,
  leg.cex = 0.85,
  leg.bg = NA,
  ylab = NULL,
  xlab = "Year",
  ...
)

plot_iamse_f(
  dat,
  set,
  resMSE,
  trendline = FALSE,
  uncert = TRUE,
  med = TRUE,
  hcrs = NA,
  ylim = NULL,
  plot.legend = NULL,
  labs = NULL,
  cols = NULL,
  yaxt = "s",
  xaxt = "s",
  lty.trend = 3,
  leg.pos = "topleft",
  leg.ncol = 1,
  leg.cex = 0.85,
  leg.bg = NA,
  ylab = NULL,
  xlab = "Year",
  ...
)
```

## Arguments

- dat, set, resMSE:

  Data, settings and result of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- trendline:

  `TRUE` or numbers of replicates to draw as thin lines. Default
  `FALSE`.

- uncert:

  Logical; draw the intervals. Default `TRUE`.

- med:

  Logical; draw the median. Default `TRUE`.

- hcrs:

  Names or positions of the rules to plot. Default: all.

- ylim:

  Limits of the y axis.

- plot.legend:

  Logical; legend. Default `NULL`, see
  [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).

- labs, cols:

  Labels and colours of the rules.

- yaxt, xaxt:

  `"n"` suppresses the axis.

- lty.trend:

  Not used, kept for compatibility.

- leg.pos, leg.ncol, leg.cex, leg.bg:

  Legend position, columns, size and background.

- ylab, xlab:

  Axis labels.

- ...:

  Further arguments to
  [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).

## Value

Invisibly, the medians, see
[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).

## See also

[`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md),
[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md)

## Examples

``` r
# \donttest{
data(stocklist)
dat <- check_dat(stocklist$cod, verbose = FALSE)
set <- check_set()
set$nysim <- 10; set$nrep <- 10
set$noise$time$R <- c(0.5, 0.3, 1)
dat <- est_ref_levels(dat, set, stochastic = FALSE)
set$hcr <- list(def_hcr_ref(set. = set), def_hcr_ref(consF = "fmsy", set. = set))
res <- run_mse(dat, set, verbose = FALSE)
plot_iamse_b(dat, set, res)

plot_iamse_f(dat, set, res, rel = TRUE)

# }
```
