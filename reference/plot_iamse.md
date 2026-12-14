# Overview of an MSE

`plot_iamse()` draws several time series of an MSE one above the other
with a common time axis and a single legend: by default fishing
mortality, catch and total biomass, see
[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).

## Usage

``` r
plot_iamse(
  dat,
  set,
  resMSE,
  what = c("FM", "CW", "TSB"),
  rel = FALSE,
  hcrs = NULL,
  ...
)
```

## Arguments

- dat, set, resMSE:

  Data, settings and result of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- what:

  Quantities, see `quant` in
  [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md).
  Default `c("FM", "CW", "TSB")`.

- rel:

  Logical; relative to the reference points. Default `FALSE`.

- hcrs:

  Names or positions of the rules to plot. Default: all.

- ...:

  Further arguments to
  [`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md),
  e.g. `bands` or `cols`.

## Value

Invisibly `NULL`. The graphical parameters are restored.

## See also

[`plot_iamse_ts()`](https://tokami.github.io/iamse/reference/plot_iamse_ts.md),
[`plot_iamse_kobe()`](https://tokami.github.io/iamse/reference/plot_iamse_kobe.md),
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md)

## Examples

``` r
# \donttest{
data(stocklist)
dat <- check_dat(stocklist$mlh, verbose = FALSE)
set <- check_set()
set$nysim <- 10; set$nrep <- 10
set$noise$time$R <- c(0.5, 0.3, 1)
dat <- est_ref_levels(dat, set, stochastic = FALSE)
set$hcr <- list(def_hcr_ref(set. = set),
                def_hcr_ref(consF = "fmsy", set. = set),
                def_hcr_ref(fracFmsy = 0.5, set. = set))
res <- run_mse(dat, set, verbose = FALSE)
plot_iamse(dat, set, res)

plot_iamse(dat, set, res, rel = TRUE)

# }
```
