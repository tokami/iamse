# Conditions of the operating model in the projection

By default, the projection keeps the conditions of the last historical
year: its natural mortality, selectivity, weight at age and
stock-recruitment parameters, and its reference points. `add_future()`
sets other conditions for the projection years, e.g. a scenario of
increasing natural mortality or decreasing weight at age. Each given
input is extended to `dat$ny + nyears` years; the years after that keep
the conditions of the last of them.

Call it after
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
and before
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md):
the reference points are then estimated for the future conditions as
well, and `dat$ref` gets a row for each projection year with its own
conditions.
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) uses
them in the projection, so that the rules that use the true reference
points
([`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md),
[`def_hcr_escape()`](https://tokami.github.io/iamse/reference/def_hcr_escape.md))
and
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
follow the changing conditions; the assessment-based rules estimate
their own.

## Usage

``` r
add_future(
  dat,
  nyears,
  M = NULL,
  Mfac = NULL,
  Msel = NULL,
  sel = NULL,
  weight = NULL,
  weightF = NULL,
  Wfac = NULL,
  h = NULL,
  R0 = NULL
)
```

## Arguments

- dat:

  data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- nyears:

  number of projection years for which conditions are given.

- M:

  annual natural mortality (the average over the adults, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)):
  a single value, one value per future year, or a matrix with one row
  per future year and one column per season. Single values are split
  over the seasons like the M of the last historical year.

- Mfac:

  factor(s) on the natural mortality of the last historical year: a
  single value or one per future year. Not together with `M`.

- Msel:

  age pattern of natural mortality: one pattern (as an element of
  `dat$Msel`, a vector with one value per age-season group or an ages x
  seasons matrix) or a list with one per future year. Scaled so that its
  maturity-weighted mean is 1, so that `M` stays the average natural
  mortality of the adults.

- sel:

  selectivity at age: one pattern (as an element of `dat$sel`) or a list
  with one per future year.

- weight, weightF:

  stock and catch weight at age: a vector with one value per age-season
  group (as `dat$weight`) or a matrix with one column per future year.

- Wfac:

  factor(s) on the stock and catch weight at age of the last historical
  year: a single value or one per future year. Not together with
  `weight` or `weightF`.

- h, R0:

  steepness and unfished recruitment: a single value or one per future
  year.

## Value

`dat` with the per-year inputs extended to `dat$ny + nyears` years.
Inputs that are not given keep the last historical year, or the future
conditions of an earlier call, cut to `dat$ny + nyears` years. Reference
points in `dat` are removed: estimate them again.

## See also

[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md), the
article [Time-varying
processes](https://tokami.github.io/iamse/articles/timevarying.html)

## Examples

``` r
# \donttest{
data(stocklist)
dat <- check_dat(stocklist$cod, verbose = FALSE)
## natural mortality increases by 50% over 10 projection years
dat <- add_future(dat, nyears = 10, Mfac = seq(1.05, 1.5, length.out = 10))
set <- check_set()
dat <- est_ref_levels(dat, set, stochastic = FALSE)
dat$ref$Fmsy[c(dat$ny, dat$ny + 10)]
#> [1] 0.9149632 4.4159235
# }
```
