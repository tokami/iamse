# Estimate reference points

`est_ref_levels()` estimates the MSY-based reference points
\\F\_{MSY}\\, \\B\_{MSY}\\, MSY, \\ESB\_{MSY}\\, \\SSB\_{MSY}\\ and the
unfished biomass \\B_0\\ (\\ESB_0\\) of the operating model, by
simulating it to equilibrium for `set$refYears` years.

## Usage

``` r
est_ref_levels(
  dat,
  set = NULL,
  stochastic = TRUE,
  fmax = 10,
  fmax.limit = 100,
  ncores = 1,
  ref = c("Fmsy", "Bmsy", "MSY", "ESBmsy", "SSBmsy", "B0", "ESB0"),
  timevarying = TRUE,
  get.final = FALSE,
  plot = FALSE,
  fvec = NULL
)
```

## Arguments

- dat:

  Data object as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- set:

  Settings list as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  default
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).
  Used are the noise settings, `refN`, `refYears`, `refYearsMSY` and
  `refMethod`.

- stochastic:

  Logical; if `TRUE` (default), stochastic reference points with the
  noise in `set`, else deterministic ones.

- fmax:

  Initial upper bound of the search for \\F\_{MSY}\\ (annual fishing
  mortality). Default is `10`.

- fmax.limit:

  Largest upper bound of the search. If \\F\_{MSY}\\ is still at the
  bound, the yield increases with F throughout, and a warning is given.
  Default is `100`.

- ncores:

  Number of cores for the replicates
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  serial on Windows). Default is `1`.

- ref:

  Reference levels to estimate, any of `"Fmsy"`, `"Bmsy"`, `"MSY"`,
  `"ESBmsy"`, `"SSBmsy"`, `"B0"` and `"ESB0"` (default: all).

- timevarying:

  Logical; reference points per year for time-varying processes
  (default), see Details.

- get.final:

  Logical; reference points for the conditions of the last historical
  year. Default is `FALSE`.

- plot:

  Logical; plot the reference points (see
  [`plot_iamse_refs()`](https://tokami.github.io/iamse/reference/plot_iamse_refs.md)).
  Default is `FALSE`.

- fvec:

  Deprecated: a vector of fishing mortalities, whose maximum is used as
  `fmax`.

## Value

`dat` with `dat$ref`, a data frame with one row per year (the historical
years and any projection years with given conditions, see
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md))
and one column per reference level, `dat$refdist`, a list with one
matrix per reference level (replicates x combinations of time-varying
processes), and `dat$refyear`, the combination of each year.

## Details

\\F\_{MSY}\\ maximises the long-term yield (mean or median, see
`set$refMethod`, over the last `set$refYearsMSY` years), searched with
[`optimise()`](https://rdrr.io/r/stats/optimize.html) between 0.001 and
`fmax`; the upper bound is raised up to `fmax.limit` while \\F\_{MSY}\\
is found at the bound.

**Stochastic reference points.** With `stochastic = TRUE` (default) and
noise in `set$noise`, the reference points are estimated for each of
`set$refN` replicates with process noise (recruitment, natural
mortality, ...), and `dat$ref` holds their mean or median
(`set$refMethod`); the replicates are kept in `dat$refdist`. Without
noise in `set`, or with `stochastic = FALSE`, a single deterministic
replicate is used.

**Time-varying processes.** If natural mortality (`dat$M`), its age
pattern (`dat$Msel`), selectivity (`dat$sel`) change over the years, or
weight at age, steepness or \\R_0\\, given per year, the reference
points are estimated for each distinct combination of them over the
years
([`tv_combos()`](https://tokami.github.io/iamse/reference/tv_combos.md))
and `dat$ref` holds those of each year (`timevarying = TRUE`, default).
By default, the projection keeps the conditions of the last historical
year, and
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) uses
its reference points. Conditions given for projection years (see
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md))
get their own reference points: `dat$ref` then has a row for each of
those years too, which
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md), the
rules that use the true reference points
([`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md),
[`def_hcr_escape()`](https://tokami.github.io/iamse/reference/def_hcr_escape.md))
and
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
follow. With `timevarying = FALSE`, one set of reference points for the
average conditions of the historical years is used for all years; with
`get.final = TRUE`, the one for the conditions of the last historical
year.

## See also

[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md),
[`plot_iamse_refs()`](https://tokami.github.io/iamse/reference/plot_iamse_refs.md)

## Examples

``` r
# \donttest{
data(stocklist)
dat <- check_dat(stocklist$mlh, verbose = FALSE)
dat <- est_ref_levels(dat)
dat$ref[1, ]
#>        Fmsy      MSY     Bmsy   ESBmsy   SSBmsy       B0     ESB0
#> 1 0.3250198 1001.373 6760.678 4085.364 4085.364 17476.27 14283.22
# }
```
