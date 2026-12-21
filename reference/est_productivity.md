# Estimate production curves

`est_productivity()` relates the equilibrium biomass of the operating
model to its surplus production: for `nf` fishing mortalities between 0
and `fmax`, the stock is simulated for `set$refYears` years, and the
means of biomass (TSB, SSB, ESB), catch (CW) and surplus production (SP)
over the last `set$refYearsMSY` years are recorded. Biomass and surplus
production trace the production curve, whose maximum is MSY.
\\B\_{lim}\\ is estimated as the biomass at half of MSY on the left limb
(ICES WKBUT 2013, Cadrin 1999).

## Usage

``` r
est_productivity(
  dat,
  set = NULL,
  stochastic = TRUE,
  fmax = 10,
  nf = 100,
  prob = c(0.1, 0.9),
  ncores = 1,
  plot = TRUE,
  ny = NULL,
  tsSplit = NULL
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

- stochastic:

  Logical; stochastic (default) or deterministic curves.

- fmax:

  Largest annual fishing mortality. Default is `10`.

- nf:

  Number of fishing mortalities between 0 and `fmax`. Default is `100`.

- prob:

  Lower and upper quantile of the replicates. Default is `c(0.1, 0.9)`.

- ncores:

  Number of cores for the replicates
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  serial on Windows). Default is `1`.

- plot:

  Logical; plot the curves with
  [`plot_iamse_prod()`](https://tokami.github.io/iamse/reference/plot_iamse_prod.md).
  Default is `TRUE`.

- ny, tsSplit:

  Not used, kept for compatibility.

## Value

An object of class `"iamse.prod"`, a list with, for each combination of
time-varying processes, data frames over the fishing mortalities
(columns `f`, `TSB`, `SSB`, `ESB`, `CW`, `SP`): `meds` (medians),
`means`, `lo`, `up` (quantiles `prob`); `blims` (\\B\_{lim}\\ of each
replicate) and `blim` (their median); `year` (the combination of each
historical year); `stochastic`, `nrep` and `prob`.

## Details

With `stochastic = TRUE` (default) and noise in `set$noise`, the curve
is computed for `set$refN` replicates and summarised by the median and
the quantiles `prob`; without noise or with `stochastic = FALSE`, a
single deterministic replicate is used. If natural mortality, its age
pattern or selectivity vary over the years, one curve is estimated for
each distinct combination
([`tv_combos()`](https://tokami.github.io/iamse/reference/tv_combos.md)),
as in
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).

## See also

[`plot_iamse_prod()`](https://tokami.github.io/iamse/reference/plot_iamse_prod.md),
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)

## Examples

``` r
# \donttest{
data(stocklist)
dat <- check_dat(stocklist$cod, verbose = FALSE)
pr <- est_productivity(dat, nf = 30, plot = FALSE)
pr$blim
#> [1] 554721.5
# }
```
