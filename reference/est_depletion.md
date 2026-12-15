# Estimate depletion under alternative fishing mortalities

`est_depletion()` evaluates the depletion level (typically biomass
relative to unfished biomass, \\B/B_0\\, or a related quantity) for a
range of fishing mortalities. The function simulates the IAMSE operating
model over a grid of fishing mortality values between `fmin` and `fmax`,
using `nrep` stochastic replicates, and summarises the resulting
depletion distribution according to the chosen `method`.

## Usage

``` r
est_depletion(
  dat,
  set = NULL,
  fmin = 1e-04,
  fmax = 100,
  nrep = 100,
  verbose = TRUE,
  method = "percentile",
  B0K = FALSE,
  tol = 1e-04,
  do.opt = TRUE,
  ncores = 1
)
```

## Arguments

- dat:

  Data object as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
  containing life-history and stock information for the operating model.

- set:

  Optional settings list as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).
  If `NULL` (default), internal defaults are used where possible. When
  supplied, `set` controls aspects such as the number of years,
  projection horizon, and noise structure.

- fmin:

  Numeric value giving the minimum fishing mortality (or F-multiplier)
  considered in the depletion calculation. Default is `0.0001`.

- fmax:

  Numeric value giving the maximum fishing mortality considered in the
  depletion calculation. Default is `100`.

- nrep:

  Integer specifying the number of stochastic replicates used for each
  fishing mortality level. Larger values give more stable depletion
  estimates at the cost of increased computation time. Default is `100`.

- verbose:

  Logical; if `TRUE`, print progress messages and basic diagnostics
  during the calculation. Default is `TRUE`.

- method:

  Character string indicating how the depletion distribution is
  summarised across replicates. The default `"percentile"` typically
  uses quantiles of the simulated depletion distribution. Other methods
  may be available depending on the internal implementation.

- B0K:

  Logical; if `TRUE`, treat the carrying capacity \\K\\ as equivalent to
  unfished biomass \\B_0\\ when computing depletion. If `FALSE`
  (default), \\B_0\\ is used explicitly if available.

- tol:

  Tolerance of [`uniroot()`](https://rdrr.io/r/stats/uniroot.html) on
  the log scale of F. Default is `0.0001`.

- do.opt:

  Logical; if `TRUE` (default), perform optimisation to identify fishing
  mortality values corresponding to target depletion levels. If `FALSE`,
  the function only evaluates depletion over the grid defined by `fmin`
  and `fmax` without attempting to optimise.

- ncores:

  Number of cores for the replicates
  ([`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html),
  serial on Windows). Default is `1`. The results do not depend on it.

## Value

`dat` with the historical fishing mortality `dat$FM` rescaled so that
the stock reaches the target depletion.

## Details

With `do.opt = TRUE`, the scaling of the historical F at which the
summary of the depletion equals the target `dat$depl` is found with
[`uniroot()`](https://rdrr.io/r/stats/uniroot.html) on the log scale of
F, between `fmin` and `fmax` (a warning if the target lies outside). The
noise of the replicates is drawn once, so all evaluations see the same
noise.
