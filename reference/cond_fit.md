# Fit the historic fishing mortality to an assessment

The shared core of
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
and
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md):
per replicate, finds the annual fishing mortality (and optionally the
recruitment deviations) with which the operating model's biomass follows
a target series, using
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)
taped by `RTMB`.

## Usage

``` r
cond_fit(
  dat,
  set,
  nrep,
  logObs,
  what = c("esb", "ssbs"),
  scale = 1,
  shape = FALSE,
  logF0,
  method = c("rw", "scale"),
  sdB = 0.1,
  sdF,
  sdF1 = 0.5,
  est.sdB = FALSE,
  maxtries = 3,
  gr.tol = 0.001,
  logRobs = NULL,
  sdRobs = 0.2,
  sdR = 0.6,
  logFobs = NULL,
  sdFobs = 0.1,
  eN = NULL,
  verbose = TRUE
)
```

## Arguments

- dat, set:

  stock and settings lists

- nrep:

  number of replicates; `1` uses noise-free deviations

- logObs:

  log of the target series, one value per historic year

- what:

  the biomass of
  [`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)
  that is fitted: `"esb"` (exploitable, end of year) or `"ssbs"`
  (spawning, start of year)

- scale:

  the operating model's biomass is divided by it before the comparison
  (e.g. `ESBmsy`)

- shape:

  logical; compare only the shapes (both series minus their mean on the
  log scale)

- logF0:

  log fishing mortality: the starting values, the anchor of the first
  year (`"rw"`) and the pattern (`"scale"`)

- method, sdB, sdF, sdF1, est.sdB, maxtries, gr.tol:

  see
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)

- logRobs:

  optional log recruitment of the assessment, one value per historic
  year of the operating model (`NA` where missing). If given, the
  recruitment deviations are estimated as well; their shape is fitted to
  `logRobs`.

- sdRobs:

  standard deviation of the fit of the log recruitment

- sdR:

  standard deviation of the prior of the log recruitment deviations,
  centred at 0

- logFobs:

  optional log fishing mortality of the assessment, one value per
  historic year; if given, it is fitted as well (`method = "rw"`)

- sdFobs:

  standard deviation of the fit of `logFobs`

- eN:

  optional process noise on the numbers at age (`dat$ny` x ages, as
  `errs$time$eN`, see
  [`n_errs()`](https://tokami.github.io/iamse/reference/n_errs.md)) of
  all replicates, instead of random noise

- verbose:

  print progress

## Value

A list with `FM`, `esb`, `cw`, `ssb`, `ssbs`, `rec` (`nrep x dat$ny`
matrices), `errs` (per-replicate deviations, with the fitted recruitment
deviations if estimated), `conv` and `seed`.
