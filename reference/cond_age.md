# Condition an operating model on the targets of an age-based assessment

The core shared by
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
and
[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md):
selectivity from the assessment's F at age, fit of the spawning stock
biomass at the start of the year (shape), of the largest F at age and of
the recruitment with
[`cond_fit()`](https://tokami.github.io/iamse/reference/cond_fit.md),
and the level by scaling `R0`.

## Usage

``` r
cond_age(
  dat,
  set,
  obs,
  model,
  nrep = 1,
  method = "rw",
  sel = "year",
  rec = TRUE,
  shape = TRUE,
  rescale.R0 = TRUE,
  seasonal = FALSE,
  survival = FALSE,
  sdB = 0.1,
  sdF = NULL,
  sdF1 = 0.5,
  sdFobs = 0.1,
  sdRobs = 0.2,
  sdR = NULL,
  est.sdB = FALSE,
  maxtries = 3,
  gr.tol = 0.001,
  verbose = TRUE
)
```

## Arguments

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md);
  reference points are not needed

- set:

  settings list, as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)

- obs:

  targets, as returned by
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  or
  [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md)

- model:

  name of the assessment model, for messages and printing

- nrep:

  number of replicates. `nrep = 1` (default) uses noise-free deviations;
  `nrep > 1` draws one set of deviations per replicate and returns them
  in `errs`.

- method:

  `"rw"` (default): one fishing mortality per year, penalised by a
  random walk; `"scale"`: SAM's largest F at age times one estimated
  factor.

- sel:

  `"year"` (default): the selectivity of every year from SAM's F at age
  (`dat$sel` becomes a list with one element per year, so
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
  computes reference points per year); `"mean"`: their average;
  `"none"`: keep `dat$sel`.

- rec:

  logical; estimate the recruitment deviations (default `TRUE`)

- shape:

  logical; fit the spawning stock biomass by its shape (default `TRUE`)
  and set its level with `rescale.R0`. `FALSE` fits the absolute
  spawning stock biomass, for an operating model in the units of the
  assessment (weight at age and recruitment on its scale), and does not
  rescale `R0`. Use it when the level cannot be set by scaling `R0`,
  e.g. with a hockey stick, below whose breakpoint recruitment and
  spawning stock biomass scale together, so that the shape alone does
  not determine the level.

- rescale.R0:

  logical; scale `dat$R0` so that the spawning stock biomass matches
  SAM's in level, not only in shape (default `TRUE`; ignored with
  `shape = FALSE`). Exact for stock-recruitment relationships
  parameterised by steepness and `R0`.

- seasonal:

  logical; selectivity from the seasonal F at age of the assessment
  (`obs$faas`), see
  [`faa_sel()`](https://tokami.github.io/iamse/reference/faa_sel.md)

- survival:

  logical; apply the process error on survival that SAM estimated to the
  numbers at age of the history (default `FALSE`), see Details

- sdB:

  standard deviation of the fit of the log spawning stock biomass

- sdF:

  standard deviation of the random walk of log fishing mortality;
  default: SAM's (`logSdLogFsta`)

- sdF1:

  standard deviation of the prior of the first year's log fishing
  mortality, centred at SAM's

- sdFobs:

  standard deviation of the fit of the log fishing mortality to SAM's
  largest F at age (`method = "rw"`); `NULL` fits only the biomass

- sdRobs:

  standard deviation of the fit of the log recruitment

- sdR:

  standard deviation of the prior of the log recruitment deviations;
  default: `set$noise$time$R[1]`, or 0.6 if that is 0

- est.sdB, maxtries, gr.tol:

  see
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)

- verbose:

  print progress

## Value

An object of class `iamse.cond.<model>`, `iamse.cond.age` and
`iamse.cond`, see
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md).
