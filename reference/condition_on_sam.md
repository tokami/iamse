# Condition an operating model on a SAM assessment

Finds the historic fishing mortality, and the recruitment deviations,
with which the spawning stock biomass and the recruitment of the `iamse`
operating model follow a fitted SAM assessment (package
`stockassessment`). The selectivity of each year can be taken from SAM's
F at age. Life history (growth, weight, maturity, natural mortality)
stays that of `dat`.

## Usage

``` r
condition_on_sam(
  dat,
  set = NULL,
  fit,
  nrep = 1,
  method = c("rw", "scale"),
  sel = c("year", "mean", "none"),
  rec = TRUE,
  shape = TRUE,
  rescale.R0 = TRUE,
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

- fit:

  a fitted SAM object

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

An object of class `iamse.cond.sam` (and `iamse.cond.age`,
`iamse.cond`): a list with `FM` (`nrep x dat$ny` annual fishing
mortality, for the `fest` argument of
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)),
`errs` (for `set$errs`), `ssbs` (spawning stock biomass at the start of
the year), `ssb`, `esb`, `cw`, `rec` (`nrep x dat$ny`), `obs` (see
[`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)),
`conv`, `dat` (with the new `sel`, `R0`, `fixProcs = TRUE` and without
`ref`), `fac` (the factor applied to `R0`), `seed` and, with
`survival = TRUE`, `noiseN` (for `set$noise$time$N`).

## Details

The fit uses the same machinery as
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
(`RTMB` and
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)).
The spawning stock biomass at the start of the year is fitted on the log
scale, by its **shape** (both series minus their log mean), because the
units and the absolute level of the two models differ;
`rescale.R0 = TRUE` then sets the level by scaling `dat$R0`. The shape
alone does not pin down the level of fishing mortality (a higher F with
more recruitment fits about as well), so SAM's fishing mortality is
fitted as well: the operating model's F is the F of the fully selected
age, and with SAM's selectivity its counterpart is SAM's largest F at
age (`sdFobs`). The log fishing mortality also follows a random walk
with SAM's standard deviation.

With `rec = TRUE`, the recruitment deviations of each year are estimated
too, with a normal prior on the log scale (sd `sdR`), and the shape of
the operating model's recruitment is fitted to SAM's (recruits of year
`t` are SAM's recruitment at its youngest age in year `t + minAge`).
They are returned in `errs`, so that
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
reproduces the conditioned history. Their average level cannot be told
apart from `R0`: the deviations are centred at 1, and the scaled `R0`
takes up the average recruitment of the history.

With `survival = TRUE`, the process error on survival that SAM estimated
for each year and age
([`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md))
is applied to the operating model's numbers at age (`errs$time$eN`), the
same in all replicates, so that its cohorts gain and lose the fish that
SAM's do. Set `set$noise$time$N <- res$noiseN` afterwards for random
process error with SAM's estimated standard deviation in the projection
and the reference points.

Not transferred: SAM's natural mortality, weights and maturity at age;
the catch is not fitted and serves as a diagnostic, like in
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md).
The catch weight `dat$weightF` stays that of the selectivity of `dat`.

Use the result like that of
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md):


      res <- condition_on_sam(dat, set, fit, nrep = set$nrep, survival = TRUE)
      set$noise$time$N <- res$noiseN        ## only with survival = TRUE
      dat <- est_ref_levels(res$dat, set)   ## sel and R0 have changed
      set$noise$time$F <- c(0, 0, 1)
      set$errs <- res$errs
      mse <- run_mse(dat, set, fest = res$FM)
      

## See also

[`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md),
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md),
[`plot_iamse_conditioning()`](https://tokami.github.io/iamse/reference/plot_iamse_conditioning.md)
