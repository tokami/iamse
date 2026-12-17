# Condition an operating model on an smsR assessment

Finds the historic fishing mortality, and the recruitment deviations,
with which the spawning stock biomass and the recruitment of the `iamse`
operating model follow a fitted smsR assessment (package `smsR`, the
seasonal stock assessment model SMS). The selectivity of each year can
be taken from smsR's annual F at age. Life history (growth, weight,
maturity, natural mortality) stays that of `dat`.

## Usage

``` r
condition_on_smsr(
  dat,
  set = NULL,
  fit,
  nrep = 1,
  method = c("rw", "scale"),
  sel = c("year", "mean", "none"),
  rec = TRUE,
  rescale.R0 = TRUE,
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

  a fitted smsR object (class `sms`, from
  [`smsR::runAssessment()`](https://rdrr.io/pkg/smsR/man/runAssessment.html))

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

- rescale.R0:

  logical; scale `dat$R0` so that the spawning stock biomass matches
  SAM's in level, not only in shape (default `TRUE`). Exact for
  stock-recruitment relationships parameterised by steepness and `R0`.

- sdB:

  standard deviation of the fit of the log spawning stock biomass

- sdF:

  standard deviation of the random walk of log fishing mortality;
  default: that of smsR's largest F at age (`sdf` of
  [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md))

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

An object of class `iamse.cond.smsr` (and `iamse.cond.age`,
`iamse.cond`), with the elements described in
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md).

## Details

This is
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
with the targets of
[`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md);
see there for the fit. smsR's seasonal F at age is summed over the
seasons; how the operating model distributes F over its seasons stays
that of `dat$FM`. The default `sdF` is the standard deviation of the
year-to-year changes of smsR's log largest F at age, because smsR's F is
not a random walk.

Not transferred: smsR's natural mortality, weights and maturity at age,
its stock-recruitment relationship and its seasonal pattern of F; the
catch is not fitted and serves as a diagnostic.


      res <- condition_on_smsr(dat, set, fit, nrep = set$nrep)
      dat <- est_ref_levels(res$dat, set)   ## sel and R0 have changed
      set$noise$time$F <- c(0, 0, 1)
      set$errs <- res$errs
      mse <- run_mse(dat, set, fest = res$FM)
      

## See also

[`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md),
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md),
[`plot_iamse_conditioning()`](https://tokami.github.io/iamse/reference/plot_iamse_conditioning.md),
[`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
