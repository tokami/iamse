# Condition an operating model on a SPiCT assessment

Finds the historic fishing mortality that makes the exploitable stock
biomass of the `iamse` operating model track the biomass of a fitted
`spict` assessment as closely as possible. Selectivity and all
life-history parameters are taken as given; fishing mortality is the
only quantity estimated.

## Usage

``` r
condition_on_spict(
  dat,
  set = NULL,
  fit,
  nrep = 1,
  method = c("rw", "scale"),
  target = c("bbmsy", "shape"),
  sdB = 0.1,
  sdF = NULL,
  sdF1 = 0.5,
  est.sdB = FALSE,
  rescale.R0 = FALSE,
  maxtries = 3,
  gr.tol = 0.001,
  verbose = TRUE
)
```

## Arguments

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
  including reference levels from
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)

- set:

  settings list, as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)

- fit:

  a fitted `spict` object

- nrep:

  number of replicates. `nrep = 1` (default) uses noise-free deviations
  and gives a single deterministic fit. `nrep > 1` draws one set of
  deviations per replicate and returns them in `errs`.

- method:

  `"rw"` (default) or `"scale"`, see Details

- target:

  `"bbmsy"` (default) matches relative biomass as it is; `"shape"`
  matches only the shape of the biomass trajectory by dividing both
  series by their geometric mean. Use `"shape"` when the operating model
  and the assessment disagree strongly about `Bmsy / B0`, which
  `condition_on_spict()` reports.

- sdB:

  observation standard deviation of log relative biomass

- sdF:

  standard deviation of the random walk on log fishing mortality.
  Defaults to the assessment's `logsdf`.

- sdF1:

  standard deviation of the log-scale prior anchoring the first year's
  fishing mortality at the assessment's `F/Fmsy * dat$ref$Fmsy`

- est.sdB:

  estimate `sdB`? If `TRUE`, fishing mortality becomes a random effect
  and `sdB` is estimated by maximum marginal likelihood.

- rescale.R0:

  scale `dat$R0` so that the operating model's `MSY` matches the
  assessment's. Exact for a Beverton-Holt operating model, and it
  changes neither fishing mortality nor any relative quantity, but
  reference levels have to be re-estimated afterwards.

- maxtries:

  number of restarts from jittered starting values for replicates that
  do not converge

- gr.tol:

  convergence tolerance on the maximum absolute gradient

- verbose:

  print progress

## Value

An object of class `iamse.cond`: a list with

- FM:

  `nrep x dat$ny` matrix of annual fishing mortality, ready for the
  `fest` argument of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)

- errs:

  list of per-replicate deviations, for `set$errs`

- esb, cw, ssb, rec:

  `nrep x dat$ny` matrices of the conditioned operating model

- obs:

  the assessment targets, see
  [`get_spict_targets()`](https://tokami.github.io/iamse/reference/get_spict_targets.md)

- conv:

  per-replicate convergence information

- dat:

  `dat`, with `R0` rescaled if `rescale.R0 = TRUE`

- bmsy.frac:

  `Bmsy` relative to the unfished level in the operating model
  (`ESBmsy/ESB0`) and in the assessment (`Bmsy/K`). A large difference
  means the two models disagree about where `Bmsy` sits, and matching
  `B/Bmsy` then transfers the assessment's perceived status rather than
  its biomass

- seed:

  the seed of the deviations: replicate `i` uses `seed + i`. `set$seed`
  if given, otherwise drawn from the random number stream (as in
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md))

## Details

The operating model's exploitable biomass at the end of each year
(`ESBfinal`, see
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md))
relative to `dat$ref$ESBmsy` is fitted to the assessment's relative
biomass. Catch is simulated and returned, but is **not** part of the
objective: for a given operating model, fishing mortality determines
biomass and catch jointly, and the age-structured production is not the
assessment's surplus-production curve, so the two cannot in general both
be matched. The returned catch trajectory is the honest diagnostic of
how far apart the two models are.

Two parameterisations of fishing mortality are available.
`method = "rw"` estimates one fishing mortality per year, penalised by a
random walk whose standard deviation is taken from the assessment
(`logsdf`). `method = "scale"` keeps the shape of the assessment's
fishing mortality and estimates a single level parameter; it is the
robust fallback when the free fit is unstable.

With `nrep > 1` a separate fishing mortality trajectory is estimated for
each replicate, conditional on that replicate's process noise (mainly
recruitment deviations). Feed the result straight into
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md):


      res <- condition_on_spict(dat, set, fit, nrep = set$nrep)
      set$noise$time$F <- c(0, 0, 1)   ## F is already conditioned
      set$errs <- res$errs
      mse <- run_mse(dat, set, fest = res$FM)
      

## See also

[`get_spict_targets()`](https://tokami.github.io/iamse/reference/get_spict_targets.md),
[`check_spict_dat()`](https://tokami.github.io/iamse/reference/check_spict_dat.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
