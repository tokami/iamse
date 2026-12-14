# Advance the operating model by one year

`advance_pop()` projects the stock by one year, season by season. In the
assessment years (every `set$assessmentInterval` years) the harvest
control rule is applied in season `set$assessmentTiming` to the
observations available then; its advice (a catch, an F or an escapement
biomass, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md))
is converted to the fishing mortality of the advice period with
implementation noise. The noise of the year is drawn and appended to
`hist$errs`, and the year's states and observations are appended to
those of `hist`.
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) calls
it `set$nysim` times per replicate and rule.

## Usage

``` r
advance_pop(dat, hist, set, hcr, year, verbose = TRUE)
```

## Arguments

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- hist:

  The state of the stock: the output of
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  or of the previous call of `advance_pop()`, with the reference points
  of every year in `hist$refs` (see
  [`extend_refs()`](https://tokami.github.io/iamse/reference/extend_refs.md)).

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

- hcr:

  The harvest control rule, see
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).

- year:

  Projection year, `1` to `set$nysim`; the assessment years are counted
  from the start of the projection.

- verbose:

  Logical; print messages. Default `TRUE`.

## Value

`hist` extended by one year: the same elements as the output of
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
(without `TSB1plus`, `SPR`, `SSB0`), the advice of all years so far
(`tacs`, see
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)),
the realised catch of the last advice (`TACprev`) and the reference
points (`refs`).

## See also

[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
