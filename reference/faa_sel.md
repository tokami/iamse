# Selectivity of the operating model from an assessment's F at age

Converts the F at age of an age-based assessment (SAM, smsR) into the
selectivity of the operating model (ages below the assessment's youngest
age: 0; above its oldest: the oldest).

## Usage

``` r
faa_sel(faa, ages, dat, mean = FALSE, faas = NULL)
```

## Arguments

- faa:

  F at age, years x ages (from
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
  or
  [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md))

- ages:

  the ages of the columns of `faa`

- dat:

  stock data list

- mean:

  logical; one selectivity, averaged over the years

- faas:

  optional seasonal F at age, years x ages x seasons (`faas` of
  [`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md)),
  with `dat$ns` seasons

## Value

A list of selectivity vectors in age-season order, one per row of `faa`
(or one with `mean = TRUE`).

## Details

In the history, the operating model's F of an age-season group is the
annual F divided by the number of seasons times the selectivity
(`dat$FM` is the annual F spread evenly, see
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)). The
selectivity is scaled so that its mean over the seasons is 1 at the most
selected age, i.e. the annual F is that of the most selected age.

Annual F at age (`faas = NULL`): every age-season group of an age gets
the F at age relative to the largest. Seasonal F at age (`faas`, for an
assessment with the operating model's seasons): the group of age `a` in
calendar season `s` (`dat$as2c`) gets
`ns * F[a, s] / max_a sum_s F[a, s]`, so that the operating model's F at
age and season is the assessment's; values above 1 are possible (an age
fished in one season only).
