# Selectivity of the operating model from an assessment's F at age

Converts annual F at age of an age-based assessment (SAM, smsR) into the
selectivity of the operating model: F at age relative to its maximum,
for every age-season group of the age (ages below the assessment's
youngest age: 0; above its oldest: the oldest).

## Usage

``` r
faa_sel(faa, ages, dat, mean = FALSE)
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

## Value

A list of selectivity vectors in age-season order, one per row of `faa`
(or one with `mean = TRUE`).
