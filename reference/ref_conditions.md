# Conditions for reference points and productivity

Operating model inputs, one per set of conditions for which reference
points or production curves are estimated, see
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).

## Usage

``` r
ref_conditions(dat, timevarying = TRUE, get.final = FALSE)
```

## Arguments

- dat:

  data list

- timevarying:

  one per distinct combination of the time-varying inputs over the years
  ([`tv_combos()`](https://tokami.github.io/iamse/reference/tv_combos.md)),
  including any projection years they cover
  ([`cond_years()`](https://tokami.github.io/iamse/reference/cond_years.md),
  [`add_future()`](https://tokami.github.io/iamse/reference/add_future.md))

- get.final:

  only the conditions of the last historical year

## Value

list with `dat` (list of data lists) and `year` (index into `dat` for
each year: with `timevarying = TRUE` each year of
[`cond_years()`](https://tokami.github.io/iamse/reference/cond_years.md),
otherwise each historical year)
