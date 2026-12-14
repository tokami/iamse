# Operating model inputs for the reference point simulations

Makes time-varying weights, M, steepness and R0 time-invariant for the
reference point simulations: their average over the historical period,
or with `get.final = TRUE` their value in the last year.

## Usage

``` r
ref_dat(dat, get.final = FALSE)
```

## Arguments

- dat:

  data list as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- get.final:

  logical; use the last year instead of the average.

## Value

`dat` with time-invariant inputs.
