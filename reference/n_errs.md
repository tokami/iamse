# Process noise on the numbers at age

`n_errs()` returns `errs$time$eN`, the noise of `set$noise$time$N` on
the numbers at age at the start of each year (the process error on
survival of SAM), see
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md):
the rows `x` of `set$errs$time$eN` if given, otherwise new noise
([`mv_noise()`](https://tokami.github.io/iamse/reference/mv_noise.md)),
appended to that of the history.

## Usage

``` r
n_errs(dat, set, x, yrs = x, past = NULL)
```

## Arguments

- dat:

  stock data list

- set:

  settings list

- x:

  years (rows) of the noise

- yrs:

  absolute years of `x`

- past:

  noise over time of the history (`hist$errs$time`)

## Value

`NULL` without noise on the numbers, or a matrix years x ages. If only
the history or only the new years have noise, the others are 1.
