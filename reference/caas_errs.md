# Noise of the seasonal catch at age

`caas_errs()` returns the noise over time of the catch at age per season
(`obs$obsCAS`), `errs$time$eCmvAS`: a list with one matrix (years x
ages) per season, each drawn like `eCmvA` (`set$noise$time$CmvA`, or its
element for the season, see
[`noise_spec()`](https://tokami.github.io/iamse/reference/noise_spec.md)),
independently between the seasons. Only with catches observed per season
(`dat$catchSeasons == dat$ns`, `ns > 1`); otherwise `NULL`.

## Usage

``` r
caas_errs(dat, set, x, hist = NULL)
```

## Arguments

- dat:

  stock data list

- set:

  settings list

- x:

  years (rows) of the noise

- hist:

  the state so far; its `errs$time$eCmvAS` is extended

## Value

`NULL` or a list of `dat$ns` matrices.

## Details

It is drawn after all other noise of
[`get_errs()`](https://tokami.github.io/iamse/reference/get_errs.md) (by
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md),
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
and
[`draw_proj_errs()`](https://tokami.github.io/iamse/reference/draw_proj_errs.md)),
so that the random stream of runs without seasonal catches does not
change. Given noise (`set$errs$time$eCmvAS`, rows by `x`) is used
instead.
