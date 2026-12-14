# Aggregate a sub-annual time series to annual values

Local replacement for
[`spict::annual()`](https://rdrr.io/pkg/spict/man/annual.html), without
the dependency on spict. For every calendar year covered by `time`,
returns the mean (or another summary) of the values falling within that
year.

## Usage

``` r
annual_mean(time, value, fun = mean)
```

## Arguments

- time:

  numeric vector of times

- value:

  numeric vector of values, same length as `time`

- fun:

  summary function, default [`mean()`](https://rdrr.io/r/base/mean.html)

## Value

A list with `time` (integer years) and `value`.
