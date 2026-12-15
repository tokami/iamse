# Annual summaries over the complete years

As [`spict::annual()`](https://rdrr.io/pkg/spict/man/annual.html): the
summary of the values of each calendar year, for the years with the most
observations (with seasonal catches, the complete years).

## Usage

``` r
annual_full(time, value, fun = mean)
```

## Arguments

- time, value:

  Times and values.

- fun:

  Summary function. Default
  [`mean()`](https://rdrr.io/r/base/mean.html).

## Value

The annual values, one per complete year, in time order.
