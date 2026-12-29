# Years in which the stock cannot replace itself

For each historic year, whether the annual fishing mortality is above
Fcrash under the conditions of the year: whether the recruits per
spawning output at low stock size (the slope of the stock-recruitment
function at the origin) times the spawning output per recruit is
below 1. Without recruitment deviations.

## Usage

``` r
crash_years(pre, FM)
```

## Arguments

- pre:

  precomputed quantities from
  [`prep_hist()`](https://tokami.github.io/iamse/reference/prep_hist.md)

- FM:

  annual fishing mortality per year

## Value

Logical vector of length `pre$ny`.
