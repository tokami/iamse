# Precompute the parameter-independent parts of the historic OM

Collects everything
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)
needs that does not depend on fishing mortality, so that it can be
computed once outside the automatic differentiation tape. This includes
all noise-scaled life-history quantities per year and, crucially, the
unfished spawning biomass per recruit (`SSBPR0`) per year and season:
[`get_ssb0()`](https://tokami.github.io/iamse/reference/get_ssb0.md) is
always evaluated at `FM = 0`, so it is independent of the quantity being
estimated.

## Usage

``` r
prep_hist(dat, set, errs)
```

## Arguments

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

- set:

  settings list, as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)

- errs:

  list with `time` and `rep` components, as returned by
  [`get_errs()`](https://tokami.github.io/iamse/reference/get_errs.md)

## Value

A list of precomputed quantities consumed by
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md).

## Details

The layout mirrors
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
(`R/opmod.R`) exactly, including its use of
`mean(errs$time$eX * errs$rep$eX)` during the burn-in, so that
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md) and
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
agree exactly.
