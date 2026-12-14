# Simulate the historic period of the operating model

Automatic-differentiation-safe forward run of the age/season-structured
operating model over the historic period, given an annual fishing
mortality vector. Reproduces
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
(`R/opmod.R`) exactly for `set$recordLast == 1`, but returns only the
aggregated quantities needed for conditioning and can be taped by
`RTMB`.

## Usage

``` r
sim_hist(pre, FM, eR = NULL)
```

## Arguments

- pre:

  precomputed quantities from
  [`prep_hist()`](https://tokami.github.io/iamse/reference/prep_hist.md)

- FM:

  numeric (or `advector`) vector of length `pre$ny` with **annual**
  fishing mortality. Seasonal fishing mortality is `FM[y] / pre$ns`, the
  same convention
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
  uses for its `fest` argument.

- eR:

  optional numeric (or `advector`) vector of length `pre$ny`: the
  recruitment deviations (`errs$time$eR * errs$rep$eR`) to use instead
  of those of `pre`. As in
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md),
  the burn-in uses their mean.

## Value

A list with `esb` (exploitable stock biomass at the end of each year),
`cw` (annual catch in weight), `ssb` (spawning stock biomass at the end
of each year), `ssbs` (spawning stock biomass at the start of each year,
before recruitment, discounted by `pzbm` as the spawning biomass of
season 1) and `rec` (annual recruitment).
