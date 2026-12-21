# Spawning output and yield per recruit

`sbr()` computes the equilibrium spawning output or yield per recruit of
the operating model under a constant fishing mortality: the same
age-season dynamics as
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) and
[`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md), i.e.
with seasons, the plus group, the spawning maturity (`dat$matw`, see
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)),
fecundity, the mortality before spawning (`dat$pzbm`) the catch weight
(`dat$weightF`) and the seasonal pattern of F (`dat$Fseason`).

## Usage

``` r
sbr(FM, dat, out = 0, year = NULL)
```

## Arguments

- FM:

  Annual fishing mortality (fully selected); a vector gives one result
  per value.

- dat:

  Data list as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- out:

  `0` (default) for the spawning output per recruit, otherwise the yield
  per recruit.

- year:

  Conditions of this year (natural mortality, selectivity, weights).
  Default `NULL`: as in the reference point simulations, per-year
  weights, M, `h` and `R0` averaged over the historical years (see
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md))
  and the first element of `dat$Msel` and `dat$sel`.

## Value

The spawning output or yield per recruit, one value per element of `FM`.

## Details

Recruitment is one fish per year, split over the seasons by
`dat$spawning`. The spawning output per recruit is \\\sum N w m f
e^{-p\_{zbm} Z}\\ at the start of each spawning season, averaged over
the spawning seasons with the weights `dat$spawning`; the yield per
recruit is the annual catch in weight. Without noise and with
`dat$SR = "average"`,
[`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md) with
`R0 = 1` converges to these values.

## Examples

``` r
dat <- check_dat(stocklist$cod, verbose = FALSE)
## spawning potential ratio at F = 0.2
sbr(0.2, dat) / sbr(0, dat)
#> [1] 0.2896839
## yield per recruit curve
fs <- seq(0, 1, 0.1)
plot(fs, sbr(fs, dat, out = 1), type = "l", xlab = "F", ylab = "YPR")

```
