# Intrinsic growth rate and generation time

`get_leslie_r()` estimates the intrinsic rate of population increase
\\r\\ and the generation time of the stock, with the natural mortality
of the last historical year. Useful e.g. as priors of a surplus
production model.

## Usage

``` r
get_leslie_r(dat)
```

## Arguments

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

## Value

A list with `r`, the intrinsic growth rate (per year), and `gt`, the
generation time (years).

## Details

\\r\\ is the growth rate of the unfished stock at a low spawning output,
where recruitment is the slope \\\alpha\\ of the stock-recruitment
function at the origin times the spawning output (for the Beverton-Holt
function \\\alpha = 4h / ((1 - h) SSBPR_0)\\). It solves the Euler-Lotka
equation \$\$1 = \alpha \sum_a e^{-r a} l_a f_a\$\$ over the age-season
groups, with \\l_a\\ the unfished survival of a recruit to the age \\a\\
of the group at the start of the year and \\f_a\\ its spawning output
(weight, spawning maturity, fecundity, discounted by `pzbm`), the same
per-recruit quantities as in
[`get_ssb0()`](https://tokami.github.io/iamse/reference/get_ssb0.md);
the plus group sums over all ages it holds. This is the dominant
eigenvalue of an annual Leslie matrix with a plus group, \\\lambda =
e^r\\. At \\r = 0\\ the equation is \\\alpha SSBPR_0 = 1\\: a
Beverton-Holt stock with steepness 0.2 does not grow.

    The generation time is the mean age of the spawners of the unfished
    stock (weighted by spawning output). Adapted from the package
    SPMpriors of Henning Winker.

    A stock-recruitment function without a finite slope at the origin
    (`"average"`) has no intrinsic growth rate: `r` is `NA`.

## Examples

``` r
dat <- check_dat(stocklist$cod, verbose = FALSE)
get_leslie_r(dat)
#> $r
#> [1] 0.3012751
#> 
#> $gt
#> [1] 10.22853
#> 
```
