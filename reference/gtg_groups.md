# Growth-type groups of a stock

`gtg_groups()` returns the Linf multipliers of `ngtg` equally likely
growth-type groups: the midpoints in probability of the normal
distribution of Linf with coefficient of variation `cv`, and the
coefficient of variation of length within a group that makes up the rest
of the variance, so that the CV of length at age stays `cv`.

## Usage

``` r
gtg_groups(ngtg, cv)
```

## Arguments

- ngtg:

  Number of groups.

- cv:

  Coefficient of variation of length at age (`dat$CVlen`).

## Value

A list with `z` (standard normal quantiles), `mult` (Linf of the group
relative to Linf, `1 + cv * z`) and `cvw` (CV within a group).
