# Season weights for the initial age distribution

Parameter-independent part of
[`init_dist_ad()`](https://tokami.github.io/iamse/reference/init_dist_ad.md):
for every age-season group, the sum of the spawning proportions of the
seasons in which that group is present at the start of season 1, plus
the per-season plus-group discounts `d(s)` described in
[`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md).

## Usage

``` r
init_dist_weights(ns, asmax, indage0, spawning)
```

## Arguments

- ns:

  number of seasons

- asmax:

  number of age-season groups

- indage0:

  index of the recruitment age-season group

- spawning:

  spawning proportion per season

## Value

A list with `w` (length `asmax`, zero at the recruitment group and at
the plus group, which
[`init_dist_ad()`](https://tokami.github.io/iamse/reference/init_dist_ad.md)
handles separately), `sp` (the spawning proportions) and `d` (plus-group
discount in seasons, per season).
