# Growth-type groups of a stock

`gtg_groups()` returns the Linf multipliers of `ngtg` equally likely
growth-type groups of the normal distribution of Linf with coefficient
of variation `cv`, and the coefficient of variation of length within
each group that makes up the rest of the variance, so that the CV of
length at age stays `cv`.

With `nodes = "midpoint"` (default) a group sits at the midpoint in
probability of its slice, `qnorm((i - 0.5) / ngtg)`, and all groups have
the same CV within. With `nodes = "slice"` it sits at the mean of the
normal within its equal-probability slice and has that slice's own
variance (larger in the outer slices), so that the mixture keeps the
tails of the normal distribution (the construction of TropFishR2).
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
then uses the exact length distribution of each slice
([`len_dist()`](https://tokami.github.io/iamse/reference/len_dist.md)),
not a normal with the slice's variance, whose tails would be too thin
beyond about 2.5 standard deviations. With `nodes = "smooth"` a group is
spread over its own and its neighbours' slices by a hat function of the
probability
([`len_dist()`](https://tokami.github.io/iamse/reference/len_dist.md)),
and sits at the mean and has the variance of that hat.

## Usage

``` r
gtg_groups(ngtg, cv, nodes = c("midpoint", "slice", "smooth"))
```

## Arguments

- ngtg:

  Number of groups.

- cv:

  Coefficient of variation of length at age (`dat$CVlen`).

- nodes:

  `"midpoint"`, `"slice"` or `"smooth"`, see above (`dat$gtgNodes`).

## Value

A list with `z` (standard normal nodes), `mult` (Linf of the group
relative to Linf, `1 + cv * z`) and `cvw` (CV of length within a group:
one value, or one per group with `nodes = "slice"` or `"smooth"`).
