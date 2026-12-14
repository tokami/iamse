# Equilibrium age-season distribution of a population

Equilibrium numbers per age-season group of a population receiving a
constant recruitment of `R0 * spawning[s]` in every season `s` and
experiencing the mortality `M + FM`.

## Usage

``` r
init_dist_r(M, FM = NULL, ns, asmax, indage0, spawning, R0 = 1)
```

## Arguments

- M:

  natural mortality per age-season group

- FM:

  fishing mortality per age-season group

- ns:

  number of seasons

- asmax:

  number of age-season groups

- indage0:

  index of the recruitment age-season group

- spawning:

  spawning proportion per season

- R0:

  unfished recruitment

## Value

Numeric vector of length `asmax`.

## Details

The distribution is returned for the reference point in the year used
throughout the operating model: the **start of season 1**, equivalently
the state after the ageing at the end of the last season, with the
recruitment group emptied (recruits are added by the caller). That is
why a cohort recruited in season `s` is found in the age-season groups
`seq(indage0 + ns - s + 1, asmax, ns)`.

The plus group `asmax` needs two corrections that the younger groups do
not. Individuals stay in it and lose `exp(-ZAA[asmax])` per season, so
each season's contribution is discounted by the number of seasons it has
already spent there, `d(s) = (s* - s) mod ns`, where `s*` is the season
whose age-season groups land on `asmax`. Summing over all past years
then gives a geometric series with the plus group's annual survival,
`exp(-ns * ZAA[asmax])` — the operating model applies `ZAA[asmax]`, and
only that, to the plus group in every season (see
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)).

Must stay identical to the C++ `init_dist()` in `src/simpop.cpp` and to
[`init_dist_ad()`](https://tokami.github.io/iamse/reference/init_dist_ad.md);
`dev/conditioning_checks.R` asserts all three against a long iteration
of the operating model's own season loop.
