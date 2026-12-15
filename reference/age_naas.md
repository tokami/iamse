# Advance numbers-at-age by one season

Continuous ageing step of the operating model: every age-season group
moves up one group, the last two are pooled into the plus group and the
recruitment group is emptied; with growth-type groups (a vector stacked
over the groups, see
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md))
group by group. `rec_naas()` adds the recruits, split equally over the
growth-type groups. AD-safe (used by
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)).

## Usage

``` r
age_naas(NAAS, asmax, indage0)

rec_naas(NAAS, rec, asmax, indage0)
```

## Arguments

- NAAS:

  Numbers per age-season group (stacked over the growth-type groups).

- asmax:

  Number of age-season groups of one growth-type group.

- indage0:

  Index of the recruitment group.

- rec:

  Recruitment.

## Value

The numbers after ageing (`age_naas()`) or with the recruits
(`rec_naas()`).
