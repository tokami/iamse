# Advance numbers-at-age by one season

Continuous ageing step of the operating model: every age-season group
moves up one group, the last two are pooled into the plus group and the
recruitment group is emptied. Identical to the in-place loop in
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) but
written as a single concatenation so that it can be taped by `RTMB` and
stays cheap in tape size.

## Usage

``` r
age_naas(NAAS, asmax, indage0)
```

## Arguments

- NAAS:

  numbers per age-season group

- asmax:

  number of age-season groups

- indage0:

  index of the recruitment age-season group

## Value

Vector of length `asmax`.
