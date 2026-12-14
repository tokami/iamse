# Average over the adults

Maturity-weighted mean of a quantity at age-season, e.g. the natural
mortality at age, over the age-season groups. A single value of `dat$M`
is the average natural mortality of the adults in this sense:
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
scales `dat$Msel` so that `adult_mean(dat$Msel[[1]], dat$mat)` is 1.
Without maturity, the mean over all groups.

## Usage

``` r
adult_mean(x, mat)
```

## Arguments

- x:

  quantity at age-season (vector or matrix, see
  [`as_age_season()`](https://tokami.github.io/iamse/reference/as_age_season.md))

- mat:

  maturity at age-season

## Value

numeric
