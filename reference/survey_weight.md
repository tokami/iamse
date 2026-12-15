# Weight at age in a survey biomass index

The mean weight of the fish of each age-season group that a survey
catches. With the selectivity of the fishery (the default of
`dat$selI`), that is the weight of the caught fish `weightF`, which
accounts for the selection within the group (\\E\[s w\] / E\[s\]\\, see
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)).
A survey selectivity of its own is given at age, with nothing known
within a group, so the survey catches the group's mean weight `weight`.

## Usage

``` r
survey_weight(selI, sel, weight, weightF)
```

## Arguments

- selI:

  Survey selectivity, one value per age-season group.

- sel:

  Fishery selectivity of the year (without noise).

- weight, weightF:

  Stock and catch weight of the year.

## Value

`weightF` or `weight`.
