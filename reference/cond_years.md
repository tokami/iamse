# Number of years with operating model conditions

The historical years and, if the per-year inputs reach further (see
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)),
the projection years they cover: the largest of `dat$ny`, the rows of
`dat$M`, the lengths of `dat$Msel` and `dat$sel` (lists), the columns of
`dat$weight`/`dat$weightF` (matrices) and the lengths of `dat$h`,
`dat$R0`, `dat$recAlpha`, `dat$recBeta`. Shorter inputs repeat their
last year, as in
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md).

## Usage

``` r
cond_years(dat)
```

## Arguments

- dat:

  data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

## Value

integer
