# Distinct combinations of time-varying processes

Finds the years with the same conditions of the operating model: natural
mortality (`dat$M`, by row), its age pattern (`dat$Msel`), selectivity
(`dat$sel`), weight at age (`dat$weight`, `dat$weightF`, by column) and
the stock-recruitment parameters (`dat$h`, `dat$R0`, `dat$recAlpha`,
`dat$recBeta`), each of which can be given per year. The years are those
of
[`cond_years()`](https://tokami.github.io/iamse/reference/cond_years.md):
the historical years and any projection years the inputs cover (see
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md));
an input shorter than that repeats its last year. Used by
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
and
[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md),
which estimate reference points and production curves per combination.

## Usage

``` r
tv_combos(dat)
```

## Arguments

- dat:

  data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

## Value

list with `year` (the combination of each year), `first` (the first year
of each combination), and, for M, Msel and sel only, the distinct values
`M` (matrix), `Msel`, `sel` (lists) and `combos` (matrix with columns
`M`, `Msel`, `sel` indexing them, one row per combination)
