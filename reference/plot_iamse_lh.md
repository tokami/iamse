# Life history of the operating model

`plot_iamse_lh()` shows the processes at age of the operating model:
natural mortality (annual rate), selectivity, maturity and weight,
against the age of each age-season group. With time-varying processes,
one line for each of `years` (by default the first year and the years in
which a process changes).

## Usage

``` r
plot_iamse_lh(dat, years = NULL, cols = NULL)
```

## Arguments

- dat:

  Data object as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- years:

  Years to show. Default: the first year and each year in which natural
  mortality, its age pattern, selectivity or weight change (at most
  eight).

- cols:

  Colours of the years. Default
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

## Value

Invisibly `NULL`. The graphical parameters are restored.

## See also

[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
[`plot_iamse_refs()`](https://tokami.github.io/iamse/reference/plot_iamse_refs.md)
