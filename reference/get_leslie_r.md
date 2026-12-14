# Intrinsic growth rate and generation time from a Leslie matrix

`get_leslie_r()` estimates the intrinsic rate of population increase
\\r\\ (the log of the dominant eigenvalue of an annual Leslie matrix)
and the generation time (the mean age of the spawners in the unfished
stock), with the natural mortality of the last historical year. Useful
e.g. as priors of a surplus production model.

## Usage

``` r
get_leslie_r(dat)
```

## Arguments

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

## Value

A list with `r`, the intrinsic growth rate (per year), and `gt`, the
generation time (years).

## Details

Adapted from the package SPMpriors of Henning Winker.
