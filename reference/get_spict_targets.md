# Extract annual conditioning targets from a SPiCT fit

Pulls the quantities the operating model is conditioned on out of a
fitted `spict` object, on an annual time step aligned with the operating
model's historic period.

## Usage

``` r
get_spict_targets(fit, dat, set = NULL, verbose = TRUE)
```

## Arguments

- fit:

  a fitted `spict` object

- dat:

  stock data list

- set:

  settings list

- verbose:

  print messages about the alignment

## Value

A list with `bbmsy`, `ffmsy`, `cmsy` (all of length `dat$ny`), the
assessment `years`, and the `spict` quantities `sdf`, `MSY`, `Fmsy` and
`Bmsy`.

## Details

Relative biomass is taken at the **last sub-annual time step of each
year**, which is the point a `spict` fit is directly comparable with the
operating model's `ESBfinal` (recorded after the decay of the last
season, see
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)).
Relative fishing mortality is a within-year mean and is used only to
start the optimiser and for diagnostics.
