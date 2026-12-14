# Check that a stock list and a SPiCT fit can be aligned

Verifies that an `iamse` stock list (`dat`) and settings list (`set`)
are compatible with a fitted `spict` object, and returns the assessment
years the operating model's historic period maps onto.

## Usage

``` r
check_spict_dat(dat, set = NULL, fit, verbose = TRUE)
```

## Arguments

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

- set:

  settings list, as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)

- fit:

  a fitted `spict` object

- verbose:

  print messages about the alignment

## Value

Invisibly, a list with `years` (the assessment years used), `ind` (their
positions in the assessment's annual series) and `nya` (the number of
assessment years available).

## Details

The operating model's historic period is aligned with the **last**
`dat$ny` years of the assessment. This is the only alignment the
conditioning supports, and it is checked rather than assumed: the
prototype this replaces cut the assessment series with
`x[(length(x) - dat$ny + 1):length(x)]`, which silently *drops* elements
through negative indexing when `dat$ny` is larger than the assessment.
