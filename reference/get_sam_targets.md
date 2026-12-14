# Extract annual conditioning targets from a SAM fit

Pulls the quantities the operating model is conditioned on out of a
fitted SAM assessment (package `stockassessment`), aligned with the
operating model's historic period: the **last** `dat$ny` years of the
assessment.

## Usage

``` r
get_sam_targets(fit, dat, verbose = TRUE)
```

## Arguments

- fit:

  a fitted SAM object (class `sam`)

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

- verbose:

  print messages about the alignment

## Value

A list with, for the `dat$ny` historic years: `years`, `ssb` and its 95%
confidence interval `ssb.ci`, `faa` (F at age, years x ages), `fmax`
(the largest F at age), `fbar`, `catch` (`NA` where SAM has no
estimate), `logR` (log recruitment aligned with the operating model's
recruits); and `ages`, `nya` (number of assessment years) and `sdf` (the
standard deviation of SAM's random walk of log F).

## Details

The spawning stock biomass of SAM refers to the start of the year (with
the fractions of mortality before spawning of the assessment); the
operating model's counterpart is `ssbs` of
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md).
SAM's recruitment is the number at its youngest age (`minAge`) at the
start of the year, so the recruits of year `t` of the operating model
(age 0) correspond to SAM's recruitment of year `t + minAge`; the last
`minAge` years have none.

## See also

[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
