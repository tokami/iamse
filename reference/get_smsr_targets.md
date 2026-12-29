# Extract annual conditioning targets from an smsR fit

Pulls the quantities the operating model is conditioned on out of a
fitted smsR assessment (package `smsR`, the seasonal single-species SMS
model), aligned with the operating model's historic period: the **last**
`dat$ny` years of the assessment.

## Usage

``` r
get_smsr_targets(fit, dat, verbose = TRUE)
```

## Arguments

- fit:

  a fitted smsR object (class `sms`, from
  [`smsR::runAssessment()`](https://rdrr.io/pkg/smsR/man/runAssessment.html))

- dat:

  stock data list, as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

- verbose:

  print messages about the alignment

## Value

A list with, for the `dat$ny` historic years: `years`, `ssb` and its 95%
confidence interval `ssb.ci`, `faa` (annual F at age, years x ages),
`fmax` (the largest F at age), `fbar`, `catch` (total catch biomass
estimated by smsR), `faas` (F at age per season, years x ages x
seasons), `logR` (log recruitment aligned with the operating model's
recruits, `NA` where smsR has none); and `ages`, `nya` (number of
assessment years), `nseason` and `sdf`.

## Details

smsR is seasonal: the annual F at age is the sum of its F at age over
the seasons. Its spawning stock biomass refers to the start of the year
(first season, with the proportions of mortality before spawning
`propM`, `propF` of the assessment); the operating model's counterpart
is `ssbs` of
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md).
smsR's recruitment is the number at its youngest age (normally 0) in the
season of recruitment, so the recruits of year `t` of the operating
model correspond to smsR's recruitment of year `t + min(ages)`. smsR's F
is not a random walk; `sdf` is the standard deviation of the
year-to-year changes of its log largest F at age.

## See also

[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md),
[`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)
