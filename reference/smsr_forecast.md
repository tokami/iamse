# Short-term forecast of an smsR fit for the advice year

Projects the numbers at the start of the year after the last assessment
year (`term_logN_next`) through that year with
[`smsR::forecast.sms()`](https://rdrr.io/pkg/smsR/man/forecast.sms.html).
The recruitment is the geometric mean of the estimated recruitment (of
the years `rec.years`, all by default), and enters in the season of
recruitment; the selectivity is the F at age and season of the last
assessment year, and F is the largest annual F at age (the sum over the
seasons).

## Usage

``` r
smsr_forecast(
  fit,
  rule = c("sq", "f", "escape"),
  Ftarget = NULL,
  Btarget = NULL,
  Fcap = 2,
  rec.years = NULL
)
```

## Arguments

- fit:

  smsR fit

- rule:

  `"sq"` (F at age of the last year), `"f"` (that pattern scaled to a
  largest F at age of `Ftarget`) or `"escape"` (the F that leaves the
  spawning stock biomass `Btarget` at the start of the following year,
  at most `Fcap`, with
  [`smsR::calcBescape()`](https://rdrr.io/pkg/smsR/man/calcBescape.html))

- Ftarget, Btarget, Fcap:

  see
  [`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)

- rec.years:

  years of the mean recruitment; `NULL`: all

## Value

A list with the catch `TAC` (biomass), the largest F at age `F` and the
spawning stock biomass `SSB` at the start of the following year.
