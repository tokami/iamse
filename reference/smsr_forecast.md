# Short-term forecast of an smsR fit for the advice year

Projects the numbers at the start of the year after the last assessment
year (`term_logN_next`) through that year with
[`smsR::forecast.sms()`](https://rdrr.io/pkg/smsR/man/forecast.sms.html),
as
[`smsR::getForecastTable()`](https://rdrr.io/pkg/smsR/man/getForecastTable.html).
The recruitment is the geometric mean of the estimated recruitment (of
the years `rec.years`, all by default), and enters in the season of
recruitment; the selectivity is the F at age and season of the last
assessment year (zero below `Fminage`), and F is either the largest
annual F at age (the sum over the seasons; `Fscale = "max"`) or the mean
annual F over the ages `Fbarage` (`"fbar"`, as smsR's forecast table and
ICES advice).

## Usage

``` r
smsr_forecast(
  fit,
  rule = c("sq", "f", "escape"),
  Ftarget = NULL,
  Btarget = NULL,
  Fcap = 2,
  rec.years = NULL,
  Fscale = c("max", "fbar"),
  weca.years = NULL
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

- Ftarget, Btarget, Fcap, Fscale, weca.years:

  see
  [`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)

- rec.years:

  years of the mean recruitment: calendar years, or, if none is
  positive, years relative to the last assessment year (0 the last, e.g.
  `-10:-1`); `NULL`: all

## Value

A list with the catch `TAC` (biomass), the F (largest F at age or Fbar,
see `Fscale`) `F` and the spawning stock biomass `SSB` at the start of
the following year.
