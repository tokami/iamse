# Define an smsR-based harvest control rule

`def_hcr_smsr()` defines a rule that fits the seasonal stock assessment
model SMS (package `smsR`) to the catch and survey indices at age, and
advises the catch of a short-term forecast: at status quo fishing
mortality (`rule = "sq"`), at a target fishing mortality (`"f"`), or the
catch that leaves a target spawning stock biomass (`"escape"`). If the
fit fails, does not converge
([`nlminb()`](https://rdrr.io/r/stats/nlminb.html), or a largest
absolute gradient of 0.1 or more, smsR's own criterion, among the
parameters that are not on smsR's bounds), or the forecast fails, the
fallback rule `nonconvHCR` gives the advice and the replicate is marked
as not converged.

## Usage

``` r
def_hcr_smsr(
  id = "smsr",
  rule = c("sq", "f", "escape"),
  Ftarget = NULL,
  Btarget = NULL,
  Fcap = 2,
  Fscale = c("max", "fbar"),
  weca.years = NULL,
  conf = list(),
  seasonal = TRUE,
  plusgroup = NULL,
  rec.years = NULL,
  pdHess = FALSE,
  parms.fun = NULL,
  nonconvHCR = NULL,
  verbose = FALSE
)
```

## Arguments

- id:

  Name/ID of HCR. Default: `"smsr"`

- rule:

  `"sq"` (default), `"f"` or `"escape"`, see the description

- Ftarget:

  target F of the fully selected age, for `rule = "f"` (e.g.
  `dat$ref$Fmsy[1]`)

- Btarget:

  target spawning stock biomass at the start of the year after the
  advice year, for `rule = "escape"`

- Fcap:

  largest F of the escapement rule. Default: 2

- Fscale:

  `"max"` (default): `Ftarget`, `Fcap` and the reported F are the
  largest annual F at age; `"fbar"`: the mean annual F over the ages
  `Fbarage` of smsR's input (set it through `conf`)

- weca.years:

  catch weights of the forecast: the mean of the last `weca.years`
  years; `NULL` (default): smsR's (the mean of the last five years)

- conf:

  named list of arguments of
  [`smsR::get_TMB_parameters()`](https://rdrr.io/pkg/smsR/man/get_TMB_parameters.html)
  that replace the defaults

- seasonal:

  logical; fit the seasonal model when the operating model observes the
  catch per season. Default `TRUE`

- plusgroup:

  age of smsR's plus group, e.g. `3` for an operating model with ages 0
  to 5 and an assessment with ages 0 to 3+; `NULL` (default): the ages
  of the operating model. See
  [`smsr_data()`](https://tokami.github.io/iamse/reference/smsr_data.md)

- rec.years:

  years of the geometric mean recruitment of the forecast: calendar
  years (`dat$startYear`), or, if none is positive, years relative to
  the last assessment year, e.g. `-10:-1` for the ten years before it;
  `NULL` (default): all assessment years

- pdHess:

  logical; count a fit as converged only if its Hessian is positive
  definite as well. Default `FALSE`: the advice uses only the point
  estimates, and with several seasons smsR's catch standard deviations
  per season are often too weakly determined for a positive definite
  Hessian although the fit is good

- parms.fun:

  optional `function(parms, df)` that changes smsR's starting values
  (`smsR::getParms(df)`) before the fit, e.g.
  `function(p, df){ p$SDsurvey[] <- 0.3; p }`

- nonconvHCR:

  HCR used when the assessment fails, e.g.
  `def_hcr_conscat(set. = set)`. `NULL` (default) uses the
  constant-catch rule of
  [`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
  with its defaults.

- verbose:

  Logical; print a message when the assessment fails. Default `FALSE`.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
Put it into `set$hcr`, e.g.
`set$hcr <- list(def_hcr_ref(set. = set), def_hcr_smsr())`.

## Details

With catches observed per season (`dat$catchSeasons == dat$ns`), the
model has the seasons of the operating model; otherwise, or with
`seasonal = FALSE`, it is annual. See the internal
[`smsr_data()`](https://tokami.github.io/iamse/reference/smsr_data.md)
for the defaults of its input. Change any argument of
[`smsR::get_TMB_parameters()`](https://rdrr.io/pkg/smsR/man/get_TMB_parameters.html)
through `conf`, e.g. `conf = list(recmodel = 1, Fmaxage = 5)`. smsR's
years are those of the observations, i.e. calendar years with
`dat$startYear` (set by
[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md)):
give year-valued settings such as `blocks` or `tuneStart` in calendar
years.

With `rule = "f"`, `Ftarget` is the F of the fully selected age (the
largest F at age), as `dat$ref$Fmsy`, or with `Fscale = "fbar"` the mean
F over smsR's `Fbarage` (as the F of ICES advice); the same holds for
`Fcap`. The selectivity is smsR's F at age of the last assessment year.
With `rule = "escape"`, `Btarget` is in the units of the observed
weights at age (`obs$WAAs`), i.e. those of the operating model's
biomass. smsR's forecast uses the catch weight for the spawning stock
biomass of the following year.

## Note

Needs the package `smsR` (not on CRAN, see
<https://github.com/nissandjac/smsR>).

## See also

[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md),
[`def_hcr_sam()`](https://tokami.github.io/iamse/reference/def_hcr_sam.md)
