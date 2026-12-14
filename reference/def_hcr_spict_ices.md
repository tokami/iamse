# Define an ICES-style SPiCT harvest control rule

`def_hcr_spict_ices()` defines a harvest control rule that fits a SPiCT
assessment to the observations of the current MSE year and derives the
TAC with the ICES advice rule for category 1 stocks assessed with a
stochastic surplus-production model, following the ICES technical
guidelines (May 2025).

## Usage

``` r
def_hcr_spict_ices(
  id = "spict-ICES",
  fractiles = list(catch = 0.35, ffmsy = 0.5, bbmsy = 0.5),
  breakpointB = c(0, 0.5),
  blim = 0.3,
  evalBlim = TRUE,
  dteuler = 1/4,
  priorlogn = c(log(2) - 0.5^2/2, 0.5, 1),
  priorlogr = c(0, 0, 0),
  priorlogbkfrac = c(0, 0, 0),
  priorlogsdc = c(log(0.2) - 0.5^2/2, 0.5, 1),
  priorlogsdb = c(log(0.1) - 0.5^2/2, 0.5, 1),
  priorlogsdf = c(0, 0, 0),
  priorlogalpha = c(0, 0, 0),
  priorlogbeta = c(0, 0, 0),
  assessmentInterval = set.$assessmentInterval,
  manstartdY = 0,
  maxCV = 10,
  reportmode = NA,
  nonconvHCR = NULL,
  set. = check_set(),
  env = NULL,
  dbg = 0
)
```

## Arguments

- id:

  Character string identifying the HCR. Used as the name of the created
  function, in `set$hcr`, and in summaries and plots.

- fractiles:

  Named list of fractiles applied to the predicted catch (`catch`), to
  \\F/F\_{MSY}\\ (`ffmsy`) and to \\B/B\_{MSY}\\ (`bbmsy`) when deriving
  the advice. Values below 0.5 make the advice more precautionary.
  Default `list(catch = 0.35, ffmsy = 0.5, bbmsy = 0.5)`, the ICES
  default catch fractile.

- breakpointB:

  Numeric vector of length two, `c(lower, trigger)`, giving the
  breakpoints of the hockey-stick in units of \\B\_{MSY}\\: below
  `lower` the advice is zero, between `lower` and `trigger` the target
  fishing mortality is reduced linearly. Default `c(0, 0.5)`, i.e. the
  `MSY B_trigger` rule at half of \\B\_{MSY}\\. Use `c(0, 1)` to put the
  trigger at \\B\_{MSY}\\.

- blim:

  Biomass limit in units of \\B\_{MSY}\\ used for the zero-catch rule.
  Default `0.3`.

- evalBlim:

  Logical; if `TRUE` (default), set the advice to zero when \\P(B \>
  blim \cdot B\_{MSY})\\ at the start of the management period is
  `<= 0.5`. Set to `FALSE` to switch the rule off and isolate its
  effect.

- dteuler:

  Euler time step of the SPiCT fit. Default `1/4`.

- priorlogn, priorlogr, priorlogbkfrac, priorlogsdc, priorlogsdb,
  priorlogsdf, priorlogalpha, priorlogbeta:

  Priors of the SPiCT assessment, each a numeric vector
  `c(log mean, log sd, use)` where `use = 0` switches the prior off. The
  defaults switch off `alpha` and `beta` (so that the observation error
  is estimated), put a moderately informative prior on `n`, `sdc` and
  `sdb`, and leave `r` and `bkfrac` unconstrained. A prior on `r` is
  usually needed for short time series, e.g.
  `priorlogr = c(log(0.2), 0.5, 1)`.

- assessmentInterval:

  Positive integer giving the number of years covered by one piece of
  advice. Values greater than one produce one TAC per year of the
  management period. Defaults to `set.$assessmentInterval`.

- manstartdY:

  Number of years between the last observation and the start of the
  management period, i.e. the length of the intermediate period. Default
  `0`.

- maxCV:

  Reject the assessment when the CV of `K` or `m` exceeds this value.
  Default `10`.

- reportmode:

  SPiCT report mode for the assessment: `NA` (default) detects what the
  installed spict supports, see the Report mode section; `0` reports
  every state and works everywhere but is slower; `1` is faster and
  needs the `iamse` branch of spict.

- nonconvHCR:

  HCR used when the assessment fails, e.g.
  `def_hcr_conscat(set. = set)`. `NULL` (default) uses the
  constant-catch rule of
  [`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
  with its defaults. The name of an HCR function in the global
  environment is accepted from earlier versions.

- set.:

  An `iamse` settings list as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

- env:

  Deprecated. If an environment, the rule is also assigned there under
  its identifier, as in earlier versions. Default `NULL`.

- dbg:

  Integer; `> 1` opens a browser after the fit and keeps the full SPiCT
  report so that `plot(fit)` works. Default `0`.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
Put it into `set$hcr`, e.g.
`set$hcr <- list(def_hcr_ref(set. = set), def_hcr_spict_ices(set. = set))`.

## Details

Relative to
[`def_hcr_spict()`](https://tokami.github.io/iamse/reference/def_hcr_spict.md),
which calls
[`spict::get.TAC()`](https://rdrr.io/pkg/spict/man/add.man.scenario.html),
this rule

- derives the advice with
  [`spict::add.man.scenario()`](https://rdrr.io/pkg/spict/man/add.man.scenario.html),
  so that the intermediate year is handled explicitly through an assumed
  catch,

- sets the advice to zero when the biomass at the **start** of the
  management period is more likely than not to be below `blim * Bmsy`,
  and

- splits a multi-annual management period into one TAC per year, rather
  than issuing a single TAC for the whole period.

The function returns the HCR (see
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)); add it to
the rules of a run with
`set$hcr <- c(set$hcr, list(def_hcr_spict_ices(set. = set)))`.

## Convergence

The SPiCT fit is rejected, and `nonconvHCR` used instead, when the
optimiser does not converge, when any of the quantities needed for the
advice is `NA`, when the standard deviations are not finite, or when the
CV of `K` or `m` exceeds `maxCV`. The rejection is recorded in the
`conv` column of the returned `tacs` data frame, so a run can be
filtered afterwards with
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md).

## Report mode

The rule needs the `logCpred` time series, the annual catch of the
management scenario and `logBpBmsy`, and it derives the advice with
[`spict::add.man.scenario()`](https://rdrr.io/pkg/spict/man/add.man.scenario.html).

In the released spict, `add.man.scenario()` validates the fit with
`check.man()` at that function's default `reportmode0 = TRUE` and so
refuses to run on anything but a `reportmode = 0` fit, which also does
not report `logCpred` as a series. The `iamse` branch
(`remotes::install_github("tokami/spict/spict", ref = "iamse")`) passes
`reportmode0 = FALSE` and `ADREPORT`s `logCpred` and `logBBmsy` under
reportmode 1, which is appreciably faster.

`reportmode = NA` (the default) detects which of the two is installed
with
[`spict_reportmode1_ok()`](https://tokami.github.io/iamse/reference/spict_reportmode1_ok.md)
and uses the fast path when it is available. Set it to 0 or 1 to
override. Do not silently run with a mode the installed spict cannot
serve: every advice year would fall back to `nonconvHCR` and the results
would look plausible but be constant catch throughout.

## See also

[`def_hcr_spict()`](https://tokami.github.io/iamse/reference/def_hcr_spict.md),
[`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
