# Harvest control rules

## Introduction

A harvest control rule (HCR) turns the information available in a given
year into catch advice. **iamse** comes with reference rules that use
the true state of the operating model, empirical rules based on survey
indices, and rules that fit a surplus production model (SPiCT) every
year. This vignette

1.  explains how HCRs are defined, named and registered,
2.  walks through the built-in rule types,
3.  shows how to write your own rule, and
4.  compares the rules in a small MSE.

The index-based and SPiCT-based rules need the **spict** package
(`remotes::install_github("DTUAqua/spict/spict")`); without it, their
chunks are skipped.

## The stock

We use the pollack stock from the built-in life-history table, as in
[`vignette("tutorial", package = "iamse")`](https://tokami.github.io/iamse/articles/tutorial.md),
with a few changes for this vignette:

``` r

library(iamse)
data("stocklist")

dat0 <- stocklist$mlh
dat0$CVlen <- 0.1
dat0$nyE <- dat0$ny        ## observe fishing effort (used by the SPiCT rule)
dat0$depl <- 0.6           ## final historical biomass: 0.6 * Bmsy ...
dat0$depl.quant <- "Bmsy"
dat0$depl.prob <- 0.5      ## ... as the median over replicates
dat <- check_dat(dat0, verbose = FALSE)

set <- check_set()
set$nysim <- 10
set$nrep <- 20
set$seed <- 1
set$refN <- 20
set$noise$time$R <- c(0.5, 0.3, 1)   ## recruitment
set$noise$time$I <- c(0.2, 0, 1)     ## survey indices
set$noise$time$C <- c(0.05, 0, 1)    ## catch observations
set$noise$time$E <- c(0.1, 0, 1)     ## effort observations

dat <- est_ref_levels(dat, set, fmax = 5, ncores = 1)
dat$ref$Blim <- 0.5 * dat$ref$Bmsy
```

By default,
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
creates the fishing history of a developing fishery, peaking at the
natural mortality of the exploited ages.
[`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
rescales it so that the stock ends the historical period at the
depletion set in `dat$depl`, here below \\B\_{MSY}\\, which makes the
choice of rule matter:

``` r

dat <- est_depletion(dat, set, nrep = 5)
## [1] "Target depletion level as 50% quantile of 0.6 Bmsy -- Realised depletion level at 0.6 Bmsy with absolute F equal to 0.533 (1.59 * Fmsy). This corresponds to a risk of 20% (P(B[last] < B[lim])."
fhist <- max(rowSums(dat$FM)) / dat$ref$Fmsy[1]
```

## How HCRs work

An HCR is a function `function(obs, tacs = NULL, pars = NULL)` that is
called in every assessment year of the projection:

- `obs` holds the observations up to the assessment: catches (`obsC`,
  `timeC`), survey indices (`obsI`, `timeI`, one element per survey)
  and, if `dat$nyE` is set, effort (`obsE`, `timeE`).
- `tacs` is the data frame of earlier advice of this rule in this
  replicate, or `NULL` in the first year.
- `pars` holds the true state of the operating model, for reference
  rules: `bbmsy` and `ffmsy` (\\B/B\_{MSY}\\, \\F/F\_{MSY}\\), `b`
  (total biomass), `fmsy`, `bmsy`, and numbers, natural mortality,
  selectivity and weight at age-season (`n`, `m`, `sel`, `weight`).

It returns `tacs` with one row added by
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md). A
rule gives its advice either as a catch (TAC, `type = "tac"`), which the
operating model converts to the fishing mortality that takes it, as an
annual fishing mortality (`type = "f"`), which is applied directly, or
as a biomass to leave in the water (`type = "escapement"`).

The `def_hcr_*()` functions return such rules: functions of class
`"hcr"` with an identifier and a type. `set$hcr` holds the rules to
evaluate:

``` r

noF <- def_hcr_ref(set. = set)
noF
## <HCR> noF (advice as fishing mortality)
attr(noF, "id")
## [1] "noF"
```

The settings a rule was defined with travel with it, also to parallel
workers; nothing is stored in the global environment.

## Reference rules

Reference rules use the true state of the operating model and show what
could be achieved with perfect knowledge:

``` r

refFmsy <- def_hcr_ref(consF = "fmsy", set. = set)     ## F = Fmsy
refFmsy0.8 <- def_hcr_ref(fracFmsy = 0.8, set. = set)  ## F = 0.8 Fmsy
consF <- def_hcr_ref(consF = 0.05, set. = set)         ## F = 0.05
hcr_ids(list(noF, refFmsy, refFmsy0.8, consF))
## [1] "noF"         "refFmsy"     "refFmsy_0.8" "consF_0.05"
```

These are rules of type `"f"`; the realised catch is recorded as their
TAC.

## Escapement rules

An escapement rule leaves a target biomass in the water and catches the
rest.
[`def_hcr_escape()`](https://tokami.github.io/iamse/reference/def_hcr_escape.md)
sets the target on the true total biomass, at \\B\_{lim}\\, \\B\_{MSY}\\
(times `frac`) or an absolute value: every year, the operating model
fishes at the F that leaves the target at the end of the year, and does
not fish while the stock is below it. Without a cap, a stock far above
the target is fished down within one year; `Fcap` limits the annual F,
e.g. to \\F\_{MSY}\\:

``` r

escape <- def_hcr_escape(target = "bmsy", Fcap = "fmsy", set. = set)
escape
## <HCR> escape_bmsy_capFmsy (advice as escapement biomass)
```

Escapement strategies are common for short-lived stocks, whose
recruitment depends on the spawners left behind.

## Constant catch

[`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
keeps the mean catch of the last `clyears` years before the first
assessment, or a given `constantC`:

``` r

conscat <- def_hcr_conscat(set. = set)
```

It is also the fallback of the SPiCT rules: when an assessment does not
converge, the advice of the year is taken from the rule given as
`nonconvHCR`, by default a constant-catch rule with the default
settings.

## Index-based rules

[`def_hcr_index()`](https://tokami.github.io/iamse/reference/def_hcr_index.md)
defines a “2 over 3” type rule: the advice is the reference catch times
the ratio of the mean of the last `x` index values to the mean of the
`y` values before those,

\\ \text{TAC}\_{y+1} = C\_\text{ref} \\ \frac{\bar I\_{\text{last }
x}}{\bar I\_{\text{previous } y}}, \\

with the change limited to `lower` and `upper` times the reference catch
(stability clause, by default \\-20\\\\ and \\+20\\\\). The reference
catch is the previous advice (`clType = "TAC"`) or the mean of the last
`clyears` observed catches (`clType = "observed"`). With several
surveys, the ratio is the mean of the ratios of the individual surveys.

``` r

r23 <- def_hcr_index(id = "r23", x = 2, y = 3)
```

The column `hitSC` of the returned `tacs` records whether the lower (1)
or upper (2) stability bound was hit.

## SPiCT-based rules

[`def_hcr_spict_ices()`](https://tokami.github.io/iamse/reference/def_hcr_spict_ices.md)
fits a SPiCT model to the catches and a CPUE index derived from catch
and effort, and applies the ICES advice rule for category 1 stocks
assessed with a surplus production model: a catch fractile below the
median, a hockey-stick on \\B/B\_{MSY}\\, and zero catch when the
biomass is more likely than not below \\B\_{lim}\\. The rule needs
effort observations, hence `dat$nyE` above.

``` r

spictICES <- def_hcr_spict_ices(id = "spict-ICES", set. = set)
```

A SPiCT fit is rejected when the optimiser does not converge, the
uncertainties are not finite or the advice cannot be derived; the advice
of that year then comes from `nonconvHCR`. The column `id` of `tacs`
records which rule gave the advice, `conv` whether the assessment was
accepted, and
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)
drops replicates with rejected assessments before computing performance
metrics.
[`def_hcr_spict()`](https://tokami.github.io/iamse/reference/def_hcr_spict.md)
is an older SPiCT rule with more options: fractiles for catch,
\\F/F\_{MSY}\\ and \\B/B\_{MSY}\\, biomass breakpoints and safeguards,
stability clauses and precautionary reductions.

Fitting SPiCT in every year of every replicate is by far the slowest
part of an MSE with these rules: with the released spict, a few seconds
per assessment. The `iamse` branch of spict
(`remotes::install_github("tokami/spict/spict", ref = "iamse")`) is
appreciably faster, see
[`?def_hcr_spict_ices`](https://tokami.github.io/iamse/reference/def_hcr_spict_ices.md).
This vignette therefore runs the SPiCT rule separately, with few
replicates, below.

## Writing your own rule

[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md) turns a
function with the signature above into a rule. As an example, a
hockey-stick rule with perfect knowledge: fish at \\F\_{MSY}\\ when the
biomass is above \\0.5\\B\_{MSY}\\ and reduce F linearly below. It gives
its advice as a fishing mortality:

``` r

hockeystick <- hcr(function(obs, tacs = NULL, pars = NULL){
  ftarget <- pars$fmsy * min(1, pars$bbmsy / 0.5)
  get_tacs(tacs. = tacs, id. = "hockeystick", F. = ftarget, obs. = obs)
}, id = "hockeystick", type = "f")
```

[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)
adds the new row to `tacs`. A rule that gives a catch passes it as
`TAC.` and uses `type = "tac"` (the default). Rules based on
observations only would use `obs` instead of `pars`.

## Comparing the rules

``` r

set$hcr <- list(noF, refFmsy, refFmsy0.8, hockeystick, escape)
if(has.spict) set$hcr <- c(set$hcr, list(conscat, r23))

res <- run_mse(dat, set, verbose = FALSE)
```

``` r

plot_iamse(dat, set, res)
```

![](hcrs_files/figure-html/unnamed-chunk-11-1.png)

``` r

mets <- est_metrics(res, dat, set, mets = c("catch", "risk", "aavc"))
round(sapply(mets, function(x) x[, "mu"]), 3)
##         noF  refFmsy refFmsy_0.8 hockeystick escape_bmsy_capFmsy  conscat
## catch 0.000 1057.852     972.660    1057.852            1041.774 1021.203
## risk  0.005    0.015       0.010       0.015               0.005    0.135
## aavc  0.000    0.076       0.079       0.076               0.285    0.043
##            r23
## catch 1173.125
## risk     0.165
## aavc     0.166
```

``` r

par(mfrow = c(1, 2))
plot_iamse_tradeoff(mets, c("catch", "risk"), plot.legend = FALSE)
plot_iamse_tradeoff(mets, c("catch", "aavc"))
```

![](hcrs_files/figure-html/unnamed-chunk-13-1.png)

The stock starts at \\0.6\\B\_{MSY}\\ after years of fishing at up to
1.6 times \\F\_{MSY}\\. The reference rules rebuild the stock; the
hockey-stick rule fishes at \\F\_{MSY}\\ once the biomass is above
\\0.5\\B\_{MSY}\\, so here it is close to `refFmsy`. The constant-catch
rule keeps the historical catch, below the catch at \\F\_{MSY}\\ once
the stock has recovered, and the most stable. The index rule reacts to
the indices only, with each change limited to 20%: it raises the catch
while the stock recovers and overshoots, then has to cut it again, which
gives a variable catch and a high risk. The escapement rule does not
fish until the stock reaches \\B\_{MSY}\\, so it rebuilds fastest, and
then fishes at up to \\F\_{MSY}\\: it has the lowest risk of the fishing
rules at a catch close to that of `refFmsy`, but the catch follows every
change of recruitment and varies most from year to year.

The advice of every rule and replicate is in `tacs`. For the index rule,
`n.est` is the index ratio and `hitSC` flags the stability clause:

``` r

head(res[["r23"]][[1]]$tacs[, c("TAC1", "hitSC", "n.est")])
##        TAC1 hitSC     n.est
## 1 1618.5127     2 1.3848936
## 2 1888.5647     0 1.1668519
## 3 1776.5928     0 0.9407106
## 4 1421.2742     1 0.6205834
## 5 1137.0194     1 0.2708957
## 6  909.6155     1 0.1676984
```

## Running the SPiCT rule

The SPiCT rule with two replicates and five years:

``` r

set2 <- set
set2$nrep <- 2
set2$nysim <- 5
set2$hcr <- list(spictICES)
resS <- suppressWarnings(run_mse(dat, set2, verbose = FALSE))
```

`fmfmsy.est` and `bpbmsy.est` are the assessed \\F/F\_{MSY}\\ and
\\B/B\_{MSY}\\ at the end of the data. Next to them, the true
\\B/B\_{MSY}\\ of the operating model at the end of the last data year:

``` r

ny <- dat$ny
tabs <- lapply(resS[["spict-ICES"]], function(r){
  tc <- r$tacs[, c("TAC1", "id", "conv", "fmfmsy.est", "bpbmsy.est")]
  tc$bbmsy.true <- r$TSBfinal[ny + seq_len(nrow(tc)) - 1] / dat$ref$Bmsy[1]
  tc
})
lapply(tabs, function(x) transform(x, TAC1 = round(TAC1),
                                   bbmsy.true = round(bbmsy.true, 2)))
## $`1`
##   TAC1         id conv fmfmsy.est bpbmsy.est bbmsy.true
## 1  932 spict-ICES TRUE       1.61       0.43       0.85
## 2  947 spict-ICES TRUE       1.24       0.57       0.75
## 3  771 spict-ICES TRUE       1.21       0.52       0.72
## 4 1011 spict-ICES TRUE       0.89       0.67       0.70
## 5  765 spict-ICES TRUE       1.25       0.50       0.67
## 
## $`2`
##   TAC1         id conv fmfmsy.est bpbmsy.est bbmsy.true
## 1  812 spict-ICES TRUE       1.14       0.78       0.69
## 2  961 spict-ICES TRUE       0.86       0.92       0.65
## 3 1027 spict-ICES TRUE       0.93       0.93       0.65
## 4 1073 spict-ICES TRUE       0.89       0.96       0.70
## 5 1143 spict-ICES TRUE       0.94       0.99       0.67
```

Rows with `id` `conscat` and `conv = FALSE` are years in which the
assessment was rejected and the fallback gave the advice; here 0 of 10
assessments. With few years of data the assessed stock status can be far
from the truth, compare `bpbmsy.est` with `bbmsy.true`. Rejection rate
and bias of the assessment are performance characteristics of a
SPiCT-based rule in their own right, and usually need many more
replicates than shown here.

## Practical notes

- `set$hcr` is a list of rules, e.g.
  `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_index(id = "r23"))`;
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
  stops if an identifier is duplicated. The results are named by the
  identifiers (`hcr_ids(set$hcr)`).
- `set$assessmentInterval` sets the number of years between assessments;
  the advice then covers the years until the next assessment.
- With `run_mse(..., ncores = 2)` the rules are sent to the workers with
  `set$hcr`. A custom rule defined in the global environment that uses
  other global objects needs them named in `globals`.
