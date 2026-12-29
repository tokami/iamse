# Conditioning on an assessment

## Introduction

An operating model for a real stock should reproduce the stock’s
history: its historical fishing mortality determines where the
projections start and how the stock got there.
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
takes the historical biomass from a fitted SPiCT assessment and finds
the fishing mortality that makes the age-structured operating model
follow it. Life-history parameters and selectivity are taken as given;
fishing mortality is the only quantity estimated. The operating model is
taped with RTMB, so the estimation uses exact gradients.

The same works with the age-structured assessments SAM,
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
(see [the section on SAM](#conditioning-on-a-sam-assessment)), and smsR,
[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md)
(see [the last section](#conditioning-on-an-smsr-assessment)).

This article

1.  sets up a stock and a SPiCT fit,
2.  checks that the two can be aligned,
3.  conditions the operating model, first deterministically and then per
    replicate,
4.  explains the diagnostics and the options, and
5.  runs an MSE on the conditioned operating model.

## Stock and settings

``` r

library(iamse)
## Registered S3 method overwritten by 'iamse':
##   method    from           
##   print.hcr stockassessment
suppressPackageStartupMessages(library(spict))
```

``` r

data("stocklist")

dat0 <- stocklist$cod
dat0$CVlen <- 0.1
dat0$ny <- 35
dat <- check_dat(dat0, verbose = FALSE)

set <- check_set()
set$nrep <- 5
set$refN <- 20
set$recordLast <- 1     ## required: biomass is compared at the end of the year
set$seed <- 1
set$noise$time$R <- c(0.5, 0.3, 1)   ## recruitment deviations
set$noise$time$I <- c(0.2, 0, 1)
set$noise$time$C <- c(0.05, 0, 1)
```

`set$recordLast = 1` makes the operating model record the exploitable
biomass at the end of each year, which is the quantity compared with the
assessment.

The conditioning matches the relative biomass \\B/B\_{MSY}\\, so the
operating model needs its own reference points, including
\\ESB\_{MSY}\\, the exploitable biomass at \\F\_{MSY}\\:

``` r

dat <- est_ref_levels(dat, set, fmax = 5, ncores = 1,
                                 get.final = TRUE)
dat$ref$Blim <- 0.2 * dat$ref$B0
dat$ref[1, c("Fmsy", "MSY", "Bmsy", "ESBmsy", "B0")]
##        Fmsy      MSY     Bmsy   ESBmsy      B0
## 1 0.2020847 77496.25 384363.4 240630.2 1019136
```

## A SPiCT fit

In a real application the SPiCT fit is the stock’s assessment. Here we
make one by simulating a known fishing history, up to almost twice
\\F\_{MSY}\\ and back, and fitting SPiCT to the simulated catches and
survey index. Knowing the true fishing mortality lets us check the
result.

``` r

Ftrue <- dat$ref$Fmsy[1] * c(seq(0.25, 1.8, length.out = 22),
                             seq(1.70, 0.9, length.out = 13))
dat$FM <- matrix(Ftrue / dat$ns, dat$ny, dat$ns)
pop <- init_pop(dat, set, verbose = FALSE)

inp <- list(obsC  = pop$obs$obsC,
            timeC = pop$obs$timeC,
            obsI  = pop$obs$obsI[[1]],
            timeI = pop$obs$timeI[[1]],
            dteuler = 1/8)
inp <- check.inp(inp, verbose = FALSE)
inp$priors$logalpha <- c(0, 0, 0)
inp$priors$logbeta  <- c(0, 0, 0)
inp$priors$logn     <- c(log(2) - 0.5^2/2, 0.5, 1)
inp$priors$logsdb   <- c(log(0.1) - 0.5^2/2, 0.5, 1)
fit <- fit.spict(inp)
fit$opt$convergence   ## 0: converged
## [1] 0
```

## Aligning the operating model and the assessment

The operating model’s `dat$ny` historical years are mapped onto the
**last** `dat$ny` years of the assessment; the assessment may be longer.
[`check_spict_dat()`](https://tokami.github.io/iamse/reference/check_spict_dat.md)
checks this and everything else the conditioning assumes: annual
catches, annual dimensions of `dat` that match, the reference points,
and `set$recordLast`. It stops with an explanation if something does not
fit.

``` r

check_spict_dat(dat, set, fit)
```

[`get_spict_targets()`](https://tokami.github.io/iamse/reference/get_spict_targets.md)
extracts what the operating model is fitted to: the relative biomass at
the end of each year (`bbmsy`), and for comparison the relative fishing
mortality (`ffmsy`) and the predicted catch relative to MSY (`cmsy`):

``` r

tg <- get_spict_targets(fit, dat, set, verbose = FALSE)
str(tg[c("bbmsy", "ffmsy", "cmsy", "years", "MSY", "Fmsy")])
## List of 6
##  $ bbmsy: num [1:35] 1.25 1.33 1.31 1.34 1.43 ...
##  $ ffmsy: num [1:35] 0.364 0.427 0.491 0.51 0.647 ...
##  $ cmsy : num [1:35] 0.427 0.562 0.652 0.665 0.911 ...
##  $ years: num [1:35] 1 2 3 4 5 6 7 8 9 10 ...
##  $ MSY  : num 107202
##  $ Fmsy : num 0.29
```

## Conditioning

With `nrep = 1`, the deviations of the operating model are all zero
(deterministic recruitment), which is the quickest way to see whether a
stock can be conditioned at all:

``` r

res1 <- condition_on_spict(dat, set, fit, nrep = 1, verbose = FALSE)
res1
## Operating model conditioned on a spict assessment
##   replicates      : 1 (all converged)
##   historic years  : 35 (1-35 of 35 assessment years)
##   method / target : rw / bbmsy
##   F random walk sd: 0.166
##   fitted   log rmse : ESB/ESBmsy             0.055
##   unfitted log rmse : C/MSY                  0.275
##   Bmsy / unfished : 0.292 (operating model) vs 0.414 (assessment)
##   F/Fmsy last year: 0.934 (operating model) vs 1.08 (assessment)
```

``` r

plot_iamse_conditioning(res1)
```

![](conditioning_files/figure-html/unnamed-chunk-9-1.png)

The operating model is solid, the assessment dashed; the shaded interval
of \\ESB/ESB\_{MSY}\\ is the assessment’s 95% confidence interval. With
several replicates, the band of the operating model spans their range.

For the MSE, every replicate needs its own fishing history: with
recruitment deviations, the fishing mortality that reproduces the
assessment’s biomass differs between replicates. With `nrep > 1`,
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
draws one set of deviations per replicate and estimates the fishing
mortality conditional on it:

``` r

res <- condition_on_spict(dat, set, fit, nrep = set$nrep, verbose = FALSE)
res
## Operating model conditioned on a spict assessment
##   replicates      : 5 (all converged)
##   historic years  : 35 (1-35 of 35 assessment years)
##   method / target : rw / bbmsy
##   F random walk sd: 0.166
##   fitted   log rmse : ESB/ESBmsy             0.0785
##   unfitted log rmse : C/MSY                  0.369
##   Bmsy / unfished : 0.292 (operating model) vs 0.414 (assessment)
##   F/Fmsy last year: 1.24 (operating model) vs 1.08 (assessment)
plot_iamse_conditioning(res)
```

![](conditioning_files/figure-html/unnamed-chunk-10-1.png)

## Diagnostics

**Fit.** The conditioned operating model follows the assessment’s
relative biomass closely (`fitted log rmse` above).

**Catch.** Catch is simulated, but it is not part of the objective. For
a given operating model, fishing mortality determines biomass and catch
together, and the production of an age-structured model is not the
assessment’s surplus production curve, so in general both cannot be
matched. The catch panel and `unfitted log rmse` show how far apart the
two models are.

**\\B\_{MSY}\\ relative to the unfished biomass.** `res$bmsy.frac`
compares \\ESB\_{MSY}/ESB_0\\ of the operating model with \\B\_{MSY}/K\\
of the assessment:

``` r

res$bmsy.frac
##        om     spict 
## 0.2923582 0.4140647
```

When these differ a lot, the two models disagree about where
\\B\_{MSY}\\ lies, and matching \\B/B\_{MSY}\\ transfers the
assessment’s *perceived status* to the operating model rather than its
biomass trajectory.

**Convergence.** `res$conv` holds the convergence information of every
replicate. Replicates that do not converge are restarted from jittered
starting values (`maxtries`).

## Comparison with the truth

Because the “assessment” here was fitted to data simulated from the
operating model, the true relative biomass and fishing mortality are
known:

``` r

bb.true <- pop$ESBfinal / dat$ref$ESBmsy[1]
round(rbind(true = bb.true, spict = tg$bbmsy)[, c(1, 10, 22, 30, 35)], 2)
##       [,1] [,2] [,3] [,4] [,5]
## true  2.73 2.55 0.70 0.56 0.95
## spict 1.25 1.20 0.39 0.39 0.61
```

The production curve of SPiCT, with a prior on its shape parameter \\n\\
around 2, puts \\B\_{MSY}\\ near half of the unfished biomass; in the
age-structured operating model it is much lower (`bmsy.frac`). Here the
assessment nevertheless follows the true \\B/B\_{MSY}\\ during the
development of the fishery and sees the stock somewhat less depleted at
the end.

An alternative that does not use the level of \\B/B\_{MSY}\\ at all is
`target = "shape"` (match the shape of the biomass trajectory, both
series divided by their geometric mean) together with `method = "scale"`
(keep the assessment’s pattern of fishing mortality and estimate only
its level):

``` r

resSS <- condition_on_spict(dat, set, fit, nrep = 1, target = "shape",
                            method = "scale", verbose = FALSE)
resSS
## Operating model conditioned on a spict assessment
##   replicates      : 1 (all converged)
##   historic years  : 35 (1-35 of 35 assessment years)
##   method / target : scale / shape
##   F random walk sd: 0.166
##   fitted   log rmse : ESB/ESBmsy, shape only 0.125
##   level offset      : 1.49 (operating model / assessment, not fitted)
##   unfitted log rmse : C/MSY                  0.264
##   Bmsy / unfished : 0.292 (operating model) vs 0.414 (assessment)
##   F/Fmsy last year: 0.897 (operating model) vs 1.08 (assessment)
```

``` r

ratio <- function(f) exp(mean(log(f / Ftrue)))  ## geometric mean F / Ftrue
c(bbmsy.rw = ratio(res1$FM[1, ]), shape.scale = ratio(resSS$FM[1, ]))
##    bbmsy.rw shape.scale 
##    1.283356    1.024309

matplot(1:dat$ny, t(res$FM), type = "l", lty = 1, col = "grey70",
        xlab = "Year", ylab = "Fishing mortality",
        ylim = c(0, max(res$FM, Ftrue)))
lines(1:dat$ny, resSS$FM[1, ], lwd = 2, col = "steelblue")
lines(1:dat$ny, Ftrue, lwd = 2)
legend("topleft", c("target bbmsy (replicates)", "target shape, method scale",
                    "true"),
       col = c("grey70", "steelblue", "black"), lwd = c(1, 2, 2), bty = "n")
```

![](conditioning_files/figure-html/unnamed-chunk-14-1.png)

For this stock, the default (`target = "bbmsy"`, `method = "rw"`)
recovers the true fishing mortality well (geometric mean ratio 1.28),
while the shape fit underestimates it (1.02). Which option works better
depends on the stock and the assessment; with a real assessment the
truth is unknown, so check `bmsy.frac` and the catch panel, and compare
the options. In a real application the gap in \\B\_{MSY}/B_0\\ can also
point to the operating model: its life history, selectivity or
stock-recruitment relationship may not fit the stock.

## Rescaling the operating model

`rescale.R0 = TRUE` scales `dat$R0` so that the operating model’s MSY
matches the assessment’s. This changes neither the fishing mortality nor
any relative quantity, but the reference points have to be estimated
again afterwards, from `res$dat`:

``` r

resR <- condition_on_spict(dat, set, fit, nrep = 1, rescale.R0 = TRUE,
                           verbose = FALSE)
## dat$R0 scaled by 1.383 so that the operating model's MSY matches the assessment's. Reference levels have to be re-estimated (est_ref_levels()); fishing mortality and all relative quantities are unchanged.
c(R0 = dat$R0, R0.rescaled = resR$dat$R0)
##          R0 R0.rescaled 
##     1000000     1383324
```

## MSE on the conditioned operating model

The conditioned fishing mortality goes into
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) with
`fest`, and the deviations it is conditional on into `set$errs`. The
historical fishing mortality is already conditioned, so it gets no
further noise. For this stock, the comparison above argues for the
default options, with which the replicates in `res` were conditioned:

``` r

set$noise$time$F <- c(0, 0, 1)
set$errs <- res$errs
set$nysim <- 15

set$hcr <- list(def_hcr_ref(set. = set),
                def_hcr_ref(consF = "fmsy", set. = set))

resMSE <- run_mse(dat, set, fest = res$FM, verbose = FALSE)
```

``` r

plot_iamse(dat, set, resMSE)
```

![](conditioning_files/figure-html/unnamed-chunk-18-1.png)

Every replicate starts from the end of its own conditioned history, so
the spread at the start of the projection reflects the uncertainty about
the stock’s current state, given the assessment.

## Conditioning on a SAM assessment

SAM (package *stockassessment*) is an age-structured assessment. It
estimates the fishing mortality at age, the spawning stock biomass and
the recruitment of every year, so
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md)
can use more of it than
[`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)
can of a SPiCT fit:

- **Selectivity**: with `sel = "year"` (the default), the selectivity of
  each year is SAM’s F at age relative to its maximum; `sel = "mean"`
  uses their average, `sel = "none"` keeps `dat$sel`.
- **Fishing mortality**: one F per year, the F of the fully selected
  age, starting from SAM’s.
- **Spawning stock biomass** at the start of the year is the target. Its
  shape is fitted; `rescale.R0 = TRUE` (the default) then scales
  `dat$R0` so that the level matches as well.
- **Recruitment**: with `rec = TRUE` (the default), the recruitment
  deviations of each year are estimated as well, so that the operating
  model’s recruitment follows SAM’s.
- **Survival**: with `survival = TRUE` (not the default), SAM’s
  estimated process error on survival is applied to the numbers at age
  of the history, and `noiseN` of the result is the setting for
  `set$noise$time$N` that continues it in the projection.

Growth, weight, maturity and natural mortality stay those of `dat`, and
the catch is again a diagnostic, not a target.

Here SAM is fitted to the catch and survey numbers at age of the
simulated stock from above:

``` r

setS <- check_set()
setS$seed <- 1
setS$recordLast <- 1
setS$noise$time$R <- c(0.5, 0.3, 1)
setS$noise$time$CmvA <- c(0.1, 0, 1)   ## catch at age
setS$noise$time$ImvA <- c(0.2, 0, 1)   ## survey at age
popS <- init_pop(dat, setS, verbose = FALSE)

o <- popS$obs
samdat <- stockassessment::setup.sam.data(
  surveys = o$obsIA, residual.fleet = o$obsCA,
  prop.mature = o$propMature, stock.mean.weight = o$WAAs,
  catch.mean.weight = o$WAAc, dis.mean.weight = o$WAAc,
  land.mean.weight = o$WAAc, prop.f = o$propFemale, prop.m = o$propFemale,
  natural.mortality = o$obsMAA, land.frac = o$landFrac)
conf <- stockassessment::defcon(samdat)
## the operating model's F at age is separable: SAM's default correlation of
## F between ages goes to 1 and its Hessian becomes singular
conf$corFlag <- 0
## sam.fit() prints the optimiser's trace; capture.output() hides it
invisible(capture.output(
  samfit <- stockassessment::sam.fit(samdat, conf,
                                     stockassessment::defpar(samdat, conf),
                                     silent = TRUE)))
```

``` r

resS <- condition_on_sam(dat, setS, samfit, nrep = 1, verbose = FALSE)
resS
## Operating model conditioned on a SAM assessment
##   replicates        : 1 (all converged)
##   historic years    : 35 (1-35 of 35 assessment years)
##   method / sel      : rw / year
##   F random walk sd  : 0.142
##   fitted   log rmse : SSB, shape 0.0255
##                       recruitment, shape 0.0699
##   R0 scaled by      : 0.7194
##   unfitted log rmse : catch 0.0874
##   F last year       : 0.237 (operating model) vs 0.238 (assessment, largest F at age)
```

``` r

plot_iamse_conditioning(resS)
```

![](conditioning_files/figure-html/unnamed-chunk-22-1.png)

The fishing mortality of the operating model can be compared with the
truth of this simulation:

``` r

round(exp(mean(log(resS$FM[1, ] / Ftrue))), 2)   ## geometric mean F / Ftrue
## [1] 1.16
```

`resS$dat` has SAM’s selectivity and the rescaled `R0`, so the reference
points have to be estimated again before the MSE; the rest is as above:

``` r

datS <- est_ref_levels(resS$dat, setS)
setS$noise$time$F <- c(0, 0, 1)
setS$errs <- resS$errs
resMSE <- run_mse(datS, setS, fest = resS$FM)
```

With `sel = "year"`,
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
computes reference points for each year with a different selectivity,
which takes longer; `sel = "mean"` gives a single set.

## Conditioning on an smsR assessment

smsR is the seasonal single-species version of the stock assessment
model SMS. Like SAM, it estimates fishing mortality at age, spawning
stock biomass and recruitment, and
[`condition_on_smsr()`](https://tokami.github.io/iamse/reference/condition_on_smsr.md)
works exactly like
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md),
with the same arguments (`sel`, `rec`, `rescale.R0`, `method`, …) and
the same result. Two things differ:

- smsR’s F at age is seasonal. The fitted F is the largest **annual** F
  at age, the sum over smsR’s seasons; in the history the operating
  model spreads the annual F evenly over its seasons, and the seasonal
  pattern goes into the selectivity: with as many seasons as smsR (and
  smsR’s calendar), each age-season group gets smsR’s F of its age and
  season (`seasonal = TRUE`, the default), otherwise the annual F at age
  in all seasons. Leave `dat$Fseason` at 1 then, or the projection
  applies the seasonal pattern twice.
- smsR’s F is not a random walk, so the default standard deviation of
  the operating model’s random walk of log F (`sdF`) is that of the
  year-to-year changes of smsR’s largest F at age.

smsR’s recruitment is the number at its youngest age in the season of
recruitment;
[`get_smsr_targets()`](https://tokami.github.io/iamse/reference/get_smsr_targets.md)
aligns it with the operating model’s recruits. As with SAM, the life
history stays that of `dat`, and the catch is a diagnostic, not a
target.

Here smsR is fitted to the catch and survey numbers at age of the
simulated stock from above. The internal
[`smsr_data()`](https://tokami.github.io/iamse/reference/smsr_data.md)
builds smsR’s input from the operating model’s observations, as the rule
[`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
does in the projection; with an operating model that observes catches
per season (`catchSeasons == ns > 1`) the fit would be seasonal, here it
is annual.

``` r

setM <- check_set()
setM$seed <- 1
setM$recordLast <- 1
setM$noise$time$R <- c(0.5, 0.3, 1)
setM$noise$time$CmvA <- c(0.1, 0, 1)   ## catch at age
setM$noise$time$ImvA <- c(0.2, 0, 1)   ## survey at age
popM <- init_pop(dat, setM, verbose = FALSE)

dfM <- iamse:::smsr_data(popM$obs)
## runAssessment() prints the optimiser's trace and a message
invisible(capture.output(suppressMessages(
  smsfit <- smsR::runAssessment(dfM, smsR::getParms(dfM), silent = TRUE))))
smsfit$opt$convergence   ## 0: converged
## [1] 0
```

``` r

resM <- condition_on_smsr(dat, setM, smsfit, nrep = 1, verbose = FALSE)
resM
## Operating model conditioned on an smsR assessment
##   replicates        : 1 (all converged)
##   historic years    : 35 (1-35 of 35 assessment years)
##   method / sel      : rw / year
##   F random walk sd  : 0.0888
##   fitted   log rmse : SSB, shape 0.0205
##                       recruitment, shape 0.0583
##   R0 scaled by      : 1.087
##   unfitted log rmse : catch 0.0996
##   F last year       : 0.197 (operating model) vs 0.189 (assessment, largest F at age)
```

``` r

plot_iamse_conditioning(resM)
```

![](conditioning_files/figure-html/unnamed-chunk-28-1.png)

The fishing mortality of the operating model compared with the truth of
this simulation:

``` r

round(exp(mean(log(resM$FM[1, ] / Ftrue))), 2)   ## geometric mean F / Ftrue
## [1] 1.04
```

The MSE then follows as for SAM: estimate the reference points again
from `resM$dat` (selectivity and `R0` have changed), switch off the
noise of the historical F, and pass `resM$errs` and `resM$FM`:

``` r

datM <- est_ref_levels(resM$dat, setM)
setM$noise$time$F <- c(0, 0, 1)
setM$errs <- resM$errs
setM$hcr <- list(def_hcr_ref(set. = setM), def_hcr_smsr())
resMSE <- run_mse(datM, setM, fest = resM$FM)
```

[`def_hcr_smsr()`](https://tokami.github.io/iamse/reference/def_hcr_smsr.md)
fits smsR to the operating model’s observations in every assessment year
of the projection and, by default (`rule = "sq"`), advises the catch at
status quo F; see [its
documentation](https://tokami.github.io/iamse/reference/def_hcr_smsr.html)
for the F-target and escapement rules.
