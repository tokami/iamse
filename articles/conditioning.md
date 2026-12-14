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

The same works with an age-structured SAM assessment,
[`condition_on_sam()`](https://tokami.github.io/iamse/reference/condition_on_sam.md);
see [the last section](#conditioning-on-a-sam-assessment).

This vignette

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

dat0 <- stocklist$mlh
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
##        Fmsy      MSY     Bmsy   ESBmsy       B0
## 1 0.3344218 1276.306 4232.281 2682.109 15904.53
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
##  $ bbmsy: num [1:35] 1.75 1.79 1.75 1.69 1.61 ...
##  $ ffmsy: num [1:35] 0.331 0.395 0.477 0.529 0.661 ...
##  $ cmsy : num [1:35] 0.573 0.701 0.846 0.905 1.096 ...
##  $ years: num [1:35] 1 2 3 4 5 6 7 8 9 10 ...
##  $ MSY  : num 1514
##  $ Fmsy : num 0.268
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
##   F random walk sd: 0.133
##   fitted   log rmse : ESB/ESBmsy             0.0191
##   unfitted log rmse : C/MSY                  0.183
##   Bmsy / unfished : 0.195 (operating model) vs 0.416 (assessment)
##   F/Fmsy last year: 1.16 (operating model) vs 0.924 (assessment)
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
##   F random walk sd: 0.133
##   fitted   log rmse : ESB/ESBmsy             0.0427
##   unfitted log rmse : C/MSY                  0.347
##   Bmsy / unfished : 0.195 (operating model) vs 0.416 (assessment)
##   F/Fmsy last year: 1.32 (operating model) vs 0.924 (assessment)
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
## 0.1947016 0.4156802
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
## true  3.09 1.53 0.59 0.60 0.92
## spict 1.75 1.16 0.62 0.51 0.77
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
##   F random walk sd: 0.133
##   fitted   log rmse : ESB/ESBmsy, shape only 0.0486
##   level offset      : 1.74 (operating model / assessment, not fitted)
##   unfitted log rmse : C/MSY                  0.132
##   Bmsy / unfished : 0.195 (operating model) vs 0.416 (assessment)
##   F/Fmsy last year: 0.618 (operating model) vs 0.924 (assessment)
```

``` r

ratio <- function(f) exp(mean(log(f / Ftrue)))  ## geometric mean F / Ftrue
c(bbmsy.rw = ratio(res1$FM[1, ]), shape.scale = ratio(resSS$FM[1, ]))
##    bbmsy.rw shape.scale 
##   1.1980918   0.7346687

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
recovers the true fishing mortality well (geometric mean ratio 1.2),
while the shape fit underestimates it (0.73). Which option works better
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
## dat$R0 scaled by 1.187 so that the operating model's MSY matches the assessment's. Reference levels have to be re-estimated (est_ref_levels()); fishing mortality and all relative quantities are unchanged.
c(R0 = dat$R0, R0.rescaled = resR$dat$R0)
##          R0 R0.rescaled 
##     1000000     1186616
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
## sam.fit() prints the optimiser's trace; capture.output() hides it
invisible(capture.output(
  samfit <- stockassessment::sam.fit(samdat, conf,
                                     stockassessment::defpar(samdat, conf),
                                     silent = TRUE)))
## Warning in sqrt(diag(object$cov.fixed)): NaNs produced
## Warning in sqrt(diag(object$cov.fixed)): NaNs produced
## Warning in sqrt(diag(object$cov.fixed)): NaNs produced
## Warning in sqrt(diag(object$cov.fixed)): NaNs produced
```

``` r

resS <- condition_on_sam(dat, setS, samfit, nrep = 1, verbose = FALSE)
resS
## Operating model conditioned on a SAM assessment
##   replicates        : 1 (all converged)
##   historic years    : 35 (1-35 of 35 assessment years)
##   method / sel      : rw / year
##   F random walk sd  : 0.106
##   fitted   log rmse : SSB, shape 0.0221
##                       recruitment, shape 0.0571
##   R0 scaled by      : 0.9154
##   unfitted log rmse : catch 0.0449
##   F last year       : 0.328 (operating model) vs 0.322 (assessment, largest F at age)
```

``` r

plot_iamse_conditioning(resS)
```

![](conditioning_files/figure-html/unnamed-chunk-22-1.png)

The fishing mortality of the operating model can be compared with the
truth of this simulation:

``` r

round(exp(mean(log(resS$FM[1, ] / Ftrue))), 2)   ## geometric mean F / Ftrue
## [1] 1.01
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
