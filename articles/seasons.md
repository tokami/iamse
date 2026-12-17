# Intra-annual dynamics

## Introduction

Most operating models advance a fish stock one year at a time. For
long-lived species that is usually adequate, but for short-lived species
growth, natural mortality, fishing and spawning all change within the
year, and an annual model can misrepresent them. **iamse** divides each
year into `dat$ns` seasons and follows every age-season group through
them.

This article shows

1.  how seasons are set up and what the seasonal inputs mean,
2.  how much the time step changes the reference points of a short-lived
    stock,
3.  seasonal natural and fishing mortality in the historical period,
4.  the timing of surveys and catch observations, and
5.  what happens in a management strategy evaluation when the reference
    points come from an annual model but the stock follows seasonal
    dynamics.

``` r

library(iamse)
```

## A short-lived stock

We use a sprat-like stock: fast growth, high natural mortality and a
maximum age of five years.

``` r

sprat <- list(
  Linf = 15, K = 0.6, t0 = -0.5,   ## von Bertalanffy growth (cm, 1/year)
  amax = 5,                        ## maximum age (years)
  M = 0.9,                         ## annual natural mortality
  Lm50 = 9, Lm95 = 11,             ## maturity at length
  Ls50 = 8, Ls95 = 10,             ## gear selectivity at length
  lwa = 0.006, lwb = 3.1,          ## length-weight relationship
  h = 0.7, R0 = 1e9,               ## Beverton-Holt steepness, recruitment
  ny = 30, CVlen = 0.1, binwidth = 0.5
)
```

## Setting up seasons

The number of seasons is set with `ns` before
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).
With quarterly seasons, every age class is split into four age-season
groups:

``` r

d <- sprat
d$ns <- 4
dat <- check_dat(d, verbose = FALSE)

dat$asmax          ## number of age-season groups: (amax + 1) * ns
## [1] 24
round(dat$ages, 3) ## mean age of each age class (rows) in each season
##       [,1]  [,2]  [,3]  [,4]
## [1,] 0.125 0.375 0.625 0.875
## [2,] 1.125 1.375 1.625 1.875
## [3,] 2.125 2.375 2.625 2.875
## [4,] 3.125 3.375 3.625 3.875
## [5,] 4.125 4.375 4.625 4.875
## [6,] 5.125 5.375 5.625 5.875
dat$spawning       ## proportion of recruitment per season
## [1] 1 0 0 0
```

Recruitment enters at the start of the first season. Natural and fishing
mortality are given per season: `dat$M` and `dat$FM` are matrices with
one row per year and one column per season. A scalar `M` is interpreted
as annual and spread equally over the seasons:

``` r

dim(dat$M)
## [1] 30  4
dat$M[1, ]
## [1] 0.225 0.225 0.225 0.225
```

**Convention: season 1 is the spawning season.** The columns of `dat$M`
and `dat$FM` count seasons since spawning. With a single spawning season
in season 1 (the default) that is the same as the calendar season, so
define the model year to start when the stock spawns. Survey and catch
timing (below) are given as fractions of that year. Setting
`dat$spawning` to another season only relabels the calendar; spawning
spread over several seasons is not yet supported consistently.

## The time step matters for reference points

Reference points for different numbers of seasons, with everything else
unchanged:

``` r

set <- check_set()
set$refYears <- 150      ## years simulated per reference point evaluation
set$refYearsMSY <- 50    ## years at the end used for long-term means

refs <- sapply(c(annual = 1, halfyear = 2, quarter = 4, month = 12),
               function(ns){
  d <- sprat
  d$ns <- ns
  r <- est_ref_levels(check_dat(d, verbose = FALSE), set)$ref[1, ]
  c(Fmsy = r$Fmsy, MSY = r$MSY / 1e9, B0 = r$B0 / 1e9)
})
round(refs, 3)
##      annual halfyear quarter month
## Fmsy  2.047    1.352   1.180 1.075
## MSY   1.217    1.011   0.938 0.898
## B0    4.750    4.156   3.841 3.631
```

The annual model puts \\F\_{MSY}\\ at 2.05, the quarterly model at 1.18
and the monthly model at 1.07. In an annual model all fish of an age
class are caught at the size they reach at the start of the year and die
from natural mortality at once; with seasons, fish grow into the fishery
gradually while natural mortality acts continuously. For this stock, an
annual model overestimates how much fishing it can sustain by about 70%.
The difference shrinks quickly from one to four seasons, so quarterly
seasons are a reasonable default for short-lived species.

## Seasonal natural mortality

Predation often varies over the year. Here natural mortality is twice as
high in the second half of the year, with the same annual total:

``` r

d <- sprat
d$ns <- 4
datM <- check_dat(d, verbose = FALSE)
shape <- c(1, 1, 2, 2)
datM$M <- matrix(sprat$M * shape / sum(shape), datM$ny, 4, byrow = TRUE)
datM$M[1, ]
## [1] 0.15 0.15 0.30 0.30

rbind(even = unlist(est_ref_levels(dat, set)$ref[1, ]),
      seasonal = unlist(est_ref_levels(datM, set)$ref[1, ]))[
  , c("Fmsy", "MSY", "Bmsy", "B0")]
##              Fmsy        MSY       Bmsy         B0
## even     1.179633  937734596 1182750337 3840958068
## seasonal 1.161407 1042250182 1201562758 3895349697
```

With most natural mortality late in the year, fish survive the first
half-year after spawning better, which raises the yield the stock can
produce.

## Seasonal fishing in the historical period

The historical fishing mortality `dat$FM` can follow any seasonal
pattern.
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
creates the fishing history of a developing fishery, peaking at the
natural mortality of the exploited ages and spread equally over the
seasons; here we keep its annual level and concentrate fishing in the
second half of the year:

``` r

d <- sprat
d$ns <- 4
d$catchSeasons <- 4          ## quarterly catch observations
d$surveyTimes <- c(1/8, 5/8) ## mid-Q1 and mid-Q3 surveys
dat <- check_dat(d, verbose = FALSE)

Fannual <- rowSums(dat$FM)
dat$FM <- outer(Fannual, c(0.1, 0.2, 0.4, 0.3))
round(tail(dat$FM, 2), 3)
##        [,1]  [,2]  [,3]  [,4]
## [29,] 0.087 0.175 0.350 0.262
## [30,] 0.083 0.166 0.331 0.248
```

[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
simulates the historical period. The result has biomass, catch and
recruitment per year and season:

``` r

set <- check_set()
set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                 rep = get_errs(dat, set, 1, rep = TRUE))
pop <- init_pop(dat, set, verbose = FALSE)

dim(pop$TSB)
## [1] 30  4
yrs <- 21:30
time <- rep(yrs, each = 4) + rep((0:3) / 4, length(yrs))
par(mfrow = c(2, 1), mar = c(4, 4, 1, 1))
plot(time, as.numeric(t(pop$TSB[yrs, ])) / 1e9, type = "b", pch = 16,
     xlab = "Year", ylab = "Biomass (1e9)")
plot(time, as.numeric(t(pop$CW[yrs, ])) / 1e9, type = "h", lwd = 4,
     xlab = "Year", ylab = "Catch (1e9)")
```

![](seasons_files/figure-html/unnamed-chunk-8-1.png)

Biomass rises after recruitment and through growth in the first half of
the year and falls as fishing and natural mortality take over; catches
follow the seasonal fishing pattern.

## Observations: catches and surveys

`dat$catchSeasons` sets whether catches are observed per season or per
year, and `dat$surveyTimes` sets when surveys take place, as fractions
of the year:

``` r

str(pop$obs[c("obsC", "timeC", "obsI", "timeI")])
## List of 4
##  $ obsC : num [1:120] 26179812 47885839 96539567 76208347 34263673 ...
##  $ timeC: num [1:120] 1 1.25 1.5 1.75 2 2.25 2.5 2.75 3 3.25 ...
##  $ obsI :List of 2
##   ..$ : num [1:30] 13485614 13467018 13182785 12740215 12197346 ...
##   ..$ : num [1:30] 13119214 12967238 12608309 12125563 11558708 ...
##  $ timeI:List of 2
##   ..$ : num [1:30] 1.12 2.12 3.12 4.12 5.12 ...
##   ..$ : num [1:30] 1.62 2.62 3.62 4.62 5.62 ...
```

Two further settings control timing:

- `dat$surveyBeforeAssessment` (one value per survey): whether a survey
  takes place before the assessment of the same year and can be used for
  the advice. By default the first survey is used in the same year and
  the second only in the next.
- `set$surveyBeforeRec`: whether a survey in the spawning season takes
  place before or after the recruits enter.

Survey indices follow \\I = q B^\beta\\, with catchability `dat$q` and
hyperstability `dat$beta` (1 by default, values below 1 mean the index
declines less than the biomass).

## Management strategy evaluation

Finally, what happens if a stock with quarterly dynamics is managed with
the \\F\_{MSY}\\ of an annual model? We estimate stochastic reference
points for the quarterly operating model and compare fishing at its true
\\F\_{MSY}\\ with fishing at the annual model’s value.

``` r

d <- sprat
d$ns <- 4
dat <- check_dat(d, verbose = FALSE)

set <- check_set()
set$nysim <- 20
set$nrep <- 20
set$seed <- 1
set$noise$time$R <- c(0.6, 0.3, 1)   ## recruitment variability
set$refYears <- 150
set$refYearsMSY <- 50
set$refN <- 20

dat <- est_ref_levels(dat, set, ncores = 1)
dat$ref$Blim <- 0.5 * dat$ref$Bmsy

Fannual <- round(refs["Fmsy", "annual"], 2)
c(quarterly = dat$ref$Fmsy[1], annual = Fannual)
## quarterly    annual 
##  1.024481  2.050000
```

[`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md)
defines reference rules: no fishing, fishing at the operating model’s
\\F\_{MSY}\\, and fishing at a fixed F.

``` r

set$hcr <- list(def_hcr_ref(set. = set),
                def_hcr_ref(consF = "fmsy", set. = set),
                def_hcr_ref(consF = Fannual, set. = set))
hcr_ids(set$hcr)
## [1] "noF"        "refFmsy"    "consF_2.05"

res <- run_mse(dat, set, verbose = FALSE)
```

``` r

plot_iamse(dat, set, res)
```

![](seasons_files/figure-html/unnamed-chunk-12-1.png)

``` r

mets <- est_metrics(res, dat, set, mets = c("catch", "risk"))
sapply(mets, function(x) x[, "mu"])
##          noF      refFmsy   consF_2.05
## catch 0.0000 9.473875e+08 841302910.17
## risk  0.0175 1.975000e-01         0.57
```

The annual model’s \\F\_{MSY}\\ produces 11% less catch, and the
probability of falling below \\B\_{lim}\\ is 0.57 instead of 0.2: on the
flat top of the yield curve, overestimating \\F\_{MSY}\\ costs little
catch and a lot of risk.

## Current limitations

- In the projection, the fishing mortality set by the TAC is spread
  equally over the seasons; the seasonal pattern of `dat$FM` only
  applies to the historical period. Reference points also assume equal
  fishing in all seasons.
- The advice of `set$assessmentTiming = k` covers seasons k to `ns` of
  the assessment year and 1 to k - 1 of the next.
- One spawning season, in season 1 (see the convention above).
