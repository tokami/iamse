# MSE with iamse

## Introduction

The **iamse** package provides a framework for intra-annual, age-based
operating models for management strategy evaluation (MSE). This vignette
walks through a simple demo:

1.  Load example life history information
2.  Define simulation and noise settings
3.  Estimate stochastic reference points
4.  Define and run harvest control rules (HCRs)
5.  Inspect results and basic trade-offs

The example uses small settings (few years and replicates) to keep
runtime reasonable.

## Loading the package and example data

``` r

library(iamse)

## Load example life history information
data("stocklist")

## Atlantic cod, parameterised from FishBase
str(stocklist$cod, give.attr = FALSE)
## List of 15
##  $ species: chr "Gadus morhua"
##  $ ny     : num 35
##  $ ns     : num 1
##  $ Linf   : num 110
##  $ K      : num 0.163
##  $ t0     : num -0.325
##  $ lwa    : num 0.00676
##  $ lwb    : num 3.08
##  $ Lm50   : num 70.6
##  $ Lm95   : num 77.7
##  $ amax   : num 25
##  $ M      : num 0.257
##  $ Ls50   : num 38.8
##  $ Ls95   : num 42.7
##  $ FM     : num [1:35] 0.0413 0.0565 0.0718 0.0873 0.1028 ...
```

We start from the Atlantic cod of the built-in example stocks,
`stocklist$cod` (see
[`?stocklist`](https://tokami.github.io/iamse/reference/stocklist.md)).
For this demo, we add a simple assumption about length variation and
then prepare the data with
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

``` r

dat0 <- stocklist$cod

## Assume a coefficient of variation in length
dat0$CVlen <- 0.1

## Check and prepare data for iamse
dat <- check_dat(dat0)
## Length-weight coefficient for catch weight-at-age missing: dat$lwaF. Setting dat$lwaF equal to stock length-weight coefficient: dat$lwa
## Length-weight exponent for catch weight-at-age missing: dat$lwbF. Setting dat$lwbF equal to stock length-weight exponent: dat$lwb
## No natural mortality at age provided. Setting M-at-age based on the Gislason's (2010) empirical formula.
str(dat, 1)
## List of 74
##  $ species               : chr "Gadus morhua"
##  $ ny                    : num 35
##  $ ns                    : num 1
##  $ Linf                  : num 110
##  $ K                     : num 0.163
##  $ t0                    : num -0.325
##  $ lwa                   : num 0.00676
##  $ lwb                   : num 3.08
##  $ Lm50                  : num 70.6
##  $ Lm95                  : num 77.7
##  $ amax                  : num 25
##  $ M                     : num [1:35, 1] 0.257 0.257 0.257 0.257 0.257 ...
##  $ Ls50                  : num 38.8
##  $ Ls95                  : num 42.7
##  $ FM                    : num [1:35, 1] 0.0413 0.0565 0.0718 0.0873 0.1028 ...
##  $ CVlen                 : num 0.1
##  $ fixProcs              : logi FALSE
##  $ asmax                 : num 26
##  $ ages                  : num [1:26, 1] 0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5 8.5 9.5 ...
##  $ yvec                  : int [1:35] 1 2 3 4 5 6 7 8 9 10 ...
##  $ svec                  : int [1:35] 1 1 1 1 1 1 1 1 1 1 ...
##  $ s1vec                 : num [1:35] 1 2 3 4 5 6 7 8 9 10 ...
##  $ s1avec                : num [1:26] 1 2 3 4 5 6 7 8 9 10 ...
##  $ ngtg                  : num 1
##  $ as2a                  : int [1:26] 1 2 3 4 5 6 7 8 9 10 ...
##  $ as2s                  : int [1:26] 1 1 1 1 1 1 1 1 1 1 ...
##  $ as2c                  : num [1:26] 1 1 1 1 1 1 1 1 1 1 ...
##  $ spawnSD               : num 0
##  $ LA                    : num [1:26] 13.8 28.3 40.6 51 59.9 ...
##  $ binwidth              : num 1
##  $ mids                  : num [1:154] 0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5 8.5 9.5 ...
##  $ plba                  : num [1:26, 1:154] 8.67e-21 2.46e-22 8.14e-23 4.65e-23 3.29e-23 ...
##  $ pabl                  : num [1:154, 1:26] 0.924 0.998 1 1 1 ...
##  $ weight                : num [1:26] 22.8 206.7 627.6 1270.1 2080.6 ...
##  $ lwaF                  : num 0.00676
##  $ lwbF                  : num 3.08
##  $ weightF               : num [1:26] 31.2 356.5 718.2 1281 2081.5 ...
##  $ mat                   : num [1:26] 6.22e-11 4.39e-08 1.54e-05 2.48e-03 7.27e-02 ...
##  $ sel                   :List of 1
##  $ matw                  : num [1:26] 7.42e-11 6.17e-08 2.47e-05 4.28e-03 1.10e-01 ...
##  $ fecun                 : num [1:26] 1 1 1 1 1 1 1 1 1 1 ...
##  $ MLinf                 : chr "group"
##  $ Mstep                 : chr "mid"
##  $ Msel                  :List of 1
##  $ Fseason               : num 1
##  $ depl                  : num 0.5
##  $ depl.quant            : chr "Bmsy"
##  $ depl.prob             : num 0.5
##  $ initN                 : num [1:26] 0 0 0 0 0 0 0 0 0 0 ...
##  $ initF                 : num 0.2
##  $ SR                    : chr "bevholt"
##  $ h                     : num 0.74
##  $ R0                    : num 1e+06
##  $ bp                    : num 0
##  $ recBeta               : num 0
##  $ recGamma              : num 0
##  $ recAlpha              : num 0
##  $ spawning              : num 1
##  $ age0                  : num 0
##  $ indage0               : int 1
##  $ pzbm                  : num 0
##  $ surveyTimes           : num [1:2] 0.0833 0.5833
##  $ surveyBeforeAssessment: logi [1:2] TRUE FALSE
##  $ plbaI                 :List of 2
##  $ selI                  :List of 2
##  $ q                     : num 0.005
##  $ beta                  : num 1
##  $ qE                    : num 500
##  $ nyC                   : num 35
##  $ nyI                   : num [1:2] 35 35
##  $ nyE                   : logi NA
##  $ startYear             : num 1
##  $ catchSeasons          : num 1
##  $ effortSeasons         : num 1
##  - attr(*, "sources")='data.frame':  11 obs. of  3 variables:
```

## Simulation settings

Next we define the simulation settings with
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).
For the vignette we use a small number of projection years and
replicates.

``` r

set <- check_set()

## Number of projection years
set$nysim <- 20

## Number of stochastic replicates (kept small for demonstration)
set$nrep <- 10

## Use the median across replicates as reference method
set$refMethod <- "median"
```

### Noise structure

We now specify variation in life history, process, and observation
components. Each entry is given as a three-element vector and
interpreted inside **iamse**.

``` r

## Between-replicate variation (life-history parameters)
set$noise$rep$H  <- c(0.1, 0, 1)
set$noise$rep$M  <- c(0.1, 0, 1)
set$noise$rep$R0 <- c(0.1, 0, 1)

## Process noise (recruitment and fishing mortality)
set$noise$time$R <- c(0.7, 0.4, 1)   ## species-specific recruitment variability
set$noise$rep$F  <- c(0.15, 0, 1)

## Observation noise (indices and catches)
set$noise$time$I <- c(0.3, 0, 1)
set$noise$time$C <- c(0.1, 0, 1)
```

## Stochastic reference points

Before running the MSE, we estimate stochastic reference points for each
stock. To keep computation time down, we reduce the number of replicates
used for the reference calculation.

``` r

## Lower number of replicates to speed up reference-point estimation
set$refN <- 100

## Estimate stochastic reference levels
dat <- est_ref_levels(
  dat, set,
  fmax = 5,
  ncores = 2,
  plot = TRUE
)
```

![](tutorial_files/figure-html/unnamed-chunk-5-1.png)

``` r


## Add Blim as a fraction of pristine biomass
dat$ref$Blim <- 0.2 * dat$ref$B0

str(dat$ref, 1)
## 'data.frame':    35 obs. of  8 variables:
##  $ Fmsy  : num  0.221 0.221 0.221 0.221 0.221 ...
##  $ MSY   : num  80318 80318 80318 80318 80318 ...
##  $ Bmsy  : num  956514 956514 956514 956514 956514 ...
##  $ ESBmsy: num  516623 516623 516623 516623 516623 ...
##  $ SSBmsy: num  143162 143162 143162 143162 143162 ...
##  $ B0    : num  2337603 2337603 2337603 2337603 2337603 ...
##  $ ESB0  : num  1640098 1640098 1640098 1640098 1640098 ...
##  $ Blim  : num  467521 467521 467521 467521 467521 ...
```

## Defining harvest control rules

We now define a few simple HCRs:

- `"noF"`: no fishing
- `"refFmsy"`: fishing at the true \\F\_\text{MSY}\\

``` r

## Baseline HCRs

## Select HCRs to evaluate: no fishing ("noF") and fishing at the true
## Fmsy ("refFmsy")
set$hcr <- list(
  iamse::def_hcr_ref(set. = set),
  iamse::def_hcr_ref(consF = "fmsy", set. = set)
)

set$hcr
## [[1]]
## <HCR> noF (advice as fishing mortality)
## 
## [[2]]
## <HCR> refFmsy (advice as fishing mortality)
```

## Running the MSE

With data, settings, reference points, and HCRs defined, we can run the
MSE. For the vignette we keep `ncores = 1` to avoid parallelization
issues on some systems.

``` r

resMSE <- run_mse(
  dat, set,
  ncores  = 1,
  verbose = TRUE
)
## No M provided for (all of) the projection period. Using M in the last provided year for the remaining projection years.
## Running replicate: 1
## Running replicate: 2
## Running replicate: 3
## Running replicate: 4
## Running replicate: 5
## Running replicate: 6
## Running replicate: 7
## Running replicate: 8
## Running replicate: 9
## Running replicate: 10

## Structure of results: first by HCR, then by replicate
names(resMSE)
## [1] "noF"     "refFmsy"
names(resMSE[[1]])
##  [1] "1"  "2"  "3"  "4"  "5"  "6"  "7"  "8"  "9"  "10"
```

Each element of `resMSE[[hcr]][[rep]]` contains the full output of the
operating model for that HCR and replicate.

``` r

## Inspect the structure for the first HCR and first replicate
str(resMSE[[1]][[1]], 1)
## List of 17
##  $ lastNAA : num [1:26] 0 2498.7 1748.9 403.9 86.3 ...
##  $ lastFAA : num [1:26] 0 0 0 0 0 0 0 0 0 0 ...
##  $ TSB     : num [1:55, 1] 28825055 26955903 32578348 9254781 10316867 ...
##  $ TSBfinal: num [1:55] 1987816 2265053 2323564 2541958 1898826 ...
##  $ SSBfinal: num [1:55] 627693 627693 619183 602976 587596 ...
##  $ ESBfinal: num [1:55] 1303659 1304549 1381826 1433976 1508309 ...
##  $ TACprev : num 0
##  $ ESB     : num [1:55, 1] 1303660 1304550 1381826 1433976 1508309 ...
##  $ SSB     : num [1:55, 1] 627693 627693 619183 602976 587596 ...
##  $ rec     : num [1:55, 1] 1175621 1081597 1325329 294059 368757 ...
##  $ FM      : num [1:55, 1] 0.037 0.0507 0.0644 0.0783 0.0922 ...
##  $ CW      : num [1:55, 1] 38189 52021 69220 86279 105808 ...
##  $ TACs    : num [1:55] NA NA NA NA NA NA NA NA NA NA ...
##  $ tacs    :'data.frame':    20 obs. of  42 variables:
##  $ errs    :List of 2
##  $ obs     :List of 21
##  $ refs    :'data.frame':    55 obs. of  8 variables:

## For example, TAC time series for a given HCR and replicate
resMSE[[2]][[4]]$tacs$TAC
##  [1] 44920.19 51103.71 50561.54 42072.30 36576.01 32216.98 31116.40 36810.84
##  [9] 34960.14 34216.60 28309.60 25877.74 25371.45 27730.81 33710.43 34116.48
## [17] 30108.47 25709.01 28615.08 42146.75
```

## Time series plots

The package provides helper plotting functions to visualize the
evolution of fishing mortality, catch, and biomass over time for the
different HCRs.

``` r

plot_iamse(dat, set, resMSE)
```

![](tutorial_files/figure-html/unnamed-chunk-9-1.png)

The shaded period is the history; the reference lines are those of the
operating model. Relative to the reference points (`rel = TRUE`), and as
a stock status (Kobe) plot:

``` r

plot_iamse(dat, set, resMSE, rel = TRUE)
```

![](tutorial_files/figure-html/unnamed-chunk-10-1.png)

``` r

plot_iamse_kobe(dat, set, resMSE)
```

![](tutorial_files/figure-html/unnamed-chunk-11-1.png)

The distribution over the replicates of, for example, the mean catch of
the projection is shown by
[`plot_iamse_boxplot()`](https://tokami.github.io/iamse/reference/plot_iamse_boxplot.md):

``` r

plot_iamse_boxplot(dat, set, resMSE, quant = "CW", rel = TRUE)
```

![](tutorial_files/figure-html/unnamed-chunk-12-1.png)

These plots show how the different management strategies affect the
trajectory of the stock and fishery.

## Trade-offs between performance metrics

Finally, we can summarize MSE results using standard performance metrics
such as:

- Long-term catch
- Risk (e.g. probability of dropping below a biomass limit)
- Interannual catch variability (AAV of catch)

``` r

mets <- est_metrics(
  resMSE, dat, set,
  mets = c("catch", "risk", "aavc")
)

mets
## Performance metrics of 2 rule(s): estimate [lower, upper]
## 
##                       noF               refFmsy
## catch            0 [0, 0] 30500 [15400, 134000]
## risk  0.32 [0.119, 0.621]  0.635 [0.341, 0.854]
## aavc             0 [0, 0]   0.12 [0.102, 0.138]
```

We can then visualize trade-offs between pairs of metrics using
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md).

``` r

par(mfrow = c(1, 2))

## Catch vs risk
plot_iamse_tradeoff(
    mets, c("catch", "risk"),
    plot.legend = FALSE
)

## Catch vs interannual variability (AAVC)
plot_iamse_tradeoff(
    mets, c("catch", "aavc")
)
```

![](tutorial_files/figure-html/unnamed-chunk-14-1.png)

These trade-off plots provide a compact way to compare HCRs in terms of
yield, conservation risk, and stability — one of the key strengths of
management strategy evaluation.

## Summary

This vignette showed a minimal workflow with **iamse**:

1.  Prepare life-history data and simulation settings
2.  Specify noise and estimate stochastic reference points
3.  Define and select harvest control rules
4.  Run the MSE and inspect outputs
5.  Summarize and visualize performance trade-offs

You can build on this template by:

- Changing life-history parameters
- Adding more complex noise structures
- Defining additional HCRs
- Increasing the number of years and replicates for more realistic
  applications.
