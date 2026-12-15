# iamse

*iamse* is an R package for **intra-annual management strategy
evaluation (MSE)** of fish stocks. It simulates an age- and
season-structured stock (the operating model), applies harvest control
rules (HCRs) to simulated observations year after year, and compares the
rules by their catch, risk and stability. Growth, recruitment, natural
and fishing mortality can vary within the year and over time, so rules
can be tested for short-lived, seasonal and changing stocks.

![Fishing mortality, catch and total biomass of a simulated stock over
50 historical and 25 projection years, with the median and quantile
bands of three harvest control rules in the
projection.](reference/figures/README-overview-1.png)

*A medium-lived stock under three rules: fishing at F_(MSY), at half of
it, and an index-based rule (2 over 3) that adjusts the catch to a
survey. Lines are medians, bands the central 50% and 95% of 50
replicates.*

## Features

- **Seasons.** Any number of seasons per year, with seasonal spawning,
  growth, natural and fishing mortality, and surveys at any time of the
  year.
- **Length-based processes.** Weight, maturity, selectivity and natural
  mortality can follow from length, averaged over the length
  distribution of each age; stocks can be parameterised from FishBase.
- **Reference points.** Deterministic or stochastic MSY reference
  points, per year if the stock changes over time, also for the
  conditions of the projection years
  ([`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)).
- **Harvest control rules.** Fishing at reference points, constant
  catch, index-based rules, escapement, and assessment-based rules with
  [SPiCT](https://github.com/DTUAqua/spict) or SAM; any R function can
  be turned into a rule with
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
- **Uncertainty.** Process, observation and between-replicate noise,
  with autocorrelation; all rules see the same noise, so differences
  between rules are not sampling noise.
- **Conditioning.** The historical fishing mortality (and, with SAM,
  selectivity and recruitment) can be conditioned on a fitted SPiCT or
  SAM assessment.
- **Performance metrics and plots** for catch, risk, catch variability
  and stock status, and parallel runs with *future*.

## Installation

Install *iamse* from GitHub with [pak](https://pak.r-lib.org), which
also installs SPiCT from GitHub:

``` r

# install.packages("pak")
pak::pak("tokami/iamse")
```

The development version:

``` r

pak::pak("tokami/iamse@dev")
```

`remotes::install_github("tokami/iamse")` works as well. The package
compiles C++ code, so it needs a compiler (Rtools on Windows, the Xcode
command line tools on macOS).

## Usage

The figure above comes from this code:

``` r

library(iamse)

## the stock: life history of an example stock, completed by check_dat()
dat <- check_dat(stocklist$cod)

## the settings: 25 projection years, 50 replicates and some noise
set <- check_set()
set$nysim <- 25
set$nrep  <- 50
set$noise$time$R <- c(0.6, 0.4, 1)  # recruitment: sd, autocorrelation, bias corr.
set$noise$time$I <- c(0.3, 0, 1)    # survey index
set$noise$time$C <- c(0.1, 0, 1)    # catch

## reference points (Fmsy, MSY, Bmsy, ...)
dat <- est_ref_levels(dat, set, stochastic = FALSE)

## the harvest control rules
set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set),
                def_hcr_ref(fracFmsy = 0.5, set. = set),
                def_hcr_index())

## run the MSE and look at the results
res <- run_mse(dat, set)
plot_iamse(dat, set, res)
```

Performance metrics follow from
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md);
the risk needs a limit reference point,
e.g. `dat$ref$Blim <- 0.2 * dat$ref$B0`.

## Documentation

The website <https://tokami.github.io/iamse/> has the [function
reference](https://tokami.github.io/iamse/reference/) and these
articles:

- [Get started](https://tokami.github.io/iamse/articles/iamse.html): the
  objects and the workflow in brief.
- [MSE with
  iamse](https://tokami.github.io/iamse/articles/tutorial.html): a
  complete example, from the life history to the performance metrics.
- [The stock
  object](https://tokami.github.io/iamse/articles/stock.html): what
  `dat` contains and how to set up your own stock.
- [Intra-annual
  dynamics](https://tokami.github.io/iamse/articles/seasons.html):
  seasons, spawning, and the timing of fishing and surveys.
- [Time-varying
  processes](https://tokami.github.io/iamse/articles/timevarying.html):
  changing life history, reference points per year, and future
  conditions.
- [Conditioning on an
  assessment](https://tokami.github.io/iamse/articles/conditioning.html):
  the historical fishing mortality from a fitted SPiCT or SAM
  assessment.
- [Harvest control
  rules](https://tokami.github.io/iamse/articles/hcrs.html): the
  built-in rules and how to write your own.

## Citation

``` r

citation("iamse")
```

## Funding

The development of *iamse* was co-funded by the European Union.

![Co-funded by the European
Union](reference/figures/EN_Co-fundedbytheEU_RGB_POS.png)
