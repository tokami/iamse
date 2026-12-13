# iamse <img src="man/figures/logo.png" align="right" height="139" alt="iamse logo" />

[![pkgdown](https://github.com/tokami/iamse/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/tokami/iamse/actions/workflows/pkgdown.yaml)
[![License: GPL
v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

`iamse` is an R package for **intra-annual management strategy evaluation
(MSE)**. It is designed to explore how different harvest control rules (HCRs)
perform when key processes (e.g. growth, recruitment, fishing mortality) vary
within the year and through time.

Key features include:

- **Sub-annual time steps**: Explicit intra-annual dynamics (e.g. seasons or
quarters) in the operating model.

-  **Optional length-dependent processes**: Length-based growth, selectivity,
and mortality can be included where data allow.

- **Stochastic age–length key**: Flexible, stochastic age–length conversion to
link length-based observations to age-based dynamics.

- **Stochastic reference points**: Simulation-based estimation of reference
points (e.g. MSY, F_MSY, B_MSY, B_0) using `est_ref_levels()`.

- **Dynamic (time-varying) processes and reference points**: Time-varying
life-history parameters and reference points to reflect changing productivity.

# Installation

*iamse* can be installed from GitHub:

``` r
## Install the package
remotes::install_github("tokami/iamse")
```

Or the development version:

``` r
## Install the package
remotes::install_github("tokami/iamse", ref = "dev")
```

Note that if you want to install vignettes locally, you have to use an
extra argument:

``` r
## Install the package with vignettes
remotes::install_github("tokami/iamse", build_vignettes = TRUE)
```

# Getting started

Once the package is installed and loaded, a typical workflow is:

1. Prepare life-history and stock data with `check_dat()`.
2. Set up simulation and noise settings with `check_set()`.
3. Estimate reference points (deterministic or stochastic).
4. Define one or more HCRs (e.g. `def_hcr_conscat()`, `def_hcr_ref()`, `def_hcr_spict()`, or your own with `hcr()`) and put them into `set$hcr` as a list.
5. Run the MSE with `run_mse()`.
6. Summarise and visualise results using the `plot_iamse_*()` and `est_metrics()` functions.

A basic example (mirroring the demo vignette):

```r
library(iamse)

## Example life-history data
data("stocklist")
dat0 <- stocklist$mlh
dat0$CVlen <- 0.1
dat  <- check_dat(dat0)

## Simulation settings
set <- check_set()
set$nysim   <- 20   # projection years
set$nrep    <- 10   # number of replicates (low for demo)
set$refMethod <- "median"

## Noise structure (simplified)
set$noise$rep$H  <- c(0.1, 0, 1)
set$noise$rep$M  <- c(0.1, 0, 1)
set$noise$rep$R0 <- c(0.1, 0, 1)
set$noise$time$R <- c(0.7, 0.4, 1)
set$noise$rep$F  <- c(0.15, 0, 1)
set$noise$time$I <- c(0.3, 0, 1)
set$noise$time$C <- c(0.1, 0, 1)

## Stochastic reference points
set$refN <- 100
dat <- est_ref_levels(dat, set, fmax = 5,
                                 ncores = 2, plot = TRUE)

dat$ref$Blim <- 0.2 * dat$ref$B0

## Define some HCRs
set$hcr <- list(
  iamse::def_hcr_ref(set. = set),                   # "noF"
  iamse::def_hcr_ref(consF = "fmsy", set. = set),   # "refFmsy"
  iamse::def_hcr_conscat(set. = set)                # "conscat"
)


## Run MSE (single core for portability)
resMSE <- run_mse(dat, set, ncores = 1, verbose = TRUE)

## Plot time series
plot_iamse(dat, set, resMSE)
```

# Documentation

The documentation is available at <https://tokami.github.io/iamse/>. The
articles cover:

- [Introduction to iamse](https://tokami.github.io/iamse/articles/iamse.html)
  and [MSE with iamse](https://tokami.github.io/iamse/articles/tutorial.html):
  the complete workflow from the life-history data to the performance metrics.
- [Intra-annual dynamics](https://tokami.github.io/iamse/articles/seasons.html):
  seasons, spawning and the timing of fishing and surveys within the year.
- [Time-varying processes](https://tokami.github.io/iamse/articles/timevarying.html):
  time-varying life-history parameters and reference points.
- [Conditioning on a SPiCT assessment](https://tokami.github.io/iamse/articles/conditioning.html):
  conditioning the historic fishing mortality on a fitted assessment.
- [Harvest control rules](https://tokami.github.io/iamse/articles/hcrs.html):
  the built-in rules and how to write your own with `hcr()`.

The [function reference](https://tokami.github.io/iamse/reference/) lists all
functions by topic. In R, the help pages are available as usual, e.g.
`?check_dat`, `?run_mse` or `?def_hcr_conscat`, and the articles with
`browseVignettes("iamse")` (if the vignettes were installed).

# Package requirements

The package depends on several other R packages. Key ones include:

- [`Rcpp`](https://www.rcpp.org) (and `LinkingTo: Rcpp`),
- `doBy`,
- `future`, `future.apply`,
- `parallel`,
- (optionally) [`spict`](https://github.com/DTUAqua/spict) for SPiCT-based HCRs.

For the full list of dependencies, see the `DESCRIPTION` file of the package.

# Citation

Please use:

```r
citation("iamse")
```

to get the recommended citations for the package and associated methodology.

# Funding

The development of **iamse** was co-funded by the European Union.

------------------------------------------------------------------------

<figure>
  <img src="man/figures/EN_Co-fundedbytheEU_RGB_POS.png" width="250"
       alt="Co-funded by the EU logo" />
  <figcaption aria-hidden="true">Co-funded by the EU logo</figcaption>
</figure>
