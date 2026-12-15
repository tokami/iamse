# Get started with iamse

A management strategy evaluation (MSE) tests management procedures by
simulation before they are used. A model of the stock, the **operating
model**, plays the role of the real stock. Every year of the projection,
the operating model produces observations (catches, survey indices), a
**harvest control rule** (HCR) turns them into advice (a catch, a
fishing mortality or a biomass to leave), and the operating model is
fished accordingly. Repeating this for many replicates with random
variation shows how often a rule meets its objectives: high and stable
catches at a low risk of depleting the stock.

*iamse* does this with an operating model that resolves ages and seasons
within the year.

## Installation

``` r

# install.packages("pak")
pak::pak("tokami/iamse")
```

## Two objects

Everything in *iamse* works with two lists:

- **`dat`**, the stock: life history (growth, weight, maturity, natural
  mortality, recruitment), the fishery (selectivity, fishing history),
  the surveys, and, once estimated, the reference points in `dat$ref`.
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  checks it and completes everything that is not given. The article [The
  stock object](https://tokami.github.io/iamse/articles/stock.md)
  describes it in detail.
- **`set`**, the settings of the simulation: the number of projection
  years (`nysim`) and replicates (`nrep`), the noise (`set$noise`), the
  timing of the assessment, and the harvest control rules (`set$hcr`).
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)
  creates it with defaults.

## The workflow

    check_dat()  →  check_set()  →  est_ref_levels()  →  def_hcr_*()  →  run_mse()  →  est_metrics(), plot_iamse_*()

### 1. The stock

The package comes with three example stocks with a fast, medium and slow
life history (`stocklist`). For your own stock, give the life-history
parameters in a list, or look them up in FishBase with
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md).

``` r

library(iamse)
dat <- check_dat(stocklist$cod, verbose = FALSE)
c(years = dat$ny, seasons = dat$ns, max.age = dat$amax)
##   years seasons max.age 
##      35       1      25
```

[`plot_iamse_lh()`](https://tokami.github.io/iamse/reference/plot_iamse_lh.md)
shows the processes at age that
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
derived:

``` r

plot_iamse_lh(dat)
```

![](iamse_files/figure-html/unnamed-chunk-3-1.png)

### 2. The settings

The noise of each process is a vector `c(sd, rho, bias correction)`: the
standard deviation on the log scale, the autocorrelation, and whether
the noise is corrected to have a mean of 1. `set$noise$time` varies from
year to year, `set$noise$rep` between replicates.

``` r

set <- check_set()
set$nysim <- 20
set$nrep  <- 30
set$noise$time$R <- c(0.6, 0.4, 1)   # recruitment
set$noise$time$I <- c(0.3, 0, 1)     # survey index
set$noise$time$C <- c(0.1, 0, 1)     # observed catch
```

### 3. Reference points

[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
estimates Fmsy, MSY, Bmsy, B0 and related reference points and stores
them in `dat$ref`, one row per year. With `stochastic = TRUE` (the
default) they include the noise of `set`, which takes longer; here the
deterministic ones are enough.

``` r

dat <- est_ref_levels(dat, set, stochastic = FALSE)
dat$ref[dat$ny, c("Fmsy", "MSY", "Bmsy", "B0")]
##         Fmsy      MSY    Bmsy      B0
## 35 0.9149632 78404.73 1077097 1987238
dat$ref$Blim <- 0.2 * dat$ref$B0   # a limit, for the risk
```

### 4. Harvest control rules

`def_hcr_*()` functions define rules; `set$hcr` takes a list of them.

``` r

set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set),   # F = Fmsy
                def_hcr_index())                           # index-based (2 over 3)
```

### 5. The MSE

``` r

res <- run_mse(dat, set, verbose = FALSE)
```

`res` has one element per rule, each with one element per replicate.

### 6. Results

``` r

plot_iamse(dat, set, res)
```

![](iamse_files/figure-html/unnamed-chunk-8-1.png)

``` r

est_metrics(res, dat, set, mets = c("catch", "risk", "aavc"))
## Performance metrics of 2 rule(s): estimate [lower, upper]
## 
##                       refFmsy                  r23
## catch    91300 [80800, 99500] 56600 [49100, 64000]
## risk  0.0233 [0.00318, 0.152]         0 [0, 0.114]
## aavc     0.184 [0.169, 0.199]  0.153 [0.147, 0.16]
```

The catch, the risk of falling below `Blim` and the average annual
variation of the catch (`aavc`) over all projection years, summarised
over the replicates. A period can be appended to any metric, e.g.
`"catch_first5"` or `"risk3_last10"` (see
[`?est_metrics`](https://tokami.github.io/iamse/reference/est_metrics.md)).

## Next steps

- [MSE with iamse](https://tokami.github.io/iamse/articles/tutorial.md):
  the full workflow, with stochastic reference points, more rules and
  the trade-off plots.
- [The stock object](https://tokami.github.io/iamse/articles/stock.md):
  your own stock in `dat`.
- [Intra-annual
  dynamics](https://tokami.github.io/iamse/articles/seasons.html) and
  [Time-varying
  processes](https://tokami.github.io/iamse/articles/timevarying.html):
  the operating model.
- [Harvest control
  rules](https://tokami.github.io/iamse/articles/hcrs.html): the
  built-in rules and your own.
