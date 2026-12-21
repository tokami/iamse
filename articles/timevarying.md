# Time-varying processes

## Introduction

Stocks change. Natural mortality rises when predators recover, fisheries
move to larger mesh sizes, and fish grow more slowly in warm years. When
the processes of a stock change, so do its productivity and reference
points: an \\F\_{MSY}\\ estimated for the past may not fit the present.

In **iamse**, the following inputs of the operating model can be given
per historical year:

| Input | Per year as |
|----|----|
| natural mortality, `dat$M` | a vector of length `ny`, or an `ny x ns` matrix |
| its age pattern, `dat$Msel` | a list of `ny` matrices |
| selectivity, `dat$sel` (or `dat$Ls50`, `dat$Ls95`) | a list of `ny` vectors (vectors of length `ny`) |
| weight at age (`dat$lwa`, `dat$lwb`) | vectors of length `ny` |
| steepness `dat$h`, unfished recruitment `dat$R0` | vectors of length `ny` |

The same inputs can be given for the projection years with
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md).

This article shows

1.  how to set up a stock with time-varying processes,
2.  how the reference points and the production curve follow them,
3.  what this means for a harvest control rule in the projection,
4.  how to set scenarios for the future conditions of the stock.

``` r

library(iamse)
```

## A stock whose processes change

We use the medium-lived stock of the package and give it 45 years of
history. Three things happen:

- from year 21, fishers use a larger mesh size: the length at 50%
  selectivity rises from 30 cm to 38 cm;
- from year 31, natural mortality is 20% higher (a recovering predator);
- from year 31, fish of a given length are 10% lighter.

Fishing mortality increases over the years.

``` r

data(stocklist)
d <- stocklist$cod
ny <- 45
d$ny <- ny
d$Ls50 <- ifelse(seq_len(ny) <= 20, 30, 38)
d$Ls95 <- d$Ls50 + 8
d$lwa <- ifelse(seq_len(ny) <= 30, d$lwa, 0.9 * d$lwa)
d$FM <- seq(0.05, 0.6, length.out = ny)  ## annual F, increasing
dat <- check_dat(d, verbose = FALSE)
```

`dat$M` is the average natural mortality of the adults;
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
returns it as an `ny x ns` matrix, which we change directly:

``` r

dat$M[31:ny, ] <- 1.2 * dat$M[31:ny, ]
```

[`plot_iamse_lh()`](https://tokami.github.io/iamse/reference/plot_iamse_lh.md)
shows the processes at age for each distinct period:

``` r

plot_iamse_lh(dat)
```

![](timevarying_files/figure-html/unnamed-chunk-4-1.png)

The periods are found by comparing all inputs year by year:

``` r

tv <- iamse:::tv_combos(dat)
tv$first     ## first year of each period
## [1]  1 21 31
table(tv$year)
## 
##  1  2  3 
## 20 10 15
```

## Reference points

[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
estimates the reference points for each period and returns them per
year: `dat$ref` has one row per historical year (and per projection year
with given conditions, see [Future conditions](#future-conditions)).

``` r

set <- check_set()
set$refN <- 1
dat <- est_ref_levels(dat, set)
round(dat$ref[tv$first, ], 3)
##     Fmsy      MSY      Bmsy    ESBmsy    SSBmsy        B0      ESB0
## 1  0.187 86462.39  987030.1 706495.82 136010.21 1997475.3 1617891.0
## 21 0.206 77940.66 1039951.9 544558.90 142038.58 1997475.3 1336595.9
## 31 0.254 11802.33  200692.3  73756.28  11382.26  340200.5  165184.6
```

The larger mesh size raises \\F\_{MSY}\\ and MSY, because fish are
caught later in life. The higher natural mortality reduces the biomass
and MSY drastically: `dat$M` scales the natural mortality of all ages,
and the young fish of this stock, whose natural mortality is high,
survive much less to maturity. Lighter fish reduce the biomass further.

``` r

plot_iamse_refs(dat)
```

![](timevarying_files/figure-html/unnamed-chunk-7-1.png)

By default, the projection keeps the conditions of the last historical
year, and
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) uses
its reference points.

Alternatives are the reference points for the conditions averaged over
the years (`timevarying = FALSE`) and those of the last year applied to
all years (`get.final = TRUE`):

``` r

avg <- est_ref_levels(dat, set, timevarying = FALSE)
fin <- est_ref_levels(dat, set, get.final = TRUE)
rbind(timevarying = dat$ref[ny, ], average = avg$ref[ny, ],
      final = fin$ref[ny, ])[, c("Fmsy", "MSY", "Bmsy")]
##                  Fmsy      MSY     Bmsy
## timevarying 0.2538733 11802.33 200692.3
## average     0.2136563 44810.82 572124.8
## final       0.2538733 11802.33 200692.3
```

The average conditions overestimate the current \\B\_{MSY}\\ and MSY
more than twice, and underestimate the current \\F\_{MSY}\\: a rule
based on them would aim for a stock size and a catch that the stock can
no longer reach.

### Uncertainty

With noise in the settings, the reference points are estimated for many
stochastic replicates (`set$refN`), the default (`stochastic = TRUE`).
Without noise, a single deterministic replicate is used, so the default
works for both cases. The distribution over the replicates is kept in
`dat$refdist`.

``` r

set$noise$time$R <- c(0.5, 0, 1)
set$refN <- 50
dat <- est_ref_levels(dat, set)
round(dat$refdist$Fmsy, 3)
##        [,1]  [,2]  [,3]
##  [1,] 0.174 0.189 0.224
##  [2,] 0.177 0.193 0.235
##  [3,] 0.176 0.193 0.234
##  [4,] 0.180 0.197 0.239
##  [5,] 0.177 0.193 0.234
##  [6,] 0.185 0.202 0.246
##  [7,] 0.184 0.202 0.249
##  [8,] 0.177 0.193 0.234
##  [9,] 0.183 0.200 0.242
## [10,] 0.184 0.202 0.248
## [11,] 0.178 0.195 0.242
## [12,] 0.178 0.195 0.240
## [13,] 0.181 0.198 0.243
## [14,] 0.180 0.197 0.245
## [15,] 0.188 0.206 0.251
## [16,] 0.179 0.196 0.244
## [17,] 0.182 0.199 0.248
## [18,] 0.175 0.191 0.234
## [19,] 0.185 0.203 0.253
## [20,] 0.180 0.198 0.244
## [21,] 0.181 0.198 0.246
## [22,] 0.183 0.201 0.247
## [23,] 0.189 0.207 0.253
## [24,] 0.185 0.202 0.247
## [25,] 0.179 0.196 0.247
## [26,] 0.192 0.211 0.261
## [27,] 0.177 0.195 0.241
## [28,] 0.184 0.201 0.247
## [29,] 0.169 0.185 0.229
## [30,] 0.184 0.202 0.250
## [31,] 0.189 0.207 0.257
## [32,] 0.186 0.204 0.251
## [33,] 0.187 0.206 0.257
## [34,] 0.169 0.185 0.226
## [35,] 0.180 0.196 0.235
## [36,] 0.184 0.202 0.248
## [37,] 0.186 0.204 0.255
## [38,] 0.188 0.206 0.254
## [39,] 0.180 0.197 0.239
## [40,] 0.180 0.198 0.245
## [41,] 0.181 0.199 0.247
## [42,] 0.184 0.202 0.251
## [43,] 0.188 0.207 0.253
## [44,] 0.184 0.202 0.250
## [45,] 0.187 0.204 0.249
## [46,] 0.195 0.215 0.277
## [47,] 0.196 0.215 0.267
## [48,] 0.187 0.205 0.257
## [49,] 0.185 0.204 0.251
## [50,] 0.180 0.198 0.249
```

## Productivity

[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md)
traces the production curve: the surplus production against the biomass
in equilibrium, for a range of fishing mortalities. With time-varying
processes, there is one curve for each period:

``` r

prod <- est_productivity(dat, set, fmax = 2, nf = 50, plot = FALSE)
plot_iamse_prod(prod)
```

![](timevarying_files/figure-html/unnamed-chunk-10-1.png)

The point marks MSY, the cross the biomass limit \\B\_{lim}\\ (the
biomass at which the production is half of MSY). The band covers 80% of
the replicates.

## Projection

The projection keeps the conditions of the last historical year. We
compare fishing at the current \\F\_{MSY}\\ with fishing at the
\\F\_{MSY}\\ estimated for the average conditions:

``` r

dat$ref$Blim <- 0.5 * dat$ref$Bmsy   ## follows Bmsy over the years
set$nysim <- 20
set$nrep <- 20
set$hcr <- list(
  def_hcr_ref(consF = "fmsy", id = "Fmsy_current"),
  def_hcr_ref(consF = avg$ref$Fmsy[ny], id = "Fmsy_average")
)
res <- run_mse(dat, set, verbose = FALSE)
```

``` r

plot_iamse(dat, set, res)
```

![](timevarying_files/figure-html/unnamed-chunk-12-1.png)

The reference lines step at the start of each period. The biomass takes
a few years to adjust to the new conditions: in year 31 the stock is far
above the new \\B\_{MSY}\\ and then declines towards it. In the
projection, the rule based on the average conditions fishes at about
three quarters of the current \\F\_{MSY}\\: it gives up some catch in
return for a lower risk, without knowing it.

``` r

mets <- est_metrics(res, dat, set, mets = c("catch", "risk", "aavc"))
round(sapply(mets, function(x) x[, "mu"]), 3)
##       Fmsy_current Fmsy_average
## catch     8338.306     8073.828
## risk         0.218        0.175
## aavc         0.128        0.123
```

## Future conditions

Without further input, the projection assumes that the conditions of the
last historical year persist.
[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)
sets other conditions for the projection years: natural mortality (`M`,
or a factor `Mfac` on the last year’s), its age pattern (`Msel`),
selectivity (`sel`), weight at age (`weight`, `weightF`, or a factor
`Wfac`), steepness (`h`) and unfished recruitment (`R0`). Each is a
single value (or pattern) for all given years, or one per year; years
after the last given one keep its conditions. Call it before
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
which then estimates the reference points for the future conditions as
well.

As a scenario, natural mortality keeps rising, by a further 30% over the
first 10 projection years:

``` r

datF <- add_future(dat, nyears = 10, Mfac = seq(1.03, 1.3, length.out = 10))
## add_future(): the reference points were removed; estimate them again with est_ref_levels().
set$refN <- 20
datF <- est_ref_levels(datF, set)
datF$ref$Blim <- 0.5 * datF$ref$Bmsy
round(datF$ref[ny + c(0, 5, 10), c("Fmsy", "MSY", "Bmsy")], 3)
##     Fmsy       MSY      Bmsy
## 45 0.247 11542.356 200055.44
## 50 0.290  2544.144  56199.30
## 55 0.335   649.376  16815.05
```

``` r

plot_iamse_refs(datF)
```

![](timevarying_files/figure-html/unnamed-chunk-15-1.png)

The dashed line marks the start of the projection.
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) uses
the reference points of each projection year, and so do the rules that
use the true reference points
([`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md),
[`def_hcr_escape()`](https://tokami.github.io/iamse/reference/def_hcr_escape.md))
and
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md).
We compare fishing at \\F\_{MSY}\\ of each year with fishing at today’s
\\F\_{MSY}\\, which ignores the change:

``` r

set$hcr <- list(
  def_hcr_ref(consF = "fmsy", id = "Fmsy_following"),
  def_hcr_ref(consF = dat$ref$Fmsy[ny], id = "Fmsy_today")
)
resF <- run_mse(datF, set, verbose = FALSE)
```

``` r

plot_iamse(datF, set, resF)
```

![](timevarying_files/figure-html/unnamed-chunk-17-1.png)

``` r

metsF <- est_metrics(resF, datF, set, mets = c("catch", "risk", "aavc"))
round(sapply(metsF, function(x) x[, "mu"]), 3)
##       Fmsy_following Fmsy_today
## catch       2525.492   2262.511
## risk           0.028      0.025
## aavc           0.167      0.164
```

The reference lines now change in the projection as well. With the
higher natural mortality, \\F\_{MSY}\\ rises and \\B\_{MSY}\\ and MSY
fall. The rule that follows \\F\_{MSY}\\ takes somewhat more catch from
the shrinking stock, at a slightly higher risk; the rule with today’s
\\F\_{MSY}\\ ends up fishing below \\F\_{MSY}\\.
