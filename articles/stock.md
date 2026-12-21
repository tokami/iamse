# The stock object

The operating model of *iamse* is described by one list, `dat`: the life
history of the stock, the fishery, the surveys and, once estimated, the
reference points. You give a few parameters, and
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
checks them and derives everything else. This article explains what goes
into `dat`, what
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
makes of it, and the conventions to know when you change it by hand.

``` r

library(iamse)
```

## Where a stock comes from

There are three ways to start:

- **An example stock.** `stocklist` has three species from FishBase at
  the extremes of the fast-slow continuum, European anchovy (`anchovy`),
  Atlantic cod (`cod`) and orange roughy (`roughy`), and the generic
  short-, medium- and long-lived stocks of Wiedenmann et al. (2017)
  (`short`, `medium`, `long`): `dat <- check_dat(stocklist$cod)`.

- **FishBase.**
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
  looks up growth, length-weight relationship, maturity, maximum age and
  natural mortality of a species (it needs the package *rfishbase*). The
  attribute `"sources"` says where each value comes from; replace values
  with local estimates where you have them.

  ``` r

  cod <- fishbase_stock("Gadus morhua", ns = 4, Ls50 = 40, Ls95 = 50)
  attr(cod, "sources")
  dat <- check_dat(cod)
  ```

- **By hand**, a list of parameters, as in the rest of this article.

## A stock by hand

A stock needs growth and a length-weight relationship. The remaining
inputs have defaults, which
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
reports; maturity, for example, defaults to a length at 50% maturity
derived from `Linf`, as in
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md),
but a local estimate is better:

``` r

inp <- list(
  ny = 30,                          # historical years
  ns = 4,                           # seasons per year
  amax = 8,                         # maximum age (a plus group)
  Linf = 60, K = 0.35, t0 = -0.2,   # von Bertalanffy growth (cm, 1/year)
  lwa = 0.01, lwb = 3,              # weight = lwa * length^lwb (g, cm)
  Lm50 = 30, Lm95 = 38,             # maturity at length (cm)
  Ls50 = 25, Ls95 = 32,             # selectivity of the fishery at length (cm)
  M = 0.4,                          # natural mortality of the adults (1/year)
  h = 0.8, R0 = 1e6                 # steepness, unfished recruitment
)
dat <- check_dat(inp)
## Length-weight coefficient for catch weight-at-age missing: dat$lwaF. Setting dat$lwaF equal to stock length-weight coefficient: dat$lwa
## Length-weight exponent for catch weight-at-age missing: dat$lwbF. Setting dat$lwbF equal to stock length-weight exponent: dat$lwb
## No natural mortality at age provided. Setting M-at-age based on the Gislason's (2010) empirical formula.
```

[`plot_iamse_lh()`](https://tokami.github.io/iamse/reference/plot_iamse_lh.md)
shows what
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
derived:

``` r

plot_iamse_lh(dat)
```

![](stock_files/figure-html/unnamed-chunk-4-1.png)

**After changing an input, run
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
again**: the derived quantities do not update themselves. With
`dat$fixProcs <- TRUE`,
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
keeps `weight`, `weightF`, `mat`, `matw`, `sel` and `Msel` as they are,
e.g. when you have set them yourself.

## Time: years, seasons and ages

| Element | Meaning                                                   |
|---------|-----------------------------------------------------------|
| `ny`    | number of historical years                                |
| `ns`    | number of seasons per year                                |
| `amax`  | maximum age; ages 0 to `amax`, the last a plus group      |
| `asmax` | number of age-season groups, `(amax + 1) * ns`            |
| `ages`  | age in the middle of each season, a matrix ages × seasons |

``` r

c(ny = dat$ny, ns = dat$ns, amax = dat$amax, asmax = dat$asmax)
##    ny    ns  amax asmax 
##    30     4     8    36
```

With seasons, the model keeps track of the age-season group of a fish:
its age and the season of the year. **Every quantity at age is stored as
a vector in age-season order**: age 0 in season 1, age 0 in season 2, …,
age 1 in season 1, and so on. `dat$as2a` and `dat$as2s` give the age and
season of each element:

``` r

head(data.frame(age = dat$as2a - 1, season = dat$as2s,
                length = round(dat$LA, 1),
                weight = round(dat$weight, 1),
                mat = round(dat$mat, 2),
                sel = round(dat$sel[[1]], 2)), 8)
##   age season length weight  mat  sel
## 1   0      1    6.5    2.8 0.00 0.00
## 2   0      2   10.9   13.5 0.00 0.00
## 3   0      3   15.0   35.1 0.00 0.02
## 4   0      4   18.8   68.6 0.02 0.09
## 5   1      1   22.3  113.7 0.07 0.27
## 6   1      2   25.4  169.3 0.19 0.54
## 7   1      3   28.3  234.0 0.38 0.75
## 8   1      4   31.0  306.2 0.57 0.88
```

You can give quantities at age as a matrix with one row per age and one
column per season, as a vector in age-season order, or as one value per
age (the same in all seasons);
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
turns them into vectors.

## Growth and length

The mean length at age `LA` follows the von Bertalanffy growth curve.
The length of the fish of one age-season group is normal with this mean
and a coefficient of variation `CVlen` (default 0.1); `plba` is the
probability of each length class (width `binwidth`) in each group.

Two inputs shape this distribution further. With growth-type groups
(`ngtg > 1`, groups that differ in Linf), `gtgNodes = "slice"` gives
each group the exact length distribution of its slice of Linf, so the
groups together keep the tails of the normal distribution. `spawnSD`,
the standard deviation of the birth date within a cohort in years
(default 0), widens the length distribution of the young fish, which
grow fastest. Survey compositions at length use the lengths at the date
of the survey (`surveyTimes`), not those in the middle of the time step.

Everything that depends on length is **averaged over this
distribution**, not taken at the mean length: `weight` is the mean
weight of the group (about `3 * CVlen^2` higher than the weight at the
mean length), `mat` the proportion mature, and `sel` the selectivity of
the fishery. Three products need their own averages:

- `weightF`, the mean weight of the **caught** fish, which are larger
  than the average fish of their group. Catches, and the conversion of a
  catch into a fishing mortality, use it.
- `matw`, the **spawning maturity**: the mature fish are the larger
  ones, so the spawning biomass is `weight * matw`, not `weight * mat`.
- `fecun`, the relative fecundity per unit of mature biomass (default
  1). It changes the spawning output that drives recruitment, not the
  reported spawning biomass.

``` r

round(rbind(weight = dat$weight, weightF = dat$weightF,
            mat = dat$mat, matw = dat$matw)[, seq(1, dat$asmax, by = dat$ns)], 2)
##         [,1]   [,2]   [,3]   [,4]    [,5]    [,6]    [,7]    [,8]    [,9]
## weight  2.77 113.68 384.07 723.54 1055.45 1341.91 1572.17 1749.34 1881.87
## weightF 3.04 134.22 391.56 724.91 1055.80 1342.04 1572.24 1749.38 1881.90
## mat     0.00   0.07   0.73   0.96    0.99    1.00    1.00    1.00    1.00
## matw    0.00   0.09   0.78   0.97    1.00    1.00    1.00    1.00    1.00
```

Instead of the parameters, `weight`, `weightF`, `mat` and `sel` can be
given at age directly; then
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
uses them as they are.

## Natural mortality

A single `dat$M` is the annual natural mortality **of the adults**: the
maturity-weighted average over the age-season groups. Its pattern over
ages is `dat$Msel`, by default the size-dependent natural mortality of
Gislason et al. (2010), scaled so that its adult average is 1. Small
fish therefore die faster than `M`:

``` r

## dat$M is now a matrix years x seasons; a row sums to the annual M
M.age <- sum(dat$M[1, ]) * dat$Msel[[1]]
round(M.age[seq(1, dat$asmax, by = dat$ns)], 2)   # in season 1, ages 0 to amax
## [1] 4.70 1.32 0.69 0.49 0.40 0.35 0.32 0.31 0.29
```

With growth-type groups (`dat$ngtg > 1`), Gislason’s formula \\M =
e^{0.55} L^{-1.61} L\_\infty^{1.44} K\\ takes each group’s own Linf by
default (`dat$MLinf = "group"`): fast growers are longer but have a
larger Linf, so M depends almost only on age. With
`dat$MLinf = "population"` all groups use the stock’s Linf, M depends
only on length, and the fast growers of a cohort live longer.

M is evaluated at the length in the middle of each time step. With
`dat$Mstep = "mean"` it is averaged along the growth within the step, so
that the survival of small fish, whose M changes fast, does not depend
on the number of seasons.

Without `dat$M`, the Gislason natural mortality is used as it is. A
matrix `dat$M` (years × seasons) gives the adult natural mortality of
each season and year; see [Intra-annual
dynamics](https://tokami.github.io/iamse/articles/seasons.html).

## Recruitment and spawning

| Element | Meaning (default) |
|----|----|
| `SR` | stock-recruitment function (`"bevholt"`), see [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md) |
| `h`, `R0` | steepness (0.74) and unfished recruitment (1e6) |
| `recAlpha`, `recBeta`, `recGamma`, `bp` | parameters of the other functions |
| `spawning` | proportion of the recruitment in each season (all in season 1) |
| `pzbm` | proportion of the total mortality of a season before spawning (0) |
| `fecun` | relative fecundity per unit of mature biomass (1) |

Spawning in several seasons gives several cohorts per year:

``` r

inp$spawning <- c(0.2, 0.6, 0.2, 0)   # normalised to sum to 1
dat2 <- check_dat(inp)
```

## Fishing history

The historical fishing mortality is `dat$FM`, a matrix years × seasons.
By default it is a developing fishery that peaks at the natural
mortality of the exploited ages. A vector of length `ny` is an annual F
spread evenly over the seasons.
[`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
rescales the history so that the stock ends at a given depletion
(`dat$depl`, relative to `dat$depl.quant`, Bmsy by default); it needs
the reference points first.

``` r

round(rowSums(dat$FM)[c(1, 10, 20, 30)], 3)
## [1] 0.043 0.241 0.404 0.388
```

To condition the history on a fitted assessment instead, see
[Conditioning on an
assessment](https://tokami.github.io/iamse/articles/conditioning.html),
for SPiCT or SAM.

## Observations

| Element | Meaning (default) |
|----|----|
| `surveyTimes` | time of each survey within the year (`c(1/12, 7/12)`) |
| `surveyBeforeAssessment` | whether a survey is available to the assessment of the same year |
| `selI`, `q`, `beta` | selectivity (that of the fishery), catchability (0.005) and hyperstability of each survey, \\I = q B^\beta\\ |
| `nyC`, `nyI`, `nyE` | number of historical years with catch, index and effort observations |
| `catchSeasons`, `effortSeasons` | 1: annual observations; `ns`: one per season |

The noise of the observations is part of the settings, `set$noise`.

## Changes over time

Most processes can change from year to year:

- `M` as a matrix years × seasons,
- `sel` and `Msel` as lists with one vector per year,
- `weight` and `weightF` as matrices with one column per year,
- `h` and `R0` as vectors with one value per year.

[`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)
sets these processes for the projection years as well, so that the
operating model and the reference points follow them into the future.
See [Time-varying
processes](https://tokami.github.io/iamse/articles/timevarying.html).

## Reference points

[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
adds the reference points as a data frame `dat$ref`, with one row per
year with conditions:

``` r

set <- check_set()
dat <- est_ref_levels(dat, set, stochastic = FALSE)
round(dat$ref[dat$ny, ], 3)
##     Fmsy     MSY     Bmsy   ESBmsy  SSBmsy       B0     ESB0
## 30 0.388 3797293 13557892 10633341 9306793 42216945 38632415
```

`Fmsy` is an annual fishing mortality, `MSY` an annual catch, and the
biomasses are the total (`Bmsy`, `B0`), spawning (`SSBmsy`) and
exploitable (`ESBmsy`, `ESB0`) biomass. Limits such as `Blim` are not
estimated; add them yourself, e.g. `dat$ref$Blim <- 0.2 * dat$ref$B0`.
Rerun
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
after every change of `dat` that affects productivity.

## All elements

[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
documents every input with its default
([`?check_dat`](https://tokami.github.io/iamse/reference/check_dat.md)).
The elements that
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
derives, and that you normally do not set:

| Element | Meaning |
|----|----|
| `asmax`, `ages`, `as2a`, `as2s`, `yvec`, `svec`, `s1vec`, `s1avec` | indices of ages, seasons and years |
| `LA`, `mids`, `plba`, `pabl` | length at age, length classes, probability of length at age and of age at length |
| `weight`, `weightF`, `mat`, `matw`, `sel`, `Msel`, `fecun` | processes at age, in age-season order |
| `age0`, `indage0` | the age of recruits and their age-season group |
| `ref` | reference points, from [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md) |
