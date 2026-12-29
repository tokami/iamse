# Check and complete the life-history data

`check_dat()` validates the life-history and stock data of the operating
model and completes them: missing inputs get defaults, and the
per-age-season quantities (length, weight, maturity, selectivity and
natural mortality at age, the age-season indices) are derived from the
parameters given. Run it once before
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)
and
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
and again after changing `dat`.

## Usage

``` r
check_dat(dat = NULL, verbose = TRUE)
```

## Arguments

- dat:

  List with the life-history and stock data; `NULL` (default) gives a
  generic stock with all defaults. See Details.

- verbose:

  Logical; print messages about the defaults that are used. Default
  `TRUE`.

## Value

The completed data list `dat`.

## Details

Main inputs (defaults in parentheses):

- `ny`, `ns`, `amax`:

  Number of historical years (35), seasons per year (1) and the maximum
  age (10); ages 0 to `amax`, the last being a plus group.

- `startYear`:

  Calendar year of the first historical year (1). Only a label: the
  years of the observations (row names of `obs$obsCA` & co.,
  `obs$timeC`, `obs$timeI`, `obs$timeE`) and the time axes of the plots
  are calendar years, `startYear + y - 1` for year `y`; everything
  inside iamse counts years from 1. Set by the conditioning functions to
  the first year of the assessment that the history matches.

- `Linf`, `K`, `t0`:

  Von Bertalanffy growth. Missing ones default to 100, 0.1 and -0.1 (all
  three unless `weight` at age is given, which makes a stock without
  length), and length at age, the probability of length at age (`plba`,
  with `CVlen`, default 0.1, and `binwidth`, default 1) and the
  length-based processes below are derived.

- `lwa`, `lwb` (`lwaF`, `lwbF`):

  Length-weight relationship of the stock (of the catch); alternatively
  `weight` (`weightF`) at age. Default 0.01 and 3 (weight in g, length
  in cm); `lwaF`, `lwbF` default to `lwa`, `lwb`. See "Averages over
  length" below.

- `Lm50`, `Lm95`:

  Length at 50% and 95% maturity; alternatively `mat` at age. With
  growth parameters and neither given, as in
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md):
  `Lm50` from `Linf` (Froese and Binohlan 2000), \\\log\_{10} L_m =
  0.8979 \log\_{10} L\_\infty - 0.0782\\, and `Lm95 = 1.1 Lm50` (at most
  `0.99 Linf`), also if only `Lm50` is given. Not if `mat` or `sel` is
  given at age.

- `Ls50`, `Ls95`:

  Length at 50% and 95% selectivity of the fishery (default: the
  maturity parameters); alternatively `sel` at age.

- `M`, `Msel`:

  Natural mortality, see below.

- `MLinf`:

  Which Linf enters the Gislason natural mortality with growth-type
  groups: `"group"` (default), each group's own Linf; `"population"`,
  the Linf of the stock (`dat$Linf`). See below.

- `gtgNodes`:

  How the growth-type groups split the normal distribution of Linf:
  `"midpoint"` (default; a normal length distribution within each group)
  or `"slice"` (each group is its equal-probability slice of the
  distribution of Linf, with the exact length distribution of the slice,
  so that the groups together give exactly the normal distribution,
  tails included) or `"smooth"` (as `"slice"`, but the numbers at Linf
  are interpolated between the groups instead of a step at the slice
  bounds: each group is spread over its neighbours' slices by a hat
  function of the probability, so that the compositions are not lumpy
  where survival differs between neighbouring groups), see
  [`gtg_groups()`](https://tokami.github.io/iamse/reference/gtg_groups.md)
  and
  [`len_dist()`](https://tokami.github.io/iamse/reference/len_dist.md).

- `spawnSD`:

  Standard deviation of the birth date within a cohort, in years (0): a
  fish born earlier is older and longer. Widens the length distribution
  of the young fish (by about the growth rate times `spawnSD`); the fish
  stay in their age-season group.

- `Mstep`:

  The Gislason natural mortality of a time step: `"mid"` (default) at
  the length in the middle of the step, `"mean"` averaged along the
  growth within the step (8 points), as a continuous M would act.
  Matters for small fish, whose M changes fast with length, and for long
  time steps.

- `FM`, `depl`:

  Historical fishing mortality, see below, and the target depletion of
  [`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
  (0.5).

- `Fseason`:

  Relative fishing mortality per calendar season in the projection (`ns`
  values, normalised to a mean of 1; default all 1). The F that takes a
  TAC, or the F of an F or escapement rule, is multiplied by it in each
  season, so a TAC is caught with this seasonal pattern and an annual F
  stays the sum over the seasons. The reference points
  ([`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
  [`sbr()`](https://tokami.github.io/iamse/reference/sbr.md),
  [`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md))
  use the same pattern, so Fmsy is the annual F of a fishery with this
  pattern. The historical F is `dat$FM` as given.

- `SR`, `h`, `R0`:

  Stock-recruitment function (`"bevholt"`), see
  [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md),
  steepness (0.74) and unfished recruitment (1e6); `bp`, `recAlpha`,
  `recBeta`, `recGamma` (0) parameterise the other functions.

- `spawning`:

  Proportion of the recruitment per season (all in season 1); normalised
  to sum to 1. The age-season groups count the seasons since birth;
  `dat$as2c` is the calendar season of each group for the main spawning
  season (the largest element), see Seasons below.

- `pzbm`:

  Proportion of the total mortality before spawning (0).

- `surveyTimes`, `surveyBeforeAssessment`, `selI`, `q`, `beta`:

  One element per survey: the time of the survey within the year
  (`c(1/12, 7/12)`; the survey's lengths are those at this time,
  `dat$plbaI`), whether it is available to the assessment of the same
  year (`c(TRUE, FALSE)`), its selectivity (that of the fishery),
  catchability (0.005) and hyperstability, \\I = q B^\beta\\ (1).

- `nyC`, `nyI`, `nyE`, `catchSeasons`, `effortSeasons`:

  Number of historical years with catch, index and effort observations
  (`ny`, `ny`, none) and whether catches and effort are observed per
  season (1: annual).

- `fixProcs`:

  If `TRUE`, `weight`, `weightF`, `mat`, `matw`, `sel` and `Msel` are
  kept as they are when `check_dat()` is run again (`FALSE`).

Natural mortality: a single value of `dat$M` is the annual natural
mortality averaged over the adults, i.e. the maturity-weighted mean over
the age-season groups. Its distribution over ages is given by
`dat$Msel`, by default Gislason's (2010) size-dependent natural
mortality, which is scaled so that its adult average is 1 (unless
`dat$fixProcs`). Without `dat$M`, the Gislason natural mortality at age
is used as it is and `dat$M` is its adult average. A matrix `dat$M`
(years x seasons) gives the adult average per season.

Gislason et al. (2010) predict \\M = e^{0.55} L^{-1.61} L\_\infty^{1.44}
K\\. With growth-type groups (`dat$ngtg > 1`), `dat$MLinf = "group"`
(default) uses each group's own Linf: a fast grower is longer at a given
age, which lowers its M, but has the larger Linf, which raises it, so M
depends almost only on age (\\\propto L\_{\infty,g}^{-0.17}\\).
`dat$MLinf = "population"` uses the stock's Linf for all groups: M
depends only on length, so at a given age the fast growers die more
slowly and the survivors of a cohort shift towards them (natural
mortality from size-dependent predation). The two are the same with one
group. Length-based assessments may assume either (e.g. TropFishR2's
`m_gislason(by = "length")` is the population form), and estimates of
low F are sensitive to the difference.

Inputs at age: `mat`, `weight`, `weightF`, the elements of `sel`, `Msel`
and `selI` can be given as a matrix with one row per age (0 to `amax`)
and one column per season, as a vector with one value per age-season
group (`amax * ns`, age-season order: age 0 season 1, age 0 season 2,
...) or as one value per age (used in all seasons). They are stored as
vectors in age-season order (`sel`, `Msel`, `selI` as lists of them;
`weight`, `weightF` as a matrix with one column per year if they vary
over time). A single `sel` (not a list) is scaled to a maximum of 1.
Without growth parameters and `Msel`, natural mortality is the same at
all ages; `Msel` is scaled to an adult average of 1 as above, also when
given at age.

Seasons: the columns of `dat$FM` and `dat$M` are calendar seasons
(season 1 starts the year). The age-season groups are counted from
birth, and each takes the F and M of the calendar season it is in when
its cohort is born in the main spawning season (`dat$as2c`). With one
spawning season this is exact for any season; with spawning in several
seasons, the cohorts born in the other seasons get the F and M of the
main one's calendar (an approximation).

Historical fishing mortality: without `dat$FM`, the fishing history of a
developing fishery, peaking at the natural mortality of the exploited
ages.
[`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md)
rescales it to a given depletion. A vector of length `ny` is the annual
F, spread evenly over the seasons; otherwise `dat$FM` is a years x
seasons matrix.

Averages over length: within an age-season group, length is normal with
mean `LA` and CV `CVlen`, and every process derived from length is
averaged over these lengths, including products of processes: `weight`
is the mean weight of the group (not the weight at its mean length,
which is about \\3 CV^2\\ lower); `weightF` is the mean weight of the
caught fish, \\E\[s w\] / E\[s\]\\ with the selectivity at length (per
year if `Ls50`, `Ls95` vary); and `matw`, the spawning maturity, is the
biomass-weighted maturity \\E\[w m\] / E\[w\]\\, so that `weight * matw`
is the mean spawning biomass of a fish of the group. All spawning
biomasses use `matw`; `mat` stays the proportion mature (used for the
observations and to scale `M`). Without length-based maturity, `matw` is
`mat`. The survey biomass index uses `weightF` if the survey has the
selectivity of the fishery of the year (the default of `selI`), and
`weight` if it has a selectivity of its own: `selI` is at age, so the
survey is assumed not to select within an age-season group.

Fecundity: `dat$fecun` is the relative fecundity per unit of mature
biomass (default 1), a single value, one value per age (0 to `amax`) or
per age-season group (`amax * ns`). The spawning output that drives
recruitment is \\\sum N w m f e^{-p\_{zbm} Z}\\; the reported spawning
biomass (SSB) does not include it. With Beverton-Holt recruitment
parameterised by steepness, only the pattern over ages matters; with
`dat$recAlpha`, `dat$recBeta` or `dat$bp`, these refer to the spawning
output.

## See also

[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md),
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
[stocklist](https://tokami.github.io/iamse/reference/stocklist.md) for
example stocks.

## Examples

``` r
dat <- check_dat(stocklist$cod, verbose = FALSE)
c(ny = dat$ny, ns = dat$ns, amax = dat$amax)
#>   ny   ns amax 
#>   35    1   25 
```
