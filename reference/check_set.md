# Check and complete the simulation settings

`check_set()` completes the settings list `set` of the simulations with
defaults: the noise of all processes and observations, the settings of
the reference point estimation, the number of replicates and projection
years and the timing of the advice. The harvest control rules to
evaluate are added to `set$hcr` afterwards.

## Usage

``` r
check_set(set = NULL)
```

## Arguments

- set:

  List of settings; `NULL` (default) gives all defaults. Settings that
  are already given are kept.

## Value

The completed settings list `set`.

## Details

Noise: `set$noise$time` holds the noise over time within a replicate and
`set$noise$rep` the noise between replicates (drawn once per replicate).
Each element is a vector `c(sd, rho, bias.cor)` of the log-normal noise
of
[`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md)
(default `c(0, 0, 0)`, no noise): `R` recruitment, `F` fishing
mortality, `M` natural mortality, `H` steepness, `R0` unfished
recruitment, `Alpha`, `Beta` the parameters of the stock-recruitment
function, `Mat` maturity, `Sel` selectivity, `W` weight, `Imp`
implementation of the advice, `C` catch observations, `I` index
observations, `E` effort observations, and `CmvA`, `CmvL`, `ImvA`,
`ImvL` the multivariate noise of the catch and index observations at age
and length. `ImvA` and `CmvA` may also be a
`list(sd, rho, bias.cor, cor)` with one `sd` per age (0 to `amax`) or a
matrix of them, one row per year, and `cor` the correlation between the
ages (e.g. 1 between the ages of an assessment's plus group); or a list
with one such element (or vector) per survey (`ImvA`) or, for the catch
at age per season, per season (`set$noise$time$CmvA`), see
[`noise_spec()`](https://tokami.github.io/iamse/reference/noise_spec.md).

Where some of them apply: `F` only to the fishing mortality of the
history
([`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)).
In the projection F follows from the advice, whose noise is `Imp`, and
the reference points
([`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md),
[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md))
are those of a constant F. `Imp` multiplies the advice of every rule,
whether it is a catch, a fishing mortality or an escapement biomass (see
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)).

Process noise on the numbers at age: `set$noise$time$N` is the process
error on survival of SAM (`stockassessment`), \\\log N\_{a+1,y+1} = \log
N\_{a,y} - Z\_{a,y} + \eta\\. The numbers at the start of every year are
multiplied by log-normal noise, one value per age (since birth) and
year, independent between years; the plus group gets one value, and so
do all growth-type groups of an age. The recruits are not affected,
their noise is `R` (as in SAM, where they have a standard deviation of
their own). `c(sd, rho, bias.cor)` has the same `sd` for all ages, and
`rho` is the correlation between neighbouring ages (0 in SAM), not
between years. Or, as for `ImvA`, a `list(sd, rho, bias.cor, cor)` with
one `sd` per age (0 to `amax`), or a matrix years x ages. With
`bias.cor = 0` the median of the noise is 1, so that it adds fish on
average (a factor \\\exp(sd^2/2)\\ per year); `bias.cor = 1` keeps the
mean survival. The noise can also add fish to a cohort. It applies to
the history, the projection and the stochastic reference points, but not
to the equilibrium (or burn-in) the history starts from. Only over time:
there is no `set$noise$rep$N`.

Sampling of the compositions: by default the catch and survey
observations at length and age (`obsCL`, `obsCA`, `obsIL`, `obsIA`) are
the expected numbers with the log-normal noise above. `set$sampling`
samples fish from them instead: a list with elements `CL`, `CA`, `IL`,
`IA` (catch and survey at length and age), each `list(n, theta)` with
`n` fish per year (per survey) and, optionally, `theta` the precision of
a Dirichlet-multinomial sample (default `Inf`: multinomial; smaller
values give overdispersed samples, an effective sample size of roughly
\\(n + n\theta)/(n + \theta)\\). The observation is then the number of
fish sampled per length class or age, e.g.
`set$sampling <- list(CL = list(n = 200), IA = list(n = 100, theta = 20))`.
All rules of a replicate see the same samples. `CA` also samples the
seasonal catch at age (`obsCAS`), `n` fish per season. For the surveys
(`IL`, `IA`) the element may also be a list with one specification per
survey (`NULL`: not sampled).

A trawl survey: `set$sampling$IL` with `type = "survey"` simulates the
hauls of a survey from the expected numbers at length (see
[`sample_survey()`](https://tokami.github.io/iamse/reference/sample_survey.md)):
`nhaul` hauls (50); a year effect of catchability with log-normal sd
`sdYear` (0); a patchy density, log-normal between hauls with sd
`sdHaul` (1), and a proportion `pPres` (1) of hauls within the
distribution; size segregation, every haul tilting the length
composition by a normal deviate of sd `sdSeg` (0) per `wseg` (20) cm
around `Lseg` (the mean length); a gear selectivity at length, logistic
with `L50`, `L95` (none) and a dome above `Ldome` (`Inf`) of width
`wdome` (50); Poisson catches with the expected catch per haul `qh` (1)
times the expected numbers; all fish of `Lall` cm and more measured, of
the smaller ones at most `nsub` per haul (`Inf`), raised to the catch of
the haul. `obsIL` is then the raised mean catch per haul at length
divided by `qh` (an index on the scale of the expected numbers, set by
`dat$q`) and `obsILn` the number of fish measured per length class. The
log-normal noise `ImvL` comes on top: set it to 0. E.g.
`set$sampling$IL <- list(list(type = "survey", nhaul = 350, pPres = 0.7, sdHaul = 1.2, sdYear = 0.25, Lall = 50, nsub = 75), NULL)`.

Ageing error: `set$ageError` is the sd (years) of a normal error of the
age readings, discretised to the ages (the youngest and oldest ages take
the tails), or a matrix of the probabilities of the read ages (columns)
given the true ages (rows), ages 0 to `dat$amax`. It applies to the age
compositions (`obsCA`, `obsCAS`, `obsIA`) before they are sampled.

Compositions at length: with the length-based processes (`dat$plba`),
the catch and survey observations at length (`obsCL`, `obsIL`) are made
by default (`set$lengthComps = TRUE`). They are the largest observations
(one column per length class) and no rule of iamse uses them;
`set$lengthComps <- FALSE` leaves them out (`NULL`), which makes
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
faster. Their noise is drawn anyway, so all other results stay the same.

Simulation:

- nysim, nrep:

  Number of projection years (35) and replicates (50).

- seed:

  Seed of the simulations (`NA`: one is drawn by
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)).

- burnin:

  Years simulated before the historical period under the conditions of
  the first year. `NA` (default): none if the stock starts at its exact
  equilibrium for the initial F (stock-recruitment functions with a
  closed-form equilibrium), 500 otherwise (hockey-stick, bent hyperbola,
  which start from the unfished stock).

- recordLast:

  `0` (default) records the biomasses `TSBfinal`, `SSBfinal`, `ESBfinal`
  at the start of the year, `1` at its end.

- surveyBeforeRec:

  Logical; whether the surveys take place before the recruitment of a
  season (`FALSE`).

- maxF:

  Upper bound of the annual fishing mortality when solving for the F of
  a TAC (5).

Reference points, see
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md):

- refN:

  Number of stochastic replicates (1000).

- refYears:

  Years simulated to equilibrium (300, at least 100).

- refYearsMSY:

  Years at the end of these over which the yield is averaged (100, less
  than `refYears`).

- refMethod:

  `"mean"` (default) or `"median"`, the average over years and
  replicates.

Timing of the advice:

- assessmentTiming:

  Season in which the assessment takes place and the advice is given
  (default 1). The advice covers one year from that season: with
  `dat$ns = 4` and `assessmentTiming = 3`, seasons 3 and 4 of the advice
  year and seasons 1 and 2 of the next. Until then the fishing mortality
  of the previous advice applies (in the first projection year, the
  seasonal pattern of the last historical year). Seasons are counted
  from the spawning season, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- assessmentInterval:

  Years between assessments (default 1).

`assessmentIntYear`, `stab` and `spType` are set for backward
compatibility and currently not used.

## See also

[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
[`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)

## Examples

``` r
set <- check_set()
set$nysim <- 20
set$nrep <- 10
set$noise$time$R <- c(0.6, 0.3, 1)  ## sd, rho, bias correction
```
