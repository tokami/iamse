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
and length.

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
seasonal catch at age (`obsCAS`), `n` fish per season.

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
