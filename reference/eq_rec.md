# Equilibrium recruitment of the operating model

Annual recruitment at which the operating model of
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) is
in equilibrium under constant mortality, used to start its burn-in (and
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)) at
the equilibrium for the initial fishing mortality instead of at the
unfished recruitment.

## Usage

``` r
eq_rec(
  NAAS1,
  ZAA,
  weight,
  mat,
  pzbm,
  spawning,
  asmax,
  indage0,
  ns,
  SR,
  h,
  ssbpr0,
  R0,
  bp,
  beta,
  alpha,
  eR
)
```

## Arguments

- NAAS1:

  equilibrium numbers at age-season for recruitment 1.

- ZAA:

  total mortality at age-season.

- weight, mat:

  weight and maturity at age-season.

- pzbm:

  proportion of total mortality before maturation.

- spawning:

  spawning proportion per season.

- asmax, indage0, ns:

  age-season dimensions, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- SR:

  stock-recruitment function, see
  [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md).

- h:

  steepness.

- ssbpr0:

  unfished spawning biomass per recruit per season.

- R0:

  unfished recruitment.

- bp, beta, alpha:

  parameters of
  [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md).

- eR:

  recruitment error multiplier.

## Value

The equilibrium annual recruitment, or `NULL` for stock-recruitment
functions without a closed form (`"hockey-stick"`, `"bent-hyperbola"`),
for which the caller keeps the unfished start.

## Details

With constant recruitment `R` the population is `R * NAAS1` (`NAAS1` =
[`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md)
with `R0 = 1`, an exact equilibrium of the season loop), so the spawning
biomass in spawning season `s` is `R * phi(s)`. The equilibrium solves
`R = eR * rec_func(SSB = R * phi(s))`, which has a closed form for
`"bevholt"`, `"bevholt2"`, `"ricker"` and `"average"`:
`(eR phi - a) / (b phi)`, `log(eR bp phi) / (beta phi)` and `eR R0`. A
stock that cannot replace itself gets 1e-10 (the floor
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
uses for negative recruitment), which keeps logarithms and gradients
finite when an optimiser tries F above Fcrash. With several spawning
seasons, the spawning-weighted mean over seasons is returned. The
computation is arithmetic plus
[`max()`](https://rdrr.io/r/base/Extremes.html) only, so it is safe for
automatic differentiation with `RTMB` (see `R/conditioning.R`).
