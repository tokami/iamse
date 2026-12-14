# Simulate an age-based population

`sim_pop()` simulates the population of `dat` under a constant fishing
mortality for `set$refYears` years, with the noise in `set$errs`. It is
the fast C++ engine of the equilibrium simulations of
[`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)
and
[`est_productivity()`](https://tokami.github.io/iamse/reference/est_productivity.md),
which optimise its yield over `logFM`. Only the first element of
`dat$Msel` and `dat$sel` is used; time-varying stocks are handled per
year by the caller.

## Arguments

- logFM:

  Log of the annual fishing mortality.

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md),
  with the noise of the simulation in `set$errs`.

- out:

  `1` returns the mean or median (`set$refMethod`) surplus production
  (the yield at equilibrium) over the last `set$refYearsMSY` years; `0`
  a list with the annual catch (`CW`), total, exploitable and spawning
  biomass (`TSB`, `ESB`, `SSB`), surplus production (`SP`), spawning
  potential ratio (`SPR`), recruitment (`rec`), spawning output
  (`SSB2`), and the final numbers, maturity and weight per age-season
  group (`NAAS`, `maty`, `weighty`).

## Value

See `out`.
