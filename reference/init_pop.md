# Initialise the operating model over the historical period

`init_pop()` simulates the stock over the `dat$ny` historical years,
season by season: it draws the noise of the replicate (or uses
`set$errs`), starts from the equilibrium of the first year, runs the
burn-in period (`set$burnin`), and records the population, the catches
and the catch, index and effort observations.
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) calls
it once per replicate and projects the result with
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md).

## Usage

``` r
init_pop(dat, set = NULL, out.opt = 1, verbose = TRUE, plot = FALSE, dbg = 0)
```

## Arguments

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  `NULL` (default) uses
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)
  (no noise).

- out.opt:

  What to return: `1` (default) the full history (see Value); `2`, `3`
  the total or spawning biomass at the start of the last historical year
  relative to the reference point `dat$depl.quant` of `dat$ref`; `6` the
  same as `2` for the first year; `4` the total biomass and `5` the
  catch of the last historical year. Options 2 to 6 are used by
  [`est_depletion()`](https://tokami.github.io/iamse/reference/est_depletion.md).

- verbose:

  Logical; print messages. Default `TRUE`.

- plot:

  Logical; plot the numbers at length per season in every year (needs
  the length-based processes, `dat$plba`). Default `FALSE`.

- dbg:

  Debugging level; `> 0` prints the initial age distribution of
  [`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md),
  the C++ implementation and the burn-in for comparison. Default `0`.

## Value

With `out.opt = 1`, a list with the numbers (`lastNAA`) and fishing
mortality (`lastFAA`) at age-season of the last season; the annual
biomasses `TSBfinal`, `SSBfinal`, `ESBfinal` (at the start or end of the
year, see `set$recordLast`); the years x seasons matrices of the total
(`TSB`, `TSB1plus`), exploitable (`ESB`) and spawning (`SSB`) biomass,
the catch (`CW`) and the fishing mortality (`FM`, including its noise);
the recruitment (`rec`), the spawning potential ratio (`SPR`) and the
unfished spawning biomass (`SSB0`) per year; `TACs`; the noise (`errs`);
and the observations (`obs`). Otherwise a single number, see `out.opt`.

## See also

[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)

## Examples

``` r
dat <- check_dat(stocklist$cod, verbose = FALSE)
pop <- init_pop(dat, check_set(), verbose = FALSE)
rowSums(pop$CW)
#>  [1] 13029.60 16427.90 19876.64 23497.46 27397.47 31622.18 36158.41 40971.41
#>  [9] 45910.23 50525.12 54409.66 57302.30 59259.60 60513.55 61256.37 61664.23
#> [17] 61945.87 62268.59 62745.92 63326.00 63881.06 64315.30 64575.98 64663.64
#> [25] 64582.45 64340.87 64025.45 63748.53 63598.73 63513.75 63181.95 62321.49
#> [33] 60742.11 58679.55 56502.38
```
