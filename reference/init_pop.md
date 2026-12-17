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

The catch at age `obs$obsCA` is annual (years x ages). With catches
observed per season (`dat$catchSeasons == dat$ns`, `ns > 1`),
`obs$obsCAS` holds it per season: a list of `ns` matrices (years x
ages), each with noise of its own (`errs$time$eCmvAS`, see
[`caas_errs()`](https://tokami.github.io/iamse/reference/caas_errs.md)),
and `obsCA` is their sum (without `set$sampling`). The weights, maturity
and natural mortality at age per season are in `WAAsS`, `WAAcS`,
`propMatureS` and `obsMAAS` (same layout). Otherwise these are `NULL`.

## See also

[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)

## Examples

``` r
dat <- check_dat(stocklist$cod, verbose = FALSE)
pop <- init_pop(dat, check_set(), verbose = FALSE)
rowSums(pop$CW)
#>  [1]  34142.44  46448.68  57976.78  68458.15  77728.56  85675.60  92334.95
#>  [8]  97723.56 102026.71 105256.28 107619.21 109191.61 110142.74 110434.81
#> [15] 110264.87 109697.06 108784.05 107601.37 106111.01 104443.59 102572.22
#> [22] 100487.79  98238.19  95854.68  93317.31  90659.22  87865.11  84965.97
#> [29]  81965.72  78886.24  75701.58  72456.09  69139.69  65787.71  62381.67
```
