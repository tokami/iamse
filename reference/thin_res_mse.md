# Drop the parts of an MSE result that the analysis does not need

Removes the per-replicate observation series, random deviations and
reference-level table from a
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
result. These make up the great majority of the object but are not read
by
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md),
[`est_cons_mets()`](https://tokami.github.io/iamse/reference/est_cons_mets.md),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)
or any of the `plot_iamse_*` functions, so dropping them on load makes a
full analysis fit in memory.

## Usage

``` r
thin_res_mse(x, keep = NULL)
```

## Arguments

- x:

  An object returned by
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md) or
  [`combine_res_mse()`](https://tokami.github.io/iamse/reference/combine_res_mse.md).

- keep:

  Optional character vector of field names to keep instead of the
  default set. Names that a replicate does not have are ignored.

## Value

`x` with each replicate reduced to `keep`, class and names retained.

## Details

A result of 50 replicates x 18 harvest control rules over a 96-year
projection occupies roughly 770 MB of memory; thinned it is about 45 MB,
so ten such chunks go from about 7.7 GB to 1.3 GB. Reference levels for
the metrics come from `dat$ref`, not from the replicates, so nothing
downstream changes.

Thinning cannot be undone: each replicate's observations (`obs`), random
deviations (`errs`) and reference levels (`refs`) are gone, so a thinned
object can no longer be used to re-run or diagnose an individual
replicate. Keep the unthinned result on disk if that may be needed.

The fields kept are the biomass, catch, recruitment and fishing
mortality series (`TSB`, `SSB`, `ESB`, `CW`, `FM`, `rec`), their
end-of-year values (`TSBfinal`, `SSBfinal`, `ESBfinal`), the TACs
(`TACs`, `TACprev`), the advice table (`tacs`) and the terminal numbers
and fishing mortality at age (`lastNAA`, `lastFAA`).

## See also

[`combine_res_mse()`](https://tokami.github.io/iamse/reference/combine_res_mse.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
