# Run a management strategy evaluation

`run_mse()` runs the management strategy evaluation: for each of
`set$nrep` replicates it simulates the historical period with
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) and
projects it with every harvest control rule in `set$hcr` over
`set$nysim` years with
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md).
All rules see the same noise in a replicate. With `ncores > 1` the
replicates run in parallel (via `future`), with the same seeds as in a
serial run.

## Usage

``` r
run_mse(dat, set, fest = NULL, ncores = 1, globals = NULL, verbose = TRUE)
```

## Arguments

- dat:

  Data list with reference points, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
  and
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).

- set:

  settings, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).
  `set$hcr` holds the harvest control rules to evaluate: a list of HCRs
  created with the `def_hcr_*()` functions or
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md), e.g.
  `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_index(id = "r23"))`.
  Their identifiers name the elements of the result.

- fest:

  Optional matrix of the historical annual fishing mortality, one row
  per replicate (at least `set$nrep`) and one column per year, e.g.
  estimated per replicate. Needs the noise of every replicate in
  `set$errs` (lists `time` and `rep`). Default `NULL`: `dat$FM`.

- ncores:

  Number of cores; replicates are run in parallel if `ncores > 1` (then
  `verbose` is `FALSE`). Default `1`.

- globals:

  character vector with the names of objects in the global environment
  that a custom HCR looks up by name at run time; they are sent to the
  workers (only if ncores \> 1). The HCRs themselves and the settings of
  the `def_hcr_*()` rules travel with `set$hcr`; a custom rule defined
  in the global environment that uses other global objects needs them
  named here.

- verbose:

  Logical; print the replicate being run. Default `TRUE`.

## Value

A list of class `"iamse"` with one element per harvest control rule,
named by
[`hcr_ids()`](https://tokami.github.io/iamse/reference/hcr_ids.md), each
a list of the `set$nrep` replicates as returned by
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
after the last projection year. The seed used is attached as attribute
`"seed"`. See
[`summary.iamse()`](https://tokami.github.io/iamse/reference/summary.iamse.md),
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md),
[`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md),
and
[`thin_res_mse()`](https://tokami.github.io/iamse/reference/thin_res_mse.md)
to make the object smaller.

## See also

[`combine_res_mse()`](https://tokami.github.io/iamse/reference/combine_res_mse.md)
to combine runs in chunks.
