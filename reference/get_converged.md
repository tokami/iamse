# Converged replicates of an MSE

`get_converged()` keeps the replicates in which the assessments of the
harvest control rules converged (column `conv` of the advice table, see
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)),
so that the rules are compared on the same replicates.

## Usage

``` r
get_converged(
  mse,
  convyears = "all",
  convhcrs = "all",
  out = 0,
  verbose = FALSE
)
```

## Arguments

- mse:

  MSE results, see
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- convyears:

  Projection years (advice rows) in which the assessment has to have
  converged; `"all"` (default) all of them, `NA` none (all replicates
  are kept).

- convhcrs:

  Rules whose convergence counts, by position or name; `"all"`
  (default). A replicate is kept for every rule if it converged for all
  `convhcrs`; the rule `"refFmsy"` keeps all replicates. With
  `convhcrs = NA`, each rule keeps its own converged replicates (the
  reference and empirical rules all of them).

- out:

  `0` (default) returns the results, `1` the number of replicates kept
  per rule.

- verbose:

  Logical; print the number of converged replicates. Default `FALSE`.

## Value

With `out = 0`, `mse` with the replicates kept, named by their original
number, as an object of class `"iamse"`; with `out = 1`, the number of
replicates per rule.

## See also

[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
