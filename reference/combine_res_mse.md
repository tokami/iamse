# Combine MSE results run in separate chunks

Merges several
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
result objects that hold different replicates of the same set of harvest
control rules into one object, by concatenating the replicates of each
HCR. Use it when a run is split over several jobs (e.g. one job per seed
on a cluster) and the chunks have to be analysed together.

## Usage

``` r
combine_res_mse(x)
```

## Arguments

- x:

  A list of objects returned by
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

## Value

A single object of class `"iamse"`, with the replicates of all chunks
pooled per HCR.

## Details

All elements of `x` must contain the same harvest control rules, in the
same order. Replicates are renumbered consecutively, so that the result
looks like a single run with
`sum(sapply(x, function(y) length(y[[1]])))` replicates. Remember to set
`set$nrep` to that total before passing `set` on to
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
or the plotting functions.

## See also

[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md),
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)
