# Seed of an MSE run

Returns `seed` if it is a single number, otherwise draws one from the
current random number stream, so that a run without a seed in `set$seed`
is still reproducible after
[`set.seed()`](https://rdrr.io/r/base/Random.html) and behaves the same
whether it runs in serial or in parallel. The seed is kept small enough
for `seed + nrep` to stay a valid integer.

## Usage

``` r
resolve_seed(seed, nrep = 1)
```

## Arguments

- seed:

  `set$seed`: a single number, `NULL` or `NA`.

- nrep:

  number of replicates.

## Value

A single integer.
