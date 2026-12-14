# Number of cores for parallel::mclapply()

[`parallel::mclapply()`](https://rdrr.io/r/parallel/mclapply.html)
forks, which Windows does not support (`mc.cores > 1` is an error
there): run serially on Windows.

## Usage

``` r
mc_cores(ncores)
```

## Arguments

- ncores:

  requested number of cores

## Value

integer
