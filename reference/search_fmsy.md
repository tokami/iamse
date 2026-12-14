# Search for Fmsy with an upper bound that grows when needed

Maximises `fn` over log F in `[log(fmin), log(upper)]`, starting with
`upper = fmax`. While the maximum lies within 5% of the upper bound, the
bound is raised four-fold, up to `fmax.limit`.

## Usage

``` r
search_fmsy(fn, fmax = 10, fmax.limit = 100, fmin = 0.001)
```

## Arguments

- fn:

  function of log F returning the long-term yield

- fmax:

  initial upper bound

- fmax.limit:

  largest upper bound

- fmin:

  lower bound

## Value

the result of [`optimise()`](https://rdrr.io/r/stats/optimize.html) on
the log scale
