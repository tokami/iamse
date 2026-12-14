# Whether recruitment needs a floor

[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) and
[`sim_hist()`](https://tokami.github.io/iamse/reference/sim_hist.md)
floor recruitment at 1e-10 with `max(rec, 1e-10)` (the only form that is
safe for automatic differentiation). For the stock-recruitment functions
below recruitment cannot become negative as long as steepness stays
below one, so the floor, which expands the AD tape, is skipped for them.
Both functions must use the same rule to agree exactly.

## Usage

``` r
rec_clamp(SR, h)
```

## Arguments

- SR:

  stock-recruitment function, see
  [`rec_func()`](https://tokami.github.io/iamse/reference/rec_func.md).

- h:

  steepness over time, including noise.

## Value

Logical.
