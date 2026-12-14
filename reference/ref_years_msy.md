# Years over which the equilibrium yield and biomass are averaged

`set$refYearsMSY`, at most `set$refYears - 1` (the first simulated year
has no surplus production), as in
[`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md).
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)
enforces this, but `set$refYears` can be changed later.

## Usage

``` r
ref_years_msy(set)
```

## Arguments

- set:

  settings list

## Value

integer
