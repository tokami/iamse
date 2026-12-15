# Normalise an input at age to a vector in age-season order

The operating model stores every quantity at age as a vector with one
value per age-season group, in age-season order (age 0 season 1, age 0
season 2, ...): the R code and
[`sim_pop()`](https://tokami.github.io/iamse/reference/sim_pop.md) (C++,
which reads a matrix column by column) then agree. `at_age_vec()`
accepts

- a vector of length `amax * ns` (age-season order),

- an `amax` x `ns` matrix (ages in rows, seasons in columns),

- a vector of length `amax` (one value per age, used in all seasons),

- a single value (used for all groups).

`at_age_list()` does this for every element of a list (`sel`, `Msel`,
`selI`); `at_age_weight()` keeps a matrix with one row per age-season
group and one column per year (`weight`, `weightF`).

## Usage

``` r
at_age_vec(x, amax, ns, name = "x", ngtg = 1)

at_age_list(x, amax, ns, name = "x", ngtg = 1)

at_age_weight(x, amax, ns, name = "x", ngtg = 1)
```

## Arguments

- x:

  input at age

- amax:

  number of ages (including age 0)

- ns:

  number of seasons

- name:

  name of the input, for the error message

## Value

A numeric vector of length `amax * ns`; for `at_age_list()` a list of
them; for `at_age_weight()` such a vector or an `amax * ns` x years
matrix.
