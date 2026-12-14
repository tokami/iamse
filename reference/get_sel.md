# Selectivity at age from selectivity at length

`get_sel()` computes a logistic selectivity at length from the lengths
at 50% and 95% selectivity and converts it to selectivity per age-season
group with the probability of length at age.

## Usage

``` r
get_sel(L50, L95, mids, plba)
```

## Arguments

- L50:

  length at 50% selectivity

- L95:

  length at 95% selectivity

- mids:

  midlengths

- plba:

  probability of being in mids given age

## Value

A list with one vector of selectivity per age-season group for each
element of `L50`, `L95`.
