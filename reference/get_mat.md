# Maturity at age from maturity at length

`get_mat()` computes a logistic maturity at length from the lengths at
50% and 95% maturity and converts it to maturity per age-season group
with the probability of length at age.

## Usage

``` r
get_mat(Lm50, Lm95, mids, plba)
```

## Arguments

- Lm50:

  length at 50% maturity

- Lm95:

  length at 95% maturity

- mids:

  midlengths

- plba:

  probability of being in mids given age

## Value

A vector of maturity per age-season group.
