# Averages over the lengths within the age-season groups

Helpers of
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
for processes that depend on length. Within an age-season group, length
is normal with mean `LA` and standard deviation `CVlen * LA`. A process
that is nonlinear in length, and a product of processes, has to be
averaged over these lengths: the weight at the mean length
underestimates the mean weight, the caught fish are larger than the
average fish of the group, and the mature fish are the heavier ones.

`len_moment()` is the mean of \\L^b\\ by quadrature over the normal
distribution (truncated at 0), which is exact also for small fish whose
length spread is below the width of a length class.

`len_cov_factor()` is \\E\[f g\] / (E\[f\] E\[g\])\\ over the length
classes of each group (rows of `plba`); 1 where it is not defined. As a
ratio, it is insensitive to the discretisation of the length classes.

`logistic_len()` is the logistic ogive at length used for maturity and
selectivity, with the lengths at 50% and 95%.

## Usage

``` r
len_moment(mu, cv, b, nz = 401, lmin = 0)

len_cov_factor(plba, f, g)

logistic_len(L, L50, L95)
```

## Arguments

- mu:

  Mean lengths of the groups.

- cv:

  Coefficient of variation of length within a group (one value, or one
  per element of `mu`).

- b:

  Exponent.

- nz:

  Number of quadrature nodes. Default `401`.

- lmin:

  Lengths below `lmin` count as `lmin` (default 0), e.g. the 10 cm below
  which the Gislason M stays constant.

- plba:

  Probability of the length classes (columns) given the group (rows),
  see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- f, g:

  Values of two processes at the midpoints of the length classes.

- L:

  Lengths.

- L50, L95:

  Lengths at 50% and 95%.

## Value

`len_moment()` and `len_cov_factor()`: one value per group;
`logistic_len()`: one value per length.
