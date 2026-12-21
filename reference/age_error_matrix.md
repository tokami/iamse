# Ageing error matrix

The probability of reading age \\j\\ (columns) for a fish of true age
\\i\\ (rows), ages 0 to `n - 1`, the last a plus group. `set$ageError`
is either a number, the standard deviation (years) of a normal reading
error, discretised to the ages (the youngest and oldest ages take the
tails), or the matrix itself.

## Usage

``` r
age_error_matrix(x, n)
```

## Arguments

- x:

  `set$ageError`.

- n:

  Number of ages.

## Value

An `n x n` matrix whose rows sum to 1.
