# Baranov catch equation

The catch in numbers, \\C = F/Z \\ N (1 - e^{-Z})\\ with \\Z = F + M\\,
of a time step with constant mortality.

## Usage

``` r
baranov(F, M, N)
```

## Arguments

- F:

  Fishing mortality (per age or age-season group).

- M:

  Natural mortality of the same time step.

- N:

  Numbers at the start of the time step.

## Value

The catch in numbers, the same length as the inputs.

## Examples

``` r
baranov(F = 0.2, M = 0.3, N = 1000)
#> [1] 157.3877
```
