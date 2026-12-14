# Patterns of historical fishing mortality

`f_pat()` returns a stylised history of the annual fishing mortality: 20
years without fishing, 10 years of increasing fishing up to `fmax`, and
then a flat, decreasing or increasing pattern.

## Usage

``` r
f_pat(fmax, fscen = 1)
```

## Arguments

- fmax:

  Maximum fishing mortality of the developing fishery.

- fscen:

  Scenario: `1` (default) flat at `fmax` for 20 years, `2` flat for 10
  years and then decreasing to `0.6 * fmax` over 10 years, `3` flat for
  10 years and then increasing to `1.4 * fmax`.

## Value

A vector of 50 annual fishing mortalities.

## Examples

``` r
plot(f_pat(0.5, 2), type = "l", xlab = "Year", ylab = "F")

```
