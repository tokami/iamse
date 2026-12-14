# Age-season vector of a per-age quantity

Quantities at age are stored either as vectors over the age-season
groups (age-major: age 0 season 1, age 0 season 2, ...) or as matrices
with one row per age and one column per season. Returns the vector form,
as used by the operating model (`as.numeric(t(x))`).

## Usage

``` r
as_age_season(x)
```

## Arguments

- x:

  vector or matrix

## Value

numeric vector
