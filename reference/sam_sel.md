# Selectivity of the operating model from SAM's F at age

Converts F at age of a SAM fit into the selectivity of the operating
model: F at age relative to its maximum, for every age-season group of
the age (ages below SAM's youngest age: 0; above its oldest: the
oldest).

## Usage

``` r
sam_sel(faa, ages, dat, mean = FALSE)
```

## Arguments

- faa:

  F at age, years x ages (from
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md))

- ages:

  the ages of the columns of `faa`

- dat:

  stock data list

- mean:

  logical; one selectivity, averaged over the years

## Value

A list of selectivity vectors in age-season order, one per row of `faa`
(or one with `mean = TRUE`).
