# Reference points for all years

`dat$ref` has one row per historical year, and per projection year with
given conditions
([`add_future()`](https://tokami.github.io/iamse/reference/add_future.md)).
Extends it to `nyall` years with the reference points of its last row.

## Usage

``` r
extend_refs(refs, nyall)
```

## Arguments

- refs:

  data frame `dat$ref`

- nyall:

  number of years (historical and projection)

## Value

data frame with at least `nyall` rows
