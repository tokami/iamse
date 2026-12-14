# Identifiers of harvest control rules

Returns the identifiers of the rules in `set$hcr`, for labels and to
select results.

## Usage

``` r
hcr_ids(x)
```

## Arguments

- x:

  An HCR created with
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md) or a
  `def_hcr_*()` function, a list of them (e.g. `set$hcr`), or a
  character vector of identifiers.

## Value

A character vector of identifiers.
