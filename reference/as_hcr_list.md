# Normalise set\$hcr to a named list of HCRs

Accepts an HCR, a list of HCRs or, for scripts written for earlier
versions, the names of HCR functions in the global environment.

## Usage

``` r
as_hcr_list(x, envir = globalenv())
```

## Arguments

- x:

  `set$hcr`

- envir:

  where to look up HCRs given by name

## Value

A list of HCRs, named by their identifiers.
