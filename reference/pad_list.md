# Extend a per-year list to more years

Pads a list with one element per year (e.g. `dat$sel` or `dat$Msel`) to
`nyears` elements by repeating its last element. A list with a single
element is time-invariant and returned unchanged, as are elements beyond
`nyears`.

## Usage

``` r
pad_list(x, nyears)
```

## Arguments

- x:

  list with one element per year, or a single element.

- nyears:

  number of elements the list should have at least.

## Value

The padded list.
