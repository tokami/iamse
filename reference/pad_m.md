# Extend a natural mortality matrix to more years

Pads a years x seasons matrix of natural mortality to `nyears` rows by
repeating its last row, so that every added year has the seasonal
pattern of the last provided year. Rows beyond `nyears` are kept.

## Usage

``` r
pad_m(M, nyears, ns, name = "dat$M")
```

## Arguments

- M:

  matrix with one row per year and one column per season.

- nyears:

  number of rows the matrix should have at least.

- ns:

  number of seasons; `M` must have `ns` columns.

- name:

  name of the object, used in messages.

## Value

The padded matrix.
