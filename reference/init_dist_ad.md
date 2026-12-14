# AD-safe initial age distribution

Vectorised, automatic-differentiation-safe equivalent of
[`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md).
[`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md)
assigns into a plain numeric matrix, which drops the `advector` class
and therefore cannot be taped by `RTMB`. This version returns the
identical result from a closed-form expression.

## Usage

``` r
init_dist_ad(M, FM, idw, asmax, indage0, ns, R0 = 1)
```

## Arguments

- M:

  natural mortality at age-season (length `asmax`)

- FM:

  fishing mortality at age-season (length `asmax`)

- idw:

  precomputed weights from
  [`init_dist_weights()`](https://tokami.github.io/iamse/reference/init_dist_weights.md)

- asmax:

  number of age-season groups

- indage0:

  index of the recruitment age-season group

- ns:

  number of seasons

- R0:

  unfished recruitment

## Value

Numeric (or `advector`) vector of length `asmax`.

## Details

[`init_dist_r()`](https://tokami.github.io/iamse/reference/init_dist_r.md)
builds `NAA[a, s] = R0 * spawning[s] * exp(-sum(ZAA[indage0:(a-1)]))`,
keeps only the age-season combinations present at the end of the year,
applies a plus-group correction to the last age and sums over seasons.
Only the exponentiated cumulative mortality depends on `FM`, so the
season mask can be precomputed with
[`init_dist_weights()`](https://tokami.github.io/iamse/reference/init_dist_weights.md)
and the remainder is a simple product.
