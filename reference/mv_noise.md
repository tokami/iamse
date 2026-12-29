# Multivariate noise at age from a noise specification

Draws
[`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md)
with `mv = TRUE` (one column per age) for the years `yrs` from a
specification of
[`noise_spec()`](https://tokami.github.io/iamse/reference/noise_spec.md):
with a matrix `sd`, row by row with the `sd` of each year (all at once
if they are the same, so that the random stream is that of a vector
`sd`).

## Usage

``` r
mv_noise(n, sp, dat, yrs = seq_len(n), hist = NULL)
```

## Arguments

- n:

  number of rows

- sp:

  specification, see
  [`noise_spec()`](https://tokami.github.io/iamse/reference/noise_spec.md)

- dat:

  data list

- yrs:

  absolute years of the rows (for a matrix `sd`)

- hist:

  noise of the previous year

## Value

matrix with `n` rows
