# Generate (auto-correlated) log-normal noise

`gen_noise()` draws multiplicative log-normal noise, either a time
series with first-order auto-correlation or, with `mv = TRUE`, a vector
per age (or length class) with a correlation that decreases with the
distance between ages. It generates every noise of the simulations, see
`set$noise` in
[`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

## Usage

``` r
gen_noise(
  n,
  sd,
  rho = 0,
  bias.cor = 0,
  mv = FALSE,
  dat = NULL,
  by.asmax = FALSE,
  by.length = FALSE,
  hist = NULL,
  cor = NULL
)
```

## Arguments

- n:

  Number of values (time steps, or rows with `mv = TRUE`).

- sd:

  Standard deviation on the log scale; with `mv = TRUE` also one per age
  (or age-season group, length class).

- rho:

  Auto-correlation; between time steps, or with `mv = TRUE` between
  neighbouring ages (\\\rho^{\|i - j\|}\\). Default `0`.

- bias.cor:

  Bias correction: `0` (default) none, the median of the noise is 1; `1`
  the log-scale mean is \\-sd^2/2\\, so that the mean is 1; `2` the
  noise is drawn with
  [`mu_conv()`](https://tokami.github.io/iamse/reference/mu_conv.md) and
  [`sd_conv()`](https://tokami.github.io/iamse/reference/sd_conv.md),
  with mean 1 and standard deviation `sd` on the natural scale. With
  `mv = TRUE` only `0` and `1`.

- mv:

  Logical; multivariate noise over ages or lengths. Default `FALSE`.

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md);
  needed with `mv = TRUE` for the number of ages (`amax + 1`),
  age-season groups (`asmax`) or length classes. Default `NULL`.

- by.asmax:

  Logical; with `mv = TRUE`, one value per age-season group instead of
  per age. Default `FALSE`.

- by.length:

  Logical; with `mv = TRUE`, one value per length class. Default
  `FALSE`.

- hist:

  Noise of the previous time step (natural scale) that the
  auto-correlated series continues from; `NULL` (default) starts the
  series in its stationary distribution.

- cor:

  With `mv = TRUE`, the correlation matrix between the columns instead
  of \\\rho^{\|i - j\|}\\, e.g. 1 between the ages of a plus group, so
  that they get the same deviate. Default `NULL`.

## Value

A vector of `n` values on the natural scale, or with `mv = TRUE` a
matrix with `n` rows and one column per age, age-season group or length
class.

## Details

With `rho > 0`, the log noise is an AR(1) process around the log-scale
mean (`bias.cor`) with stationary standard deviation `sd`
(`sd_conv(1, sd)` with `bias.cor = 2`), so the bias correction holds for
autocorrelated noise as well.

## Examples

``` r
set.seed(1)
e <- gen_noise(1000, sd = 0.3, rho = 0.5, bias.cor = 1)
mean(e)
#> [1] 0.9939644
```
