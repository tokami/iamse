# Noise of one replicate or time step

`get_errs()` returns the noise of all processes and observations for the
time steps `x`: the values of `set$errs` if given (to reproduce or
condition a simulation), otherwise new noise drawn with
[`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md)
from `set$noise`. With `hist`, auto-correlated noise continues from the
last value of `hist$errs`, and the new values are appended to it.

## Usage

``` r
get_errs(dat, set, x, hist = NULL, rep = FALSE)
```

## Arguments

- dat:

  Data list, see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

- x:

  Indices of the years (`set$errs$time`) or replicate (`set$errs$rep`)
  to return.

- hist:

  The state of the stock with the noise so far (`hist$errs`), see
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md).
  Default `NULL`.

- rep:

  Logical; noise between replicates (`set$noise$rep`, `set$errs$rep`)
  instead of over time. Default `FALSE`.

## Value

A list with one element per process (`eF`, `eR`, `eM`, `eH`, `eR0`,
`eAlpha`, `eBeta`, `eMat`, `eSel`, `eW`, `eImp`, `eC`, `eE`), a list
with one element per survey (`eI`), and the multivariate noise of the
observations at age and length (`eCmvA`, `eCmvL`, `eImvA`, `eImvL`).
Over time and with noise on the numbers at age (`set$noise$time$N`) also
`eN`, a matrix years x ages (0 to `amax`) that multiplies the numbers at
the start of each year.
