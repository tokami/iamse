# Process error on survival of an assessment as noise on the numbers

`surv_noise()` puts the process error on survival of an assessment
([`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md))
onto the ages of the operating model.

## Usage

``` r
surv_noise(obs, dat)
```

## Arguments

- obs:

  targets, see
  [`get_sam_targets()`](https://tokami.github.io/iamse/reference/get_sam_targets.md)

- dat:

  stock data list

## Value

A list with `eN`, the noise of the history (`dat$ny` x ages 0 to `amax`,
natural scale), and `noise`, the setting of `set$noise$time$N` that
continues it in the projection: the estimated `sd` per age, `rho = 0`,
`bias.cor`, and `cor`, which is 1 between the ages in the assessment's
plus group.

## Details

The operating model's ages count from birth. At the start of the year,
when the noise applies
([`n_errs()`](https://tokami.github.io/iamse/reference/n_errs.md)), they
are the ages of the assessment if the stock spawns in season 1, and one
less if it spawns later in the year. Ages up to the assessment's
youngest have no process error (its numbers are the recruitment), ages
above its oldest get that of the oldest. Nor does the first assessment
year.
