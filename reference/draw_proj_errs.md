# Noise of the projection of one replicate

Draws the time-varying noise of all projection years at once, continuing
autocorrelated noise from the history (`pop$errs`), and returns it in
the form of `set$errs`, from which
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
takes year `y - dat$ny`
([`get_errs()`](https://tokami.github.io/iamse/reference/get_errs.md)).
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
passes it to every rule of a replicate, so that all rules see the same
noise (common random numbers): otherwise the noise of each year would be
drawn from the random number stream after the previous rule, and the
differences between rules would include different noise. The
between-replicate noise is that of the history.

## Usage

``` r
draw_proj_errs(dat, set, pop, nysim)
```

## Arguments

- dat, set:

  data and settings of the replicate.

- pop:

  the history of the replicate, as returned by
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md).

- nysim:

  number of projection years.

## Value

list with `time` (one value or row per projection year) and `rep`.
