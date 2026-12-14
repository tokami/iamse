# Apply a harvest control rule to the observations

`est_tac()` calls the harvest control rule `hcr.fun` with the
observations of the stock, its earlier advice and the parameters that
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md)
makes available to the rule. It is the place where the operating model
asks a rule for its advice.

## Usage

``` r
est_tac(obs., hcr.fun, tacs. = NULL, pars. = NULL)
```

## Arguments

- obs.:

  Observations available to the assessment (catches, indices, their
  timing, observations at age), as built by
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md)
  and
  [`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md).

- hcr.fun:

  The harvest control rule, see
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).

- tacs.:

  Data frame of the earlier advice of the rule, see
  [`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md);
  `NULL` (default) in the first assessment.

- pars.:

  List of quantities of the operating model available to the rule: the
  true stock status (`bbmsy`, `ffmsy`, `b`, `f`), the reference points
  of the year (`fmsy`, `bmsy`, `blim`), selectivity, catch weight,
  natural mortality and numbers at age (`sel`, `weight`, `m`, `n`), the
  errors of a pseudo assessment (`bbmsySD`, `bbmsyBias`, `ffmsySD`,
  `ffmsyBias`, `fmsyBias`, `tacSD`, from `set`) and the number of
  seasons (`ns`). Default `NULL`.

## Value

The advice table `tacs.` with one row added, see
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md).
