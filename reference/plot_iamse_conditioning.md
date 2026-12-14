# Diagnostic plots for a conditioned operating model

Six panels comparing the conditioned operating model with the assessment
it was conditioned on: fishing mortality (absolute and relative to
`Fmsy`), exploitable biomass (absolute and relative to `ESBmsy`), catch
relative to `MSY`, and recruitment.

The operating model is shown by the median over its replicates and the
range of the replicates (band), the assessment by a dashed line, with
its 95% confidence interval for the fitted relative biomass.

The catch panel is the one to look at: catch is **not** part of the
objective, so it shows how far the age-structured production of the
operating model is from the assessment's surplus-production curve.

## Usage

``` r
plot_iamse_conditioning(
  res,
  years = NULL,
  col = iamse_cols(1),
  col.assess = iamse_cols(2)[2],
  reps = FALSE
)
```

## Arguments

- res:

  an object of class `iamse.cond` from
  [`condition_on_spict()`](https://tokami.github.io/iamse/reference/condition_on_spict.md)

- years:

  optional vector of years for the x axis

- col:

  colour of the operating model

- col.assess:

  colour of the assessment

- reps:

  logical; draw the single replicates as thin lines as well

## Value

Invisibly `NULL`, called for its side effect.
