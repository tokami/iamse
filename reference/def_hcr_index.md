# Define an index-based harvest control rule

`def_hcr_index()` defines an empirical "x over y" harvest control rule:
the advice is a reference catch multiplied by the ratio of the mean of
the last `x` index values to the mean of the `y` values before those,
\$\$\text{TAC} = C\_\text{ref} \\ \bar I\_{\text{last } x} / \bar
I\_{\text{previous } y},\$\$ optionally limited by a stability clause
and reduced by a precautionary buffer. With several surveys, the ratio
is computed per survey and averaged.

## Usage

``` r
def_hcr_index(
  id = "r23",
  x = 2,
  y = 3,
  stab = TRUE,
  lower = 0.8,
  upper = 1.2,
  clType = "TAC",
  clyears = 1,
  red = NA,
  redyears = 3,
  redAlways = FALSE,
  ffmsySD = 0,
  bbtriggerSD = 0,
  rightRef = 1,
  assessmentInterval = 1,
  env = NULL
)
```

## Arguments

- id:

  Character string identifying the HCR. Used as the name of the created
  function, in `set$hcr`, and in summaries and plots.

- x:

  Number of most recent index values in the numerator. Default 2.

- y:

  Number of index values before those in the denominator. Default 3.

- stab:

  Logical; if `TRUE` (default), limit the advice to between `lower` and
  `upper` times the reference catch. Whether a bound was hit is recorded
  in the column `hitSC` of `tacs` (1 lower, 2 upper, 0 none).

- lower, upper:

  Bounds of the stability clause, relative to the reference catch.
  Defaults 0.8 and 1.2 (at most 20% change).

- clType:

  Reference catch: `"TAC"` (default) uses the previous advice of the
  rule, and in the first year the mean of the last three observed
  catches; `"observed"` uses the mean of the last `clyears` observed
  catches.

- clyears:

  Number of observed catches averaged for `clType = "observed"`. Default
  1.

- red:

  Precautionary buffer: the advice is multiplied by `1 - red` when the
  perceived fishing mortality is above \\F\_{MSY}\\ or the perceived
  biomass below \\B\_{MSY}/2\\. `NA` (default) switches it off. The
  perceived status is the true status of the operating model plus normal
  errors with standard deviations `ffmsySD` and `bbtriggerSD`.

- redyears:

  The buffer is not applied again within `redyears` years of its last
  application. Default 3.

- redAlways:

  Logical; if `TRUE`, apply the buffer whenever `redyears` allows it,
  regardless of the stock status. Default `FALSE`.

- ffmsySD, bbtriggerSD:

  Standard deviations of the errors of the perceived \\F/F\_{MSY}\\ and
  \\B/B\_{MSY}\\ used by the buffer. Default 0.

- rightRef:

  Probability that the buffer decision based on the perceived status is
  kept; with probability `1 - rightRef` it is reversed. Default 1.

- assessmentInterval:

  Years covered by one piece of advice. Default 1; other values are not
  supported by the rule yet.

- env:

  Deprecated. If an environment, the rule is also assigned there under
  its identifier, as in earlier versions. Default `NULL`.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md),
e.g.
`set$hcr <- list(def_hcr_index(id = "r23"), def_hcr_index(id = "r12", x = 1, y = 2))`.

## Details

The function returns the HCR (see
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)). Like every
HCR, it has the signature `function(obs, tacs = NULL, pars = NULL)`:
`obs` holds the observations, `tacs` the previous advice of the rule,
and `pars` the true state of the operating model, used here only for the
precautionary buffer.

## See also

[`vignette("hcrs", package = "iamse")`](https://tokami.github.io/iamse/articles/hcrs.md)

## Examples

``` r
if (FALSE) { # \dontrun{
  ## 2 over 3 rule with a 20% stability clause
  set$hcr <- list(def_hcr_index(id = "r23"),
               ## 1 over 2 rule without stability clause
               def_hcr_index(id = "r12", x = 1, y = 2, stab = FALSE))
} # }
```
