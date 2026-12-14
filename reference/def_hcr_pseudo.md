# Define a harvest control rule with a pseudo assessment

`def_hcr_pseudo()` defines an MSY rule that skips the assessment: it
takes the true stock status of the operating model (\\B/B\_{MSY}\\,
\\F/F\_{MSY}\\, \\F\_{MSY}\\) and adds log-normal errors and biases
given in the settings (`set$bbmsySD`, `set$bbmsyBias`, `set$ffmsySD`,
`set$ffmsyBias`, `set$fmsyBias`, `set$tacSD`; default 0). The target F
is \\F\_{MSY}\\, reduced by a hockey stick in \\B/B\_{MSY}\\ below
`breakpointB`, and the TAC is the catch at that F of the current stock.
With the fractiles below 0.5 the rule is precautionary with respect to
the errors.

## Usage

``` r
def_hcr_pseudo(
  id = "pseudo-msy",
  fractiles = list(catch = 0.5, ffmsy = 0.5, bbmsy = 0.5, bmsy = 0.5, fmsy = 0.5),
  breakpointB = 0,
  clType = "TAC",
  clyears = 1,
  stab = FALSE,
  lower = 0.8,
  upper = 1.2,
  env = NULL
)
```

## Arguments

- id:

  Name/ID of HCR. Default: "pseudo-msy"

- fractiles:

  List of the fractiles of the error distributions used for the `catch`,
  `ffmsy`, `bbmsy`, `bmsy` and `fmsy`; missing ones are 0.5 (the
  median). Default all 0.5.

- breakpointB:

  Breakpoint(s) of the hockey stick in units of \\B\_{MSY}\\: one value
  is \\B\_{trigger}\\ (with \\B\_{lim} = 0\\), two values are
  \\B\_{lim}\\ and \\B\_{trigger}\\; equal values give a knife edge (F =
  0 below). Default `0` (no reduction).

- clType:

  Reference catch of the uncertainty cap: `"TAC"` (default) the last
  TAC, `"observed"` the mean observed catch of the last `clyears` years.

- clyears:

  Number of years of the observed catch for the uncertainty cap.
  Default: 1.

- stab:

  Logical; apply the uncertainty cap. Default: FALSE.

- lower:

  Lower bound of the uncertainty cap, relative to the reference catch.
  Default: 0.8.

- upper:

  Upper bound of the uncertainty cap, relative to the reference catch.
  Default: 1.2.

- env:

  Deprecated. If an environment, the rule is also assigned there under
  its identifier, as in earlier versions. Default `NULL`.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
Put it into `set$hcr`, e.g.
`set$hcr <- list(def_hcr_ref(set. = set), def_hcr_pseudo())`.
