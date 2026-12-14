# Define a SAM-based harvest control rule

`def_hcr_sam()` defines a rule that fits the state-space assessment
model SAM (package `stockassessment`) with its default configuration to
the catch and index observations at age, and advises the catch of the
short-term forecast at status quo fishing mortality. If the fit or the
forecast fails, the fallback rule `nonconvHCR` gives the advice and the
replicate is marked as not converged.

## Usage

``` r
def_hcr_sam(
  id = "sam",
  nonconvHCR = NULL,
  silent = TRUE,
  verbose = FALSE,
  env = NULL
)
```

## Arguments

- id:

  Name/ID of HCR. Default: "sam"

- nonconvHCR:

  HCR used when the assessment fails, e.g.
  `def_hcr_conscat(set. = set)`. `NULL` (default) uses the
  constant-catch rule of
  [`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md)
  with its defaults. The name of an HCR function in the global
  environment is accepted from earlier versions.

- silent:

  Logical; passed to
  [`stockassessment::sam.fit()`](https://rdrr.io/pkg/stockassessment/man/sam.fit.html).
  Default `TRUE`.

- verbose:

  Logical; print a message when the assessment fails. Default `FALSE`.

- env:

  Deprecated. If an environment, the rule is also assigned there under
  its identifier, as in earlier versions. Default `NULL`.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
Put it into `set$hcr`, e.g.
`set$hcr <- list(def_hcr_ref(set. = set), def_hcr_sam())`.

## Note

Needs the package `stockassessment` (not on CRAN, see
<https://github.com/fishfollower/SAM>).
