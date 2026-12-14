# Add a piece of advice to the advice table of an HCR

Every harvest control rule returns its advice by adding a row to the
data frame of its earlier advice. `get_tacs()` creates that row, with
all columns the operating model and the summary functions expect, and
appends it. Use it at the end of a custom HCR; see
[`vignette("hcrs", package = "iamse")`](https://tokami.github.io/iamse/articles/hcrs.md).

## Usage

``` r
get_tacs(tacs. = NULL, id. = "", TAC. = NA, obs. = NULL, F. = NULL, B. = NULL)
```

## Arguments

- tacs.:

  The advice table passed to the HCR (`tacs`), `NULL` in the first
  advice year.

- id.:

  Identifier of the HCR, recorded in the column `id`. A rule that falls
  back to another rule records the other rule's identifier.

- TAC.:

  The advice of a rule of `type = "tac"` (see
  [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)): one TAC
  per year of the management period, stored in the columns `TAC1`,
  `TAC2`, ...

- obs.:

  The observations passed to the HCR (`obs`); used to create one pair of
  columns for the estimated observation error of every survey.

- F.:

  The advice of a rule of `type = "f"`: one annual fishing mortality per
  year of the management period, stored in the columns `F1`, `F2`, ...
  The `TAC*` columns are then `NA`; the operating model records the
  realised catch in `TAC1`. For a rule of `type = "escapement"`, an
  optional upper limit of the annual fishing mortality.

- B.:

  The advice of a rule of `type = "escapement"`: one total biomass to
  leave at the end of the advice period per year of the management
  period, stored in the columns `B1`, `B2`, ... The operating model
  records the realised catch in `TAC1`.

## Value

`tacs.` with one row added. Columns other than `TAC*` and `id` (e.g.
`conv`, `hitSC`, estimates of an assessment) are `NA` or `FALSE` and can
be filled in by the HCR afterwards.

## Examples

``` r
## a rule that always advises the same catch
constTAC <- function(obs, tacs = NULL, pars = NULL)
    get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 1000, obs. = obs)
attr(constTAC, "id") <- "constTAC"
tacs <- constTAC(list(obsI = list(1:5)))
tacs <- constTAC(list(obsI = list(1:6)), tacs)
tacs[, c("TAC1", "id", "conv")]
#>   TAC1       id  conv
#> 1 1000 constTAC FALSE
#> 2 1000 constTAC FALSE
```
