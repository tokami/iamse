# Create a harvest control rule

`hcr()` turns a function into a harvest control rule (HCR) that can be
evaluated with
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md). The
`def_hcr_*()` functions use it to create the built-in rules; use it
directly for your own rules.

## Usage

``` r
hcr(fun, id, type = c("tac", "f", "escapement"))

is_hcr(x)

# S3 method for class 'iamse.hcr'
print(x, ...)

# S3 method for class 'hcr'
print(x, ...)
```

## Arguments

- fun:

  A function with the arguments `obs`, `tacs` and `pars`, see Details.

- id:

  Character string identifying the rule, in
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)
  results, summaries and plots. Has to be unique among the rules of one
  run.

- type:

  `"tac"` (default), `"f"` or `"escapement"`, see Details.

- x:

  An object.

- ...:

  Not used.

## Value

The function with class `c("iamse.hcr", "hcr")` and the attributes `id`
and `type`.

## Details

An HCR is called in every assessment year of the projection with

- obs:

  the observations up to the assessment: catches (`obsC`, `timeC`),
  survey indices (`obsI`, `timeI`, one element per survey) and, if
  observed, effort (`obsE`, `timeE`)

- tacs:

  the data frame of the earlier advice of this rule in this replicate,
  or `NULL` in the first advice year

- pars:

  the true state of the operating model: `bbmsy`, `ffmsy`, `b`, `f`,
  `fmsy`, `bmsy`, `blim` (if `dat$ref$Blim` is given), and numbers,
  natural mortality, selectivity and weight at age-season (`n`, `m`,
  `sel`, `weight`), the number of seasons `ns`

It returns `tacs` with one row added by
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md). A
rule of `type = "tac"` gives its advice as a catch (`TAC.` of
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)),
which the operating model converts to the fishing mortality that takes
it. A rule of `type = "f"` gives its advice as an annual fishing
mortality (`F.` of
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md)),
which is applied directly; the realised catch is recorded as its TAC. A
rule of `type = "escapement"` gives its advice as the total biomass to
leave at the end of the advice period (`B.` of
[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md));
the operating model fishes at the fishing mortality that leaves it (none
if the stock is below it), at most at the annual F in `F.` (if given),
and records the realised catch as its TAC.

## See also

[`get_tacs()`](https://tokami.github.io/iamse/reference/get_tacs.md),
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md),
[`vignette("hcrs", package = "iamse")`](https://tokami.github.io/iamse/articles/hcrs.md)

## Examples

``` r
## advise the same catch every year
constTAC <- hcr(function(obs, tacs = NULL, pars = NULL)
                    get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 1000,
                            obs. = obs),
                id = "constTAC")
constTAC
#> <HCR> constTAC (advice as catch)

## fish at half of Fmsy
halfFmsy <- hcr(function(obs, tacs = NULL, pars = NULL)
                    get_tacs(tacs. = tacs, id. = "halfFmsy",
                            F. = 0.5 * pars$fmsy, obs. = obs),
                id = "halfFmsy", type = "f")

## evaluate both: set$hcr <- list(constTAC, halfFmsy)
```
