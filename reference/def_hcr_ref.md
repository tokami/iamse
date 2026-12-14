# Define a reference harvest control rule

Reference rules fish at a fixed fishing mortality, using the true state
of the operating model. They show what could be achieved with perfect
knowledge and serve as benchmarks for other rules. They are rules of
`type = "f"` (see
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)): the
operating model applies their fishing mortality directly and records the
realised catch as their TAC.

## Usage

``` r
def_hcr_ref(
  consF = 0,
  fracFmsy = NULL,
  id = NULL,
  set. = check_set(),
  env = NULL
)
```

## Arguments

- consF:

  `0` (default) for no fishing (identifier `"noF"`), `"fmsy"` for
  fishing at the operating model's \\F\_{MSY}\\ (`"refFmsy"`), or a
  positive number for a constant annual fishing mortality
  (`"consF_<value>"`).

- fracFmsy:

  If given, fish at this fraction of \\F\_{MSY}\\ (`"refFmsy_<value>"`);
  `consF` is then ignored.

- id:

  Identifier of the rule; by default derived from `consF` and `fracFmsy`
  as above.
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
  treats the rules `"noF"` and `"refFmsy"` as the references for some
  metrics.

- set.:

  Settings list as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  its `assessmentInterval` gives the number of years covered by one
  advice.

- env:

  Deprecated. If an environment, the rule is also assigned there under
  its identifier, as in earlier versions.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).
Put it into `set$hcr`, e.g.
`set$hcr <- list(def_hcr_ref(set. = set), def_hcr_ref(consF = "fmsy", set. = set))`.
