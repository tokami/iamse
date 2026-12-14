# Define an escapement harvest control rule

An escapement rule leaves a target biomass in the water and catches the
rest: every advice year, the operating model fishes at the fishing
mortality that leaves the target total biomass at the end of the advice
period, and does not fish if the stock is below the target. Escapement
strategies are common for short-lived stocks, whose recruitment depends
on the spawners left behind. The target is set on the true biomass of
the operating model, as for
[`def_hcr_ref()`](https://tokami.github.io/iamse/reference/def_hcr_ref.md),
so the rule shows what an escapement strategy could achieve with perfect
knowledge.

The rule is of `type = "escapement"` (see
[`hcr()`](https://tokami.github.io/iamse/reference/hcr.md)); the
realised catch is recorded as its TAC.

## Usage

``` r
def_hcr_escape(
  target = "blim",
  frac = 1,
  Fcap = NULL,
  id = NULL,
  set. = check_set()
)
```

## Arguments

- target:

  The biomass to leave: `"blim"` (default) or `"bmsy"` for the operating
  model's \\B\_{lim}\\ (`dat$ref$Blim`, which has to be set) or
  \\B\_{MSY}\\ (total biomass), or a positive number for an absolute
  biomass.

- frac:

  Multiplier of the target, e.g. `frac = 1.5` with `target = "blim"`
  leaves \\1.5 B\_{lim}\\.

- Fcap:

  Optional upper limit of the annual fishing mortality: `NULL` (default,
  only `set$maxF`), `"fmsy"` for the operating model's \\F\_{MSY}\\, or
  a positive number.

- id:

  Identifier of the rule; by default `"escape_<target>"`, with the
  fraction and the cap if given (e.g. `"escape_1.5blim_capFmsy"`).

- set.:

  Settings list as returned by
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  its `assessmentInterval` gives the number of years covered by one
  advice.

## Value

The HCR, see [`hcr()`](https://tokami.github.io/iamse/reference/hcr.md).

## Examples

``` r
set <- check_set()
## leave Bmsy, but fish at most at Fmsy
esc <- def_hcr_escape(target = "bmsy", Fcap = "fmsy", set. = set)
esc
#> <HCR> escape_bmsy_capFmsy (advice as escapement biomass)
```
