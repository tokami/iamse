# Can the installed spict run a management scenario under reportmode 1?

[`spict::add.man.scenario()`](https://rdrr.io/pkg/spict/man/add.man.scenario.html)
is what
[`def_hcr_spict_ices()`](https://tokami.github.io/iamse/reference/def_hcr_spict_ices.md)
uses to derive the advice, and in the released spict it refuses to run
unless the fit was made with `inp$reportmode = 0`, because it validates
the fit with `check.man()` at that function's default
`reportmode0 = TRUE`. Reporting every state is considerably slower,
which matters when an assessment is fitted in every advice year of every
replicate.

## Usage

``` r
spict_reportmode1_ok()
```

## Value

`TRUE` if a management scenario can be run on a reportmode 1 fit.

## Details

The `iamse` branch of spict
(`remotes::install_github("tokami/spict/spict", ref = "iamse")`) passes
`reportmode0 = FALSE` there, and additionally `ADREPORT`s `logCpred` and
`logBBmsy` under reportmode 1, which is everything the advice rule
needs. This function reports whether the installed spict has that
change, so that the harvest control rule can use the fast path where it
is available and fall back where it is not, rather than pinning the
analysis to one fork.

The check runs in two steps. The source of `add.man.scenario()` is
inspected first, which rules out the released spict without fitting
anything. If that passes, a small bundled data set (`pol$albacore`) is
fitted with `reportmode = 1` and the two things the rule needs are tried
for real: extracting the full `logCpred` series and running
`add.man.scenario()`. A spict that fixes one half but not the other
therefore reports `FALSE` instead of silently sending every advice year
to the fallback rule.

The result is cached for the session.

## See also

[`def_hcr_spict_ices()`](https://tokami.github.io/iamse/reference/def_hcr_spict_ices.md)
