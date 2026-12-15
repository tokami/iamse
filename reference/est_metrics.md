# Performance metrics of an MSE

`est_metrics()` summarises the performance of every harvest control rule
over the replicates of an MSE: catch, risk, variability, stock status
and recovery, each over a period of the projection.

## Usage

``` r
est_metrics(
  mse,
  dat,
  set = NULL,
  mets = "all",
  gen.time = NULL,
  nysim = NULL,
  kobe.probs = c(0.25, 0.5, 0.75),
  level = 0.95,
  interval = c("ci", "range"),
  ref.hcr = "refFmsy",
  risk.limit = 0.05
)
```

## Arguments

- mse:

  MSE results, see
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md);
  for many purposes only the converged replicates (see
  [`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)).

- dat:

  Data list with reference points (`dat$ref`), see
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).
  The risk metrics need `Blim` (`riskssb`: `SSBlim`), e.g.
  `dat$ref$Blim <- 0.2 * dat$ref$B0`.

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  not needed (the number of projection years follows from `mse`).
  Default `NULL`.

- mets:

  Character vector of metrics, `<quantity>` or `<quantity>_<period>`, or
  `"all"` (default: every quantity over all projection years).
  Quantities, per replicate over the years of the period:

  `catch`

  :   Mean annual catch.

  `relcatch`

  :   Catch relative to the rule `ref.hcr` (by default `"refFmsy"`) in
      the same replicate: the ratio of the summed catches.

  `cmsy`

  :   Mean annual catch relative to MSY.

  `aavc`, `aavb`

  :   Average annual variation of the catch (of the total biomass): the
      sum of the absolute changes from one year to the next over the sum
      of the values.

  `risk`

  :   Probability that the total biomass is below \\B\_{lim}\\, averaged
      over the years (ICES risk type 1).

  `risk2`

  :   Probability that the total biomass falls below \\B\_{lim}\\ at
      least once (ICES risk type 2).

  `risk3`

  :   The highest annual probability of being below \\B\_{lim}\\ (ICES
      risk type 3).

  `riskssb`

  :   As `risk` for the spawning biomass and `SSBlim`.

  `bbmsy`, `ffmsy`

  :   Median of \\B/B\_{MSY}\\, \\F/F\_{MSY}\\ (total biomass, annual
      F).

  `trecov`

  :   Years until the total biomass first reaches \\B\_{MSY}\\; the
      length of the period if it does not.

  `t2risk`

  :   Years until the annual risk falls below `risk.limit` (bootstrap
      over the replicates).

  `conv`

  :   Proportion of the assessments that converged.

  Periods (relative to the first projection year): none or `all` (the
  whole projection), `firstN`, `lastN` (the first or last `N` years),
  `yN` (year `N` only), `amax` (the first `dat$amax` years), `st`, `lt`
  (short and long term, see `gen.time`). E.g. `"catch_first5"`,
  `"risk3_last10"`, `"bbmsy_y20"`.

- gen.time:

  Generation time in years, for the periods `st` (first `2 * gen.time`
  years) and `lt` (last `2 * gen.time` years). Without it, the first 5
  and the last 11 years. Default `NULL`.

- nysim:

  Number of projection years to evaluate (the first `nysim`). Default
  `NULL`: all.

- kobe.probs:

  Quantiles over the replicates reported for `bbmsy`, `ffmsy` and
  `trecov`. Default `c(0.25, 0.5, 0.75)`.

- level:

  Confidence level of the intervals. Default `0.95`.

- interval:

  `"ci"` (default): the confidence interval of the estimate, which
  narrows with more replicates; `"range"`: the central `level` range of
  the values of the replicates, i.e. the spread of the outcomes. For
  `catch`, `relcatch`, `cmsy`, `aavc`, `aavb`, `risk`, `risk2`,
  `riskssb` and `conv`.

- ref.hcr:

  Id of the rule that `relcatch` is relative to. Default `"refFmsy"`.

- risk.limit:

  Risk below which the stock counts as recovered in `t2risk`. Default
  `0.05`.

## Value

An object of class `"met"`: a list with one matrix per rule, with one
row per metric and the columns `loCI`, `mu`, `upCI` (lower bound,
estimate, upper bound), `se` (standard error of the mean over the
replicates) and `n` (number of replicates). For `bbmsy`, `ffmsy`,
`trecov` the three first columns are the quantiles `kobe.probs`. See
[`as.data.frame.met()`](https://tokami.github.io/iamse/reference/as.data.frame.met.md),
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md).

## Details

The reference points are those stored with each replicate (`refs`, see
[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md)),
otherwise `dat$ref`, by year.

Summaries over the replicates: `catch`, `relcatch`, `cmsy`, `aavc`,
`aavb` by the Hodges-Lehmann estimate (pseudo-median) and its confidence
interval (Wilcoxon signed-rank test); probabilities (`risk`, `risk2`,
`riskssb`, `conv`) by the mean and the Wilson interval; `risk3` by the
proportion in the year with the highest risk and its Wilson interval;
`bbmsy`, `ffmsy`, `trecov` by the quantiles `kobe.probs`; `t2risk` by
the median and the `level` range of 500 bootstrap samples. A rule
without catch has `catch`, `relcatch`, `aavc` of 0.

## See also

[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md),
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md),
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md),
[`est_cons_mets()`](https://tokami.github.io/iamse/reference/est_cons_mets.md)

## Examples

``` r
if (FALSE) { # \dontrun{
dat$ref$Blim <- 0.2 * dat$ref$B0
mets <- est_metrics(res, dat, mets = c("catch", "risk", "risk3_first10",
                                       "aavc", "bbmsy_last5"))
mets
as.data.frame(mets)
} # }
```
