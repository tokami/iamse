# Performance metrics of an MSE

`est_metrics()` summarises the performance of every harvest control rule
over the replicates of an MSE: the catch, the risk of the biomass
falling below \\B\_{lim}\\, the variability of the catch, the status
relative to the MSY reference points and recovery times.

## Usage

``` r
est_metrics(
  mse,
  dat,
  set = NULL,
  mets = "all",
  gen.time = NULL,
  nysim = NULL,
  kobe.probs = c(0.25, 0.5, 0.75)
)
```

## Arguments

- mse:

  MSE results, see
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md);
  for many metrics only the converged replicates (see
  [`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md)).

- dat:

  Data list with reference points (`dat$ref`, with `Blim` for the risk
  metrics), see
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md).

- set:

  Settings list, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md);
  gives the number of projection years. Default `NULL`: derived from the
  advice tables.

- mets:

  Character vector of the metrics to estimate, or `"all"` (default). The
  main ones, over all projection years:

  `"catch"`

  :   Annual catch, pooled over the years and replicates.

  `"risk"`

  :   Probability that the total biomass is below \\B\_{lim}\\, averaged
      over the years.

  `"aavc"`

  :   Average annual variation of the catch, the sum of the absolute
      changes over the sum of the catches.

  Further families, as `<metric><period>`: `CMSY*` the catch relative to
  that of the rule `"refFmsy"` (needs that rule); `PBBlim*` the risk;
  `AAVC*`, `AAVB*` the variation of catch and biomass; `BBmsy*`,
  `FFmsy*` the quantiles `kobe.probs` of \\B/B\_{MSY}\\ and
  \\F/F\_{MSY}\\; and `t2risk5`, `t2bmsy`, `t2btrigger`, `timeBmsy` the
  years until the risk falls below 5% or the biomass recovers to
  \\B\_{MSY}\\ or \\B\_{MSY}/2\\. The suffix gives the years: e.g.
  `first10`, `last5`, `amax` (the first `amax` years), `new` (all
  projection years), `new_st` and `new_lt` (the short and long term, see
  `gen.time`). Unknown names are dropped with a message.

- gen.time:

  Generation time in years. If given, the short term is the first
  `2 * gen.time` years and the long term the last `2 * gen.time` years;
  otherwise the first 5 and the last 11 years. Default `NULL`.

- nysim:

  Number of projection years; overrides the one of `set`. Default
  `NULL`.

- kobe.probs:

  Quantiles over the replicates reported for the status metrics
  `BBmsy*`, `FFmsy*`. Default `c(0.25, 0.5, 0.75)`.

## Value

An object of class `"met"`: a list with one matrix per rule, with one
row per metric and the columns `loCI`, `mu`, `upCI` (lower bound,
estimate, upper bound), `se` (standard error) and `n` (number of
replicates). For the quantile metrics the three first columns are the
quantiles `kobe.probs`. See
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md).

## Details

Catch metrics are summarised by the Hodges-Lehmann estimate and its 95%
confidence interval (Wilcoxon test), probabilities by a proportion and
its 95% (Wilson) confidence interval. The rule `"noF"` gets a catch of 0
and `"refFmsy"` a relative catch of 1.

## See also

[`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md),
[`get_converged()`](https://tokami.github.io/iamse/reference/get_converged.md),
[`plot_iamse_tradeoff()`](https://tokami.github.io/iamse/reference/plot_iamse_tradeoff.md)
