# Time series of an MSE

`plot_iamse_ts()` plots a quantity of the operating model over the
historical period and the projection, for each harvest control rule: the
median over replicates as a line and the central intervals given by
`bands` as shaded bands. The historical period (the same for all rules)
is drawn in the navy of the package logo on a light background.
[`plot_iamse_cw()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md),
[`plot_iamse_b()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md)
and
[`plot_iamse_f()`](https://tokami.github.io/iamse/reference/plot_iamse_cw.md)
are this function for catch, biomass and fishing mortality;
[`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md)
combines several of them.

Each rule keeps its colour (see
[`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md))
when only some rules are plotted (`hcrs`). With up to four rules, the
lines are labelled in the right margin instead of a legend.

## Usage

``` r
plot_iamse_ts(
  dat,
  set,
  resMSE,
  quant = "TSB",
  rel = FALSE,
  hcrs = NULL,
  bands = c(0.95, 0.5),
  med = TRUE,
  reps = NULL,
  ref = TRUE,
  hist = TRUE,
  direct.labels = NULL,
  plot.legend = NULL,
  labs = NULL,
  cols = NULL,
  ylim = NULL,
  xlim = NULL,
  xlab = "Year",
  ylab = NULL,
  xaxt = "s",
  yaxt = "s",
  leg.pos = "topleft",
  leg.ncol = 1,
  leg.cex = 0.85,
  leg.bg = NA,
  main = NULL
)
```

## Arguments

- dat:

  Data object as returned by
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
  with reference points (see
  [`est_ref_levels()`](https://tokami.github.io/iamse/reference/est_ref_levels.md)).

- set:

  Settings list used for the MSE
  ([`check_set()`](https://tokami.github.io/iamse/reference/check_set.md)).

- resMSE:

  Result of
  [`run_mse()`](https://tokami.github.io/iamse/reference/run_mse.md).

- quant:

  Quantity to plot: `"TSB"` (total biomass, end of the year; default),
  `"SSB"`, `"ESB"` (spawning and exploitable biomass), `"CW"` (catch in
  weight), `"TAC"`, `"FM"` (annual fishing mortality) or `"R"`
  (recruitment).

- rel:

  Logical; relative to the reference point (catch / MSY, F / Fmsy, B /
  Bmsy, ...) of each replicate. Default `FALSE`.

- hcrs:

  Names or positions of the rules to plot. Default: all.

- bands:

  Widths of the central intervals over the replicates, e.g.
  `c(0.95, 0.5)` (default) for the 95% and 50% intervals. In the
  projection, the narrowest is a band and the wider ones are dotted
  lines, drawn for up to two rules only. `NULL` for none.

- med:

  Logical; draw the median. Default `TRUE`.

- reps:

  Numbers of replicates to draw as thin lines ("spaghetti"). Default
  `NULL`, none.

- ref:

  Logical; draw the reference point (a line at 1 for `rel = TRUE`; Blim
  as well if `dat$ref$Blim` exists and `quant = "TSB"`). Default `TRUE`.

- hist:

  Logical; draw the historical period. Default `TRUE`.

- direct.labels:

  Logical; label the rules in the right margin. Default `NULL`: if there
  are at most four rules.

- plot.legend:

  Logical; draw a legend. Default `NULL`: if the rules are not labelled
  directly and there is more than one.

- labs:

  Labels of the rules. Default: their names.

- cols:

  Colours of all rules of `resMSE` (not only of `hcrs`). Default
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

- ylim, xlim:

  Axis limits (x in calendar years, see `dat$startYear`). Default: from
  the data, y starting at 0.

- xlab, ylab:

  Axis labels.

- xaxt, yaxt:

  `"n"` suppresses the axis.

- leg.pos, leg.ncol, leg.cex, leg.bg:

  Position, columns, size and background of the legend.

- main:

  Title. Default none.

## Value

Invisibly, a list with the medians (rules x years).

## See also

[`plot_iamse()`](https://tokami.github.io/iamse/reference/plot_iamse.md),
[`plot_iamse_kobe()`](https://tokami.github.io/iamse/reference/plot_iamse_kobe.md),
[`plot_iamse_boxplot()`](https://tokami.github.io/iamse/reference/plot_iamse_boxplot.md),
[`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md)
