# Plot trade-offs between IAMSE performance metrics

`plot_iamse_tradeoff()` produces a two-dimensional trade-off plot for
performance metrics summarising IAMSE management strategy evaluation
(MSE) results. Each point usually represents a harvest control rule
(HCR), positioned according to two selected metrics (e.g. average catch
vs. risk of falling below a biomass limit).

## Usage

``` r
plot_iamse_tradeoff(
  mets,
  metrics = c("avRelCatch", "PBBlim"),
  hcrs = NA,
  plot.legend = NULL,
  point.labels = NULL,
  xlim = NULL,
  ylim = NULL,
  labs = NULL,
  cols = NULL,
  pchs = NULL,
  alpha = 0.2,
  uncert.type = c("box", "cross"),
  cross.hcrs = NULL,
  connect = NULL,
  cols.connect = "#C9D1DC",
  shade = NULL,
  xlab = NULL,
  ylab = NULL,
  yaxt = "s",
  xaxt = "s",
  leg.pos = "topright",
  leg.ncol = 1,
  leg.cex = 0.85
)
```

## Arguments

- mets:

  Data frame or list returned by
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md),
  containing performance metrics for each HCR (and possibly for each
  stock or scenario). The object must include columns with the names
  specified in `metrics`.

- metrics:

  Character vector of length two specifying the names of the metrics to
  plot on the x- and y-axes, respectively. Default is
  `c("avRelCatch", "PBBlim")`. See
  [`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
  for available metric names.

- hcrs:

  Optional character vector or numeric indices specifying which HCRs to
  include in the trade-off plot. If `NA` (default), all HCRs in `mets`
  are plotted.

- plot.legend:

  Logical; draw a legend identifying the plotted HCRs. Default `NULL`:
  if the points are not labelled (`point.labels`).

- point.labels:

  Logical; label each point with the name of its HCR. Default `NULL`: if
  there are at most four HCRs.

- xlim:

  Optional numeric vector of length two giving the x-axis limits. If
  `NULL` (default), limits are chosen automatically based on the
  selected metric. A single element may be `NA` to keep the automatic
  limit on that side only.

- ylim:

  As `xlim`, for the y axis.

- labs:

  Optional character vector (or list of expressions) giving the legend
  labels. If `NULL` (default), `names(mets)` are used.

- cols:

  Optional vector of colours, one per HCR of `mets` (also when only some
  are selected with `hcrs`), recycled if shorter. If `NULL` (default),
  [`iamse_cols()`](https://tokami.github.io/iamse/reference/iamse_cols.md).

- pchs:

  Optional vector of plotting symbols, one per HCR, recycled if shorter.
  Default `21` (filled circle with a white ring) for all.

- alpha:

  Opacity of the uncertainty boxes. Default `0.2`.

- uncert.type:

  How the uncertainty around each point is drawn: `"box"` (default)
  fills the rectangle spanned by the two metrics' intervals, `"cross"`
  draws the two intervals as crossing segments. May be a vector of
  length `nms` to mix the two, which is useful when one rule has a much
  wider interval than the rest.

- cross.hcrs:

  Optional character vector of HCR names to draw as crosses regardless
  of `uncert.type`.

- connect:

  Optional character vector, or list of such vectors, naming HCRs to be
  joined by a line in the order given. Use it to show how a trade-off
  moves along a series of rules, e.g. decreasing catch fractiles.

- cols.connect:

  Colour(s) of the connecting lines, recycled over `connect`. Default
  `"grey80"`.

- shade:

  Optional numeric vector of length two or three. The first two elements
  shade a range on the x axis (e.g. a rebuilding-time window); a third
  element adds a vertical reference line. Non-finite entries are
  ignored, so an undefined rebuilding time simply shades nothing.

- xlab, ylab:

  Axis labels. If `NULL` (default), the metric names are used.

- yaxt, xaxt:

  Axis type passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  e.g. `"n"` to suppress the axis when several panels share it. Default
  `"s"`.

- leg.pos, leg.ncol, leg.cex:

  Position, number of columns and character expansion of the legend.

## Value

This function is called for its side effect of producing a plot.
Invisibly returns `NULL`.

## Details

The function takes the output from
[`est_metrics()`](https://tokami.github.io/iamse/reference/est_metrics.md)
and plots one metric on the x-axis and another on the y-axis, optionally
with a legend identifying the different HCRs.
