# Colours of the iamse plots

`iamse_cols()` returns the categorical palette of the package, derived
from the colours of its logo: blue, orange, green, rose, plum, gold, sky
and wine, in that order. The order is fixed: the first three colours
remain distinguishable for readers with red-green colour vision
deficiency, also when any two of them are next to each other, so compare
up to three rules where it matters, or use the `hcrs` argument of the
plotting functions. Beyond eight rules, the colours repeat and the
plotting functions switch to dashed lines.

`iamse_col()` returns the colours of other plot elements: `"ink"` (text,
axes, the historical period; the navy of the logo), `"muted"` (secondary
text), `"grid"`, `"hist"` (shading of the historical period), `"ref"`
(reference points).

## Usage

``` r
iamse_cols(n = 8, alpha = 1)

iamse_col(what = c("ink", "muted", "grid", "hist", "ref"))
```

## Arguments

- n:

  Number of colours. Default: all eight.

- alpha:

  Opacity between 0 and 1. Default `1`.

- what:

  Name of the plot element, see Description.

## Value

A character vector of colours.

## Examples

``` r
iamse_cols(3)
#> [1] "#0769A2" "#DD7614" "#076E23"
barplot(rep(1, 8), col = iamse_cols(), border = NA, axes = FALSE)

iamse_col("ink")
#> [1] "#0B2545"
```
