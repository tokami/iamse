# Graphical parameters of the iamse plots

Sets [`graphics::par()`](https://rdrr.io/r/graphics/par.html) to the
style of the package plots: horizontal axis labels, short ticks, axis
lines in the navy of the logo, and narrow margins. Returns the previous
settings, so that `op <- iamse_par(); ...; par(op)` restores them.

## Usage

``` r
iamse_par(...)
```

## Arguments

- ...:

  Further arguments to
  [`graphics::par()`](https://rdrr.io/r/graphics/par.html), e.g.
  `mfrow`.

## Value

The previous graphical parameters, invisibly.

## Examples

``` r
op <- iamse_par(mfrow = c(1, 2))
plot(1:10, col = iamse_cols(1), pch = 16)
plot(10:1, col = iamse_cols(2)[2], pch = 16)

par(op)
```
