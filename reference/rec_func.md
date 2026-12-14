# Stock-recruitment function

`rec_func()` computes the recruitment produced by a spawning output
under one of several stock-recruitment functions.

## Usage

``` r
rec_func(
  h,
  SSBPR0,
  SSB,
  R0 = 1e+06,
  method = "bevholt",
  bp = 0,
  beta = 0,
  gamma = 0,
  alpha = 0
)
```

## Arguments

- h:

  Steepness (`"bevholt"`).

- SSBPR0:

  Unfished spawning output per recruit (`"bevholt"`).

- SSB:

  Spawning output (spawning biomass times fecundity).

- R0:

  Unfished recruitment (`"bevholt"`, `"average"`, `"hockey-stick"`).
  Default `1e6`.

- method:

  Stock-recruitment function:

  `"bevholt"`

  :   (default) Beverton-Holt parameterised by steepness, \\R = S /
      (\alpha + \beta S)\\ with \\\alpha = SSBPR_0 (1 - h)/(4h)\\,
      \\\beta = (5h - 1)/(4 h R_0)\\.

  `"bevholt2"`

  :   Beverton-Holt with given `alpha`, `beta`.

  `"ricker"`

  :   \\R = bp \\ S e^{-\beta S}\\.

  `"average"`

  :   constant recruitment `R0`.

  `"hockey-stick"`

  :   `R0` above the breakpoint `bp`, linear to 0 below.

  `"bent-hyperbola"`

  :   Watts-Bacon bent hyperbola with breakpoint `bp`, slope `beta` and
      curvature `gamma`.

- bp:

  Breakpoint (`"hockey-stick"`, `"bent-hyperbola"`) or productivity
  (`"ricker"`). Default `0`.

- beta:

  Density dependence (`"ricker"`, `"bevholt2"`) or slope
  (`"bent-hyperbola"`). Default `0`.

- gamma:

  Curvature near the breakpoint of the bent hyperbola; as `gamma` goes
  to 0 it becomes a hockey stick. Default `0`.

- alpha:

  Parameter of `"bevholt2"`. Default `0`.

## Value

The recruitment, the same length as `SSB`.

## Examples

``` r
ssb <- seq(0, 2e6, length.out = 5)
rec_func(h = 0.74, SSBPR0 = 2, SSB = ssb, R0 = 1e6)
#> [1]       0.0  791443.9  919254.7  971553.6 1000000.0
```
