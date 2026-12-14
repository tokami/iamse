# Natural mortality at age from Gislason's equation

`get_msel()` computes the natural mortality at length of Gislason et al.
(2010), \\\log M = a - b \log L + c \log L\_\infty + \log K\\, and
converts it to natural mortality per age-season group with the
probability of length at age.
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)
uses it unscaled and scales it to an adult mean of 1 itself.

## Usage

``` r
get_msel(
  Linf,
  K,
  mids,
  plba,
  a = 0.55,
  b = 1.61,
  c = 1.44,
  scale = TRUE,
  lunit = "cm",
  useBelow10 = FALSE
)
```

## Arguments

- Linf:

  Linf of vBGF

- K:

  K of vBGF

- mids:

  midlengths

- plba:

  probability of being in mids given age

- a, b, c:

  Coefficients of the equation. Defaults: 0.55, 1.61, 1.44 (Gislason et
  al. 2010).

- scale:

  Logical; scale to a maximum of 1. Default `TRUE`.

- lunit:

  Unit of `Linf` and `mids`, `"cm"` (default) or `"mm"`; the equation
  uses cm.

- useBelow10:

  Logical; use the equation also for lengths below 10 cm instead of the
  mortality at 10 cm. Default `FALSE`.

## Value

A list with one vector per age-season group for each element of `a`,
`b`, `c`.
