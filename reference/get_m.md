# Maximum natural mortality from Gislason's equation

`get_m()` returns the maximum over the length classes of the natural
mortality at length of Gislason et al. (2010), \\\log M = a - b \log L +
c \log L\_\infty + \log K\\, with the lengths below 10 cm set to 10 cm.

## Usage

``` r
get_m(Linf, K, mids, a = 0.55, b = 1.61, c = 1.44)
```

## Arguments

- Linf:

  Linf of vBGF (cm)

- K:

  K of vBGF

- mids:

  midlengths (cm)

- a, b, c:

  Coefficients of the equation. Defaults: 0.55, 1.61, 1.44 (Gislason et
  al. 2010).

## Value

The maximum natural mortality, one value per element of `a`, `b`, `c`.
