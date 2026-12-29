# The noise of one survey or catch season

`set$noise$time$ImvA` and `set$noise$rep$ImvA` (noise of the survey
indices at age) and `set$noise$time$CmvA` (noise of the catch at age)
are a vector `c(sd, rho, bias.cor)`, or a `list(sd, rho, bias.cor, cor)`
with one `sd` per age (0 to `amax`) or a matrix of them (years x ages:
row `y` for year `y`, the last row for later years) and optionally
`cor`, the correlation between the ages (see
[`gen_noise()`](https://tokami.github.io/iamse/reference/gen_noise.md));
or a list with one such element per survey (`ImvA`) or per season of the
catch at age per season (`CmvA`, only over time and with
`dat$catchSeasons == dat$ns`).

## Usage

``` r
noise_spec(v, i = 1, what = "ImvA")
```

## Arguments

- v:

  the noise setting

- i:

  the survey or season

- what:

  the noise, for the error message

## Value

A list with `sd` (one value, one per age or a matrix), `rho`, `bias.cor`
and `cor` (`NULL`: \\\rho^{\|i - j\|}\\).
