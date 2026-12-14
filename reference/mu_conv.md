# Log-scale mean of a log-normal distribution

The mean on the log scale, \\\log(\mu) - \log(1 + sd^2/\mu^2)/2\\, of a
log-normal distribution with mean `mu` and standard deviation `sd` on
the natural scale.

## Usage

``` r
mu_conv(mu, sd)
```

## Arguments

- mu:

  Mean on the natural scale.

- sd:

  Standard deviation on the natural scale.

## Value

The mean on the log scale.

## See also

[`sd_conv()`](https://tokami.github.io/iamse/reference/sd_conv.md)
