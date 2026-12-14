# Log-scale standard deviation of a log-normal distribution

The standard deviation on the log scale, \\\sqrt{\log(1 +
sd^2/\mu^2)}\\, of a log-normal distribution with mean `mu` and standard
deviation `sd` on the natural scale.

## Usage

``` r
sd_conv(mu, sd)
```

## Arguments

- mu:

  Mean on the natural scale.

- sd:

  Standard deviation on the natural scale.

## Value

The standard deviation on the log scale.

## See also

[`mu_conv()`](https://tokami.github.io/iamse/reference/mu_conv.md)

## Examples

``` r
sdl <- sd_conv(1, 0.3)
mul <- mu_conv(1, 0.3)
c(mean = exp(mul + sdl^2 / 2), sd = sqrt((exp(sdl^2) - 1) * exp(2 * mul + sdl^2)))
#> mean   sd 
#>  1.0  0.3 
```
