# Example stocks

Six example stocks, for use with
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md):
`dat <- check_dat(stocklist$cod)`. Three real species at the extremes of
the fast-slow continuum, parameterised from FishBase with
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md),
and three generic stocks that differ only in their life history
(Wiedenmann et al. 2017). The script that builds them is
`data-raw/stocklist.R` in the source of the package.

## Usage

``` r
data(stocklist)
```

## Format

A named list of six stocks, each a list of inputs of
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md):

- `anchovy`:

  European anchovy, *Engraulis encrasicolus*: fast growth, a maximum age
  of 5 years and a high natural mortality.

- `cod`:

  Atlantic cod, *Gadus morhua*: an intermediate life history. Used in
  the examples, vignettes and tests.

- `roughy`:

  Orange roughy, *Hoplostethus atlanticus*: very slow growth, late
  maturity, a maximum age above 100 years and a very low natural
  mortality.

- `short`, `medium`, `long`:

  The short-, medium- and long-lived stocks of Wiedenmann et al. (2017,
  Table 3B).

## Details

The FishBase stocks hold what
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
returned (the attribute `"sources"` lists the source of each value): von
Bertalanffy growth (`Linf`, `K`, `t0`), the length-weight relationship
(`lwa`, `lwb`, weight in g), the lengths at maturity (`Lm50`, `Lm95`),
the maximum age (`amax`), the natural mortality of the adults (`M`) and
the selectivity of the fishery, assumed equal to maturity (`Ls50`,
`Ls95`). They are medians over the studies in FishBase, pooled over
stocks and regions, not the parameters of a particular assessed stock.
Except for the growth of orange roughy: FishBase has a single growth
study (Linf 70 cm, K 0.023), so `Linf`, `K`, `t0`, `lwa` and `lwb`
(standard length) are the New Zealand estimates of the 2006 East Chatham
Rise assessment, both sexes (Ministry of Fisheries 2008, Table 1): 37.78
cm, 0.059 per year, -0.491 years, 0.08 and 2.75. Its natural mortality
(`M = 0.045`) and steepness (`h = 0.75`) are from the same table.

The generic stocks have an asymptotic length of 90 cm (`t0 = 0`), a
length-weight relationship of \\0.003 L^3\\ g and a natural mortality
`M` of 0.4, 0.2 and 0.1, the same at all ages (`Msel = 1`). The other
parameters follow from `M`: growth rate \\K = M / 1.5\\, age at 50%
maturity \\1.4 / M\\ (1.75, 3.5 and 7 years), maximum age 7, 12 and 20
years (plus group). Maturity `mat` and the fishery selectivity `sel` are
given at age, logistic with slope 1 and the same age at 50%. Unlike in
Wiedenmann et al. (2017), fish recruit at age 0 (they used ages 1, 2 and
5), so biomass levels per recruit differ; the Fmsy of iamse are close to
theirs (Table 3C).

Steepness (except for orange roughy), unfished recruitment, the CV of
length at age, the fishing history and the observations are the defaults
of
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md);
Wiedenmann et al. (2017) used steepness 0.6 and 0.85.

## References

Wiedenmann, J., Wilberg, M., Sylvia, A., Miller, T. (2017). An
evaluation of acceptable biological catch (ABC) harvest control rules
designed to limit overfishing. Canadian Journal of Fisheries and Aquatic
Sciences 74, 1028-1040.
[doi:10.1139/cjfas-2016-0381](https://doi.org/10.1139/cjfas-2016-0381)

Froese, R., Pauly, D. (eds.) FishBase. www.fishbase.org.

Ministry of Fisheries (2008). Orange roughy (ORH). In: Report from the
Fishery Assessment Plenary, May 2008: stock assessments and yield
estimates. Ministry of Fisheries, Wellington, New Zealand.

## See also

[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md),
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)

## Examples

``` r
names(stocklist)
#> [1] "anchovy" "cod"     "roughy"  "short"   "medium"  "long"   
attr(stocklist$cod, "sources")
#>    parameter        value                        source
#> 1       Linf 110.00000000  median of 103 growth studies
#> 2          K   0.16300000  median of 103 growth studies
#> 3         t0  -0.32500000   median of 34 growth studies
#> 4        lwa   0.00676083             FishBase estimate
#> 5        lwb   3.07999992             FishBase estimate
#> 6       Lm50  70.62999725 median of 46 maturity studies
#> 7       Lm95  77.69299698          assumption: 1.1 Lm50
#> 8       amax  25.00000000             FishBase max. age
#> 9          M   0.25679963  Then et al. (2015), max. age
#> 10      Ls50  70.62999725            assumption: = Lm50
#> 11      Ls95  77.69299698            assumption: = Lm95
dat <- check_dat(stocklist$cod, verbose = FALSE)
```
