# Sums and means at age

`sum_at_age()` sums a quantity of the age-season groups (stacked over
growth-type groups, see
[`age_naas()`](https://tokami.github.io/iamse/reference/age_naas.md)) by
age, `mean_at_age()` averages it; a matrix with one row per age-season
group is summed over its columns too. They replace `by(x, as2a, sum)`
and `by(x, as2a, mean)`, which were most of the time of
[`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md) and
[`advance_pop()`](https://tokami.github.io/iamse/reference/advance_pop.md).

## Usage

``` r
sum_at_age(x, as2a)

season_at_age(x, as2a)

at_seasons(x, ns, asmax, spawning)

mean_at_age(x, as2a)
```

## Arguments

- x:

  numeric vector or matrix, one element (row) per element of `as2a`.

- as2a:

  age of each age-season group (`dat$as2a`), `1:amax`.

## Value

numeric vector, one value per age.
