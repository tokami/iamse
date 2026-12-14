# Stock parameters from FishBase tables

The computations of
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)
on the tables it loads, so that they can be tested without FishBase.

## Usage

``` r
fb_params(
  tabs,
  name,
  ns = 1,
  ny = 35,
  Ls50 = NULL,
  Ls95 = NULL,
  extra = list()
)
```

## Arguments

- tabs:

  named list of data frames (`popgrowth`, `length_weight`, `maturity`,
  `estimate`, `species`, `spawning`; missing ones `NULL`).

- name:

  scientific name.

- ns, ny, Ls50, Ls95:

  see
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md).

- extra:

  list of user values (the `...` of
  [`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md)).

## Value

see
[`fishbase_stock()`](https://tokami.github.io/iamse/reference/fishbase_stock.md).
