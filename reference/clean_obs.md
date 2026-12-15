# Observations as an empirical rule uses them

What the empirical rules
([`def_hcr_conscat()`](https://tokami.github.io/iamse/reference/def_hcr_conscat.md),
[`def_hcr_index()`](https://tokami.github.io/iamse/reference/def_hcr_index.md))
used
[`spict::check.inp()`](https://rdrr.io/pkg/spict/man/check.inp.html)
for: catch and index observations that are missing, zero or negative are
dropped (with their times), and the catch interval `dtc` is set if
missing (the smallest interval between catch observations, 1 with a
single observation).

## Usage

``` r
clean_obs(obs)
```

## Arguments

- obs:

  Observations, see
  [`init_pop()`](https://tokami.github.io/iamse/reference/init_pop.md).

## Value

`obs` with `obsC`, `timeC`, `dtc`, `obsI`, `timeI` cleaned.
