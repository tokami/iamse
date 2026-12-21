# Simulate a trawl survey

`sample_survey()` simulates the hauls of a survey in one year from the
expected numbers at length (`obsIL`): the gear's selectivity at length,
a year effect of catchability (log-normal, `sdYear`), a patchy local
density (log-normal between hauls, `sdHaul`, and hauls outside the
distribution, `1 - pPres`), size segregation (every haul tilts the
length composition, `sdSeg`, around `Lseg` over `wseg` cm, unbiased at
every length) and Poisson catches. Fish of `Lall` cm and more are all
measured, of the smaller ones at most `nsub` per haul (a random
subsample), raised to the haul's catch. All effects have mean 1, so the
expected catch per haul at length is `qh` times the expected numbers
times the gear selectivity.

## Usage

``` r
sample_survey(x, mids, spec, seed)
```

## Arguments

- x:

  Expected numbers at length (one row of `obsIL`).

- mids:

  Length classes.

- spec:

  Survey specification, see
  [`check_set()`](https://tokami.github.io/iamse/reference/check_set.md).

- seed:

  Seed.

## Value

A list with `cpue` (raised mean catch per haul at length, divided by
`qh`, i.e. an index on the scale of `x`) and `measured` (the number of
fish measured per length class).
