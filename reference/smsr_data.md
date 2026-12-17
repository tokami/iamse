# Input of smsR from the observations of the operating model

Builds the input list of
[`smsR::get_TMB_parameters()`](https://rdrr.io/pkg/smsR/man/get_TMB_parameters.html)
from the observations of the operating model: annual catch numbers at
age (`obsCA`), the survey indices at age (`obsIA`), and the weights,
maturity and natural mortality at age (`WAAc`, `WAAs`, `propMature`,
`obsMAA`). With the seasonal catch at age of the operating model
(`obs$obsCAS`, catches observed per season) and `seasonal = TRUE`, the
model has the seasons of the operating model, with the seasonal weights,
maturity and M (`WAAcS`, `WAAsS`, `propMatureS`, `obsMAAS`); otherwise
it is annual (`nseason = 1`).

## Usage

``` r
smsr_data(obs, conf = list(), seasonal = TRUE)
```

## Arguments

- obs:

  observations of the operating model

- conf:

  named list of arguments of
  [`smsR::get_TMB_parameters()`](https://rdrr.io/pkg/smsR/man/get_TMB_parameters.html)
  that replace the defaults

- seasonal:

  logical; use the seasonal observations if there are any

## Value

The input list of smsR (`df.tmb`).

## Details

The years are those of the catch at age. Survey observations outside
them (a survey of the current year before the assessment) are dropped,
and so are zero or missing values. The timing of a survey is its time of
the year (`attr(obsIA[[k]], "time")[k]`), which gives its season and its
time within the season.

Ages: the operating model counts age from birth, smsR from the start of
the year, with the recruits entering in `recseason` (the main spawning
season of the operating model). In the seasons before `recseason`, a
fish of age `a` since birth is of age `a + 1` in smsR, so the catch and
the indices of those seasons move up one age (the plus group takes the
last two ages) and age 0 is empty.

Defaults (each can be overridden by an element of `conf`): the first age
with catch in every year is the youngest age with F (`Fminage`,
`CminageSeason`) and the first age with an index in every year the
youngest of a survey (`Qminage`), per season for the catch; F and
catchability are constant from the second-oldest age on (`Fmaxage`,
`Qlastage`); `Fbarage` spans the ages from `Fminage + 1` to `Fmaxage`;
one standard deviation for the catch and for each survey; recruitment as
deviations from a mean (`recmodel = 2`).
