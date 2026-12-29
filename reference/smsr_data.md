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
smsr_data(obs, conf = list(), seasonal = TRUE, plusgroup = NULL)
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

- plusgroup:

  age of smsR's plus group: the ages of the operating model from
  `plusgroup` on become one age (at least 2, at most the oldest age of
  the observations). `NULL` (default): the ages of the operating model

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

Plus group: with `plusgroup`, the catch and index numbers of the ages
from `plusgroup` on are summed (after the move up one age), and the
weights, maturity and M of the plus group are their averages weighted by
the catch numbers (of the season, or of the year in the annual model),
i.e. the catch weight of the plus group is exact, and the other
quantities are exact when the selectivity is flat over the ages of the
plus group; without catch, the plain average. An index of an age without
observation counts as zero in the sum, the plus group is missing only
when all its ages are.

Defaults (each can be overridden by an element of `conf`): the first age
with catch in every year is the youngest age with F (`Fminage`,
`CminageSeason`) and the first age with an index in every year the
youngest of a survey (`Qminage`), per season for the catch; F and
catchability are constant from the second-oldest age on (`Fmaxage`,
`Qlastage`); `Fbarage` spans the ages from `Fminage + 1` to `Fmaxage`;
one standard deviation for the catch and for each survey; recruitment as
deviations from a mean (`recmodel = 2`). An element `NULL` in `conf`
removes the default, so that smsR's own default applies (e.g.
`Qlastage = NULL`).

Data lag: with `conf$endFseason` (smsR: the last season with fishing in
the last year) before the last season, the catch of the later seasons of
the last year is dropped and marked as not fished (`nocatch`), as in an
assessment that takes place before the end of the year (e.g. North Sea
sprat, whose year starts in July).
