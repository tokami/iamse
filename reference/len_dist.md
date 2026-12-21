# Length distribution of the age-season groups

`len_dist()` sets up the length distribution of every age-season group
(stacked over the growth-type groups, see
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md));
`len_dist_plba()` gives the probability of the length classes,
optionally at an offset of age (e.g. the time of a survey within the
time step), and `len_dist_moment()` the mean of \\L^b\\.

## Usage

``` r
len_dist(
  age,
  Linf,
  K,
  t0,
  cv,
  ngtg = 1,
  nodes = "midpoint",
  spawnSD = 0,
  mids = NULL,
  binwidth = 1,
  nb = 9
)

len_dist_plba(ld, off = 0)

len_dist_moment(ld, b, off = 0, lmin = 0)
```

## Arguments

- age:

  Age of the age-season groups of one growth-type group, in age-season
  order (the middle of each time step).

- Linf, K, t0:

  Von Bertalanffy growth.

- cv:

  Coefficient of variation of length at age (`dat$CVlen`).

- ngtg:

  Number of growth-type groups.

- nodes:

  `"midpoint"`, `"slice"` or `"smooth"` (`dat$gtgNodes`).

- spawnSD:

  Standard deviation of the birth date within a cohort, in years
  (`dat$spawnSD`).

- mids:

  Midpoints of the length classes.

- binwidth:

  Width of the length classes.

- nb:

  Number of quadrature nodes of the birth date. Default 9.

- ld:

  The result of `len_dist()`.

- off:

  Offset of age, in years (default 0: the middle of the time step).

- b:

  Exponent.

- lmin:

  Lengths below `lmin` count as `lmin` (default 0).

## Value

`len_dist()`: a list describing the distribution; `len_dist_plba()`: a
matrix, one row per age-season group (stacked over the growth-type
groups) and one column per length class, rows summing to 1;
`len_dist_moment()`: the mean of \\L^b\\ per age-season group.
