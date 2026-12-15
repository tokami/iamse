# Parameterise a stock from FishBase

`fishbase_stock()` looks up a species in FishBase with the package
rfishbase and returns the life-history inputs of an iamse stock: growth,
length-weight relationship, maturity, maximum age, natural mortality
and, with several seasons, the spawning season. Parameters that FishBase
does not have are derived from empirical relationships, and the fishery
selectivity, which FishBase cannot know, is assumed to equal maturity.
Pass the result to
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md).

rfishbase is not installed with iamse; install it with
`install.packages("rfishbase")`.

## Usage

``` r
fishbase_stock(
  species,
  ns = 1,
  ny = 35,
  Ls50 = NULL,
  Ls95 = NULL,
  ...,
  verbose = TRUE
)
```

## Arguments

- species:

  Scientific name of the species, e.g. `"Gadus morhua"`.

- ns:

  Number of seasons per year. Default `1`.

- ny:

  Number of historical years. Default `35`.

- Ls50, Ls95:

  Lengths at 50% and 95% selectivity of the fishery. Default: the
  maturity parameters.

- ...:

  Further elements of the stock, e.g. `h`, `R0`, `CVlen`, or values that
  replace the FishBase ones (`Linf = 110`). Parameters that are derived
  from others (`t0`, `Lm50`, `amax`, `M`) use the given ones.

- verbose:

  Logical; print the parameters and their sources. Default `TRUE`.

## Value

A list of inputs for
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md),
with an attribute `"sources"`: a data frame with the value and the
source of each parameter.

## Details

Each value comes from the first available source:

- `Linf`, `K`:

  Median over the growth studies in FishBase (`popgrowth`; total length
  if available), on the log scale; otherwise the FishBase estimate of
  `K` and `Linf` from its asymptotic weight `Winf` and the length-weight
  relationship; otherwise `Linf` from the maximum length (Froese and
  Binohlan 2000).

- `t0`:

  Median over the growth studies; otherwise Pauly's (1979) relationship
  \\\log\_{10}(-t_0) = -0.3922 - 0.2752 \log\_{10} L\_\infty - 1.038
  \log\_{10} K\\.

- `lwa`, `lwb`:

  The FishBase (Bayesian) estimate of the length-weight relationship
  (cm, g); otherwise the median over the length-weight studies.

- `Lm50`, `Lm95`:

  `Lm50`: median length at first maturity over the maturity studies
  (females and unsexed preferred), otherwise from the growth studies,
  otherwise Froese and Binohlan (2000), \\\log\_{10} L_m = 0.8979
  \log\_{10} L\_\infty - 0.0782\\. `Lm95 = 1.1 Lm50` (assumption).

- `amax`:

  The maximum age of FishBase, rounded up: the observed longevity in the
  wild, otherwise the median maximum age of the growth studies,
  otherwise the (modelled) estimate; a message reports sources that
  differ by a factor of 2 or more. Without any, the age at 95% of
  `Linf`, \\t_0 + 3 / K\\.

- `M`:

  Then et al. (2015) from the maximum age, \\M = 4.899
  t\_{max}^{-0.916}\\, or, if the maximum age was not in FishBase, from
  growth, \\M = 4.118 K^{0.73} L\_\infty^{-0.33}\\. In iamse a single
  `M` is the average natural mortality of the adults (see
  [`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md)).

- `spawning`:

  With `ns > 1`, the proportion of the spawning months in each season
  over the spawning records of FishBase; otherwise all in the first
  season.

- `Ls50`, `Ls95`:

  Equal to `Lm50`, `Lm95` (assumption), unless given.

Lengths are total lengths in cm as far as FishBase reports them so. The
stock-recruitment relationship, steepness, unfished recruitment, the CV
of length at age and the fishing history are the defaults of
[`check_dat()`](https://tokami.github.io/iamse/reference/check_dat.md);
give them in `...` to change them. Medians over studies pool stocks and
regions: for a particular stock, replace them with local estimates.

## References

Froese, R., Binohlan, C. (2000). Empirical relationships to estimate
asymptotic length, length at first maturity and length at maximum yield
per recruit in fishes. Journal of Fish Biology 56, 758-773.

Pauly, D. (1979). Gill size and temperature as governing factors in fish
growth: a generalization of von Bertalanffy's growth formula. Berichte
des Instituts fur Meereskunde an der Universitat Kiel 63.

Then, A.Y., Hoenig, J.M., Hall, N.G., Hewitt, D.A. (2015). Evaluating
the predictive performance of empirical estimators of natural mortality
rate using information on over 200 fish species. ICES Journal of Marine
Science 72, 82-92.

## Examples

``` r
if (FALSE) { # \dontrun{
## requires rfishbase and access to the FishBase data
cod <- fishbase_stock("Gadus morhua", ns = 4, Ls50 = 40, Ls95 = 50)
attr(cod, "sources")
dat <- check_dat(cod)
plot_iamse_lh(dat)
} # }
```
