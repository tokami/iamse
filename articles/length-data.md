# Length data: iamse and an individual-based model

``` r

library(iamse)
```

## Question

Length data are the cheapest data of many fisheries, and many assessment
methods use them. An operating model that generates them has to get the
length composition of the catch right, and in particular one effect of
fishing on it: fish of the same age differ in growth, and
length-selective fishing takes the fast growers first. The survivors of
a cohort are then smaller than its average growth curve, and the older
the fish, the larger the difference (*Lee’s phenomenon*). Length-based
estimates of growth, mortality and spawning potential are biased if they
ignore it.

**iamse** describes the lengths within an age-season group by a normal
distribution around the growth curve (`dat$CVlen`). That gives the right
spread of length at age, but no memory: after every time step the
survivors of a group have the length distribution of the whole group
again, so fishing cannot remove the fast growers. With **growth-type
groups** (`dat$ngtg`, Hordyk et al. 2016) the recruits are split into
groups that differ in \\L\_\infty\\; every group keeps its own length at
age, selectivity, maturity, weight and natural mortality for life.

Here the length data of both are compared with an individual-based model
(IBM), in which every fish has its own \\L\_\infty\\: `virtualPop()` of
the package [fishdynr](https://github.com/marchtaylor/fishdynr). The IBM
results are precomputed (`data-raw/ibm_lfd.R`), because fishdynr is not
on CRAN and the simulations take about a minute.

``` r

ibm <- readRDS("ibm_lfd.rds")
st <- ibm$stock
str(st[c("Linf", "K", "t0", "ns", "amax")])
## List of 5
##  $ Linf: num 80
##  $ K   : num 0.5
##  $ t0  : num 0
##  $ ns  : num 12
##  $ amax: num 8
```

The stock grows after von Bertalanffy with \\L\_\infty = 80\\ cm and \\K
= 0.5\\; individuals differ only in \\L\_\infty\\, with the same CV as
the CV of length at age in iamse. Natural mortality is the same at all
lengths, recruitment is constant and once a year, the time step is a
month, and fishing (constant F) selects by length with a logistic curve.
Two scenarios:

| scenario                |   CV |   M |   F | L50 / Linf |
|:------------------------|-----:|----:|----:|-----------:|
| Moderate size selection | 0.10 | 0.7 | 0.7 |       0.35 |
| Strong size selection   | 0.15 | 0.4 | 1.5 |       0.60 |

## The same stock in iamse

The selectivity of fishdynr is parameterised by the lengths at 50% and
the width between 25% and 75%, that of iamse by the lengths at 50% and
95%.

``` r

l95 <- function(L50, w) L50 + log(19) * w / (2 * log(3))

om <- function(sc, ngtg = 1, ny = 30){
    dat <- list(ny = ny, ns = st$ns, amax = st$amax, ngtg = ngtg,
                Linf = st$Linf, K = st$K, t0 = st$t0, CVlen = sc$CV,
                binwidth = st$binwidth, lwa = st$lwa, lwb = st$lwb,
                Lm50 = st$Lmat, Lm95 = l95(st$Lmat, st$wmat),
                Ls50 = sc$L50, Ls95 = l95(sc$L50, sc$wqs),
                M = sc$M, Msel = rep(1, st$amax + 1),     ## the same M at all lengths
                FM = matrix(sc$FF / st$ns, ny, st$ns),
                SR = "average", R0 = 1e6,
                spawning = c(1, rep(0, st$ns - 1)))
    check_dat(dat, verbose = FALSE)
}
```

The catch length composition is the catch at length of the last
historical year (`obs$obsCL`, without observation noise). The length at
age follows a cohort through its life: the catch and the survivors of
each age-season group (and growth-type group).

``` r

catch_lf <- function(dat){
    pop <- init_pop(dat, check_set(), verbose = FALSE)
    lf <- pop$obs$obsCL[dat$ny, ]
    x <- numeric(length(ibm$mids))
    i <- match(as.numeric(names(lf)), ibm$mids)
    x[i[!is.na(i)]] <- lf[!is.na(i)]
    x / sum(x)
}
length_at_age <- function(dat, FF){
    ng <- length(dat$as2a) / dat$asmax
    M <- dat$M[1, dat$as2s] * dat$Msel[[1]]
    Fs <- FF / dat$ns * dat$sel[[1]]
    Z <- M + Fs
    grp <- rep(seq_len(ng), each = dat$asmax)
    ## survivors of a recruit of each group, and its catch
    N <- ave(Z, grp, FUN = function(z) exp(-(cumsum(z) - z))) / ng
    C <- N * Fs / Z * (1 - exp(-Z))
    age <- dat$as2a - 1
    list(catch = tapply(C * dat$LA, age, sum) / tapply(C, age, sum),
         pop = tapply(N * dat$LA, age, sum) / tapply(N, age, sum))
}
overlap <- function(p, q) 1 - sum(abs(p - q)) / 2
```

## Results

``` r

res <- lapply(ibm$scenarios, function(sc){
    d1 <- om(sc)
    d15 <- om(sc, ngtg = 15)
    list(sc = sc,
         lf = cbind(IBM = sc$lf / sum(sc$lf), iamse = catch_lf(d1),
                    "iamse, 15 GTG" = catch_lf(d15)),
         laa1 = length_at_age(d1, sc$FF), laa15 = length_at_age(d15, sc$FF))
})
## Warning in catch_lf(d1): NAs introduced by coercion
## Warning in catch_lf(d15): NAs introduced by coercion
## Warning in catch_lf(d1): NAs introduced by coercion
## Warning in catch_lf(d15): NAs introduced by coercion
```

The overlap of the catch length compositions with the IBM (1 =
identical):

``` r

t(sapply(res, function(r) round(c(
    iamse = overlap(r$lf[, "IBM"], r$lf[, "iamse"]),
    "iamse, 15 GTG" = overlap(r$lf[, "IBM"], r$lf[, "iamse, 15 GTG"])), 3)))
##      iamse iamse, 15 GTG
## base 0.962         0.990
## lee  0.836         0.975
```

``` r

cols <- c(IBM = iamse_col("ink"), iamse = iamse_cols()[1],
          "iamse, 15 GTG" = iamse_cols()[3])
op <- iamse_par(mfrow = c(2, 2))
for(r in res){
    lf <- r$lf; sc <- r$sc
    keep <- ibm$mids <= 1.3 * st$Linf
    plot(ibm$mids[keep], lf[keep, "IBM"], type = "h", lwd = 3,
         col = adjustcolor(cols["IBM"], 0.35), ylim = c(0, max(lf) * 1.05),
         xlab = "Length (cm)", ylab = "Proportion of the catch")
    for(m in c("iamse", "iamse, 15 GTG"))
        lines(ibm$mids[keep], lf[keep, m], col = cols[m], lwd = 2)
    abline(v = sc$L50, lty = 3, col = iamse_col("muted"))
    if(sc$label == res[[1]]$sc$label)
        legend("topright", bty = "n", lwd = c(3, 2, 2), legend = names(cols),
               col = c(adjustcolor(cols["IBM"], 0.35), cols[-1]))
    mtext(paste0(sc$label, ": catch at length"), adj = 0, font = 2, cex = 0.9)

    ## length at age relative to the growth curve (Lee's phenomenon)
    ages <- 0:st$amax
    vb <- st$Linf * (1 - exp(-st$K * (ages + 0.5 - st$t0)))
    ## ages 1+ (the recruits of age 0 are caught only at the end of the year)
    ok <- sc$n.age >= 30 & ages >= 1
    rel <- 100 * (cbind(IBM = sc$L.age, iamse = r$laa1$catch,
                        "iamse, 15 GTG" = r$laa15$catch,
                        survivors = r$laa15$pop) / vb - 1)
    matplot(ages[ok] + 0.5, rel[ok, ], type = "l", lty = c(1, 1, 1, 3), lwd = 2,
            col = cols[c("IBM", "iamse", "iamse, 15 GTG", "iamse, 15 GTG")],
            xlab = "Age (years)", ylab = "Mean length vs growth curve (%)")
    points(ages[ok] + 0.5, rel[ok, "IBM"], pch = 16, col = cols["IBM"])
    abline(h = 0, col = iamse_col("muted"))
    if(sc$label == res[[2]]$sc$label)
        legend("topright", bty = "n", lty = c(1, 1, 1, 3), lwd = 2,
               pch = c(16, NA, NA, NA), col = cols[c(1:3, 3)],
               legend = c("IBM, catch", "iamse, catch", "iamse, 15 GTG, catch",
                          "iamse, 15 GTG, survivors"))
    mtext("Length at age", adj = 0, font = 2, cex = 0.9)
}
```

![](length-data_files/figure-html/plots-1.png)

``` r

par(op)
```

- Without growth-type groups, the length composition of the catch is too
  wide and has too many small fish: within an age that is only partly
  selected, iamse catches the fish of all lengths in proportion to their
  selectivity at age, but the length distribution of the catch is the
  population’s. The mean length of the caught fish at age is the growth
  curve.
- With growth-type groups the catch comes from the groups’ own lengths,
  and the length composition is close to the IBM’s. The survivors of the
  selected ages are smaller than the growth curve, as in the IBM, and
  more so with strong size selection.

The fast growers are fished out in the IBM too: the mean \\L\_\infty\\
of the caught fish falls with age.

|      | age 0 | age 1 | age 2 | age 3 | age 4 | age 5 | age 6 | age 7 | age 8 |
|:-----|------:|------:|------:|------:|------:|------:|------:|------:|------:|
| base |  83.6 |  80.2 |  79.8 |  79.7 |  80.2 |  80.0 |  82.9 |  82.2 |  79.1 |
| lee  |  94.4 |  87.9 |  80.1 |  75.1 |  71.8 |  70.3 |  66.4 |  72.2 |  75.2 |

## Using growth-type groups

`dat$ngtg` sets the number of groups (default 1, no groups). The groups
are equally likely: they are the quantiles of the normal distribution of
\\L\_\infty\\ with CV `dat$CVlen`, and the length spread within a group
makes up the rest of the variance, so that the CV of length at age stays
`dat$CVlen`. All processes derived from length are evaluated per group;
all vectors at age are stacked over the groups (`dat$Linfgtg` holds the
\\L\_\infty\\ of the groups). The reference points include the effect:

``` r

sc <- ibm$scenarios$lee
set <- check_set()
set$refN <- 1
set$refYears <- 300
refs <- sapply(c(1, 15), function(n)
    unlist(est_ref_levels(om(sc, ngtg = n), set)$ref[1, c("Fmsy", "MSY", "Bmsy", "B0")]))
colnames(refs) <- c("no GTG", "15 GTG")
signif(refs, 3)
##        no GTG   15 GTG
## Fmsy 1.26e+00 9.37e-01
## MSY  7.29e+08 6.41e+08
## Bmsy 9.71e+08 1.12e+09
## B0   4.35e+09 4.35e+09
```

The unfished biomass is the same, but fishing removes the fast growers,
and the yield at a given F is lower. The cost is about `ngtg` times that
of a single group.

## Sampled length data

The length compositions above are the expected numbers. Real length data
are samples of fish; `set$sampling` draws `n` fish per year from the
composition (multinomial, or Dirichlet-multinomial with the precision
`theta`):

``` r

dat <- om(sc, ngtg = 15)
set <- check_set()
set$sampling <- list(CL = list(n = 200, theta = 50))
pop <- init_pop(dat, set, verbose = FALSE)
lf <- pop$obs$obsCL[dat$ny, ]
op <- iamse_par()
plot(dat$mids, lf, type = "h", lwd = 2, col = iamse_cols()[3],
     xlim = c(0, 1.3 * st$Linf), xlab = "Length (cm)", ylab = "Fish sampled")
lines(dat$mids, 200 * res$lee$lf[match(dat$mids, ibm$mids), "iamse, 15 GTG"],
      col = iamse_col("ink"), lwd = 2)
```

![](length-data_files/figure-html/sampling-1.png)

``` r

par(op)
```

The sample of the year (bars) and the expected composition (line), here
200 fish with overdispersion (`theta = 50`, an effective sample size of
about 40).

## Reference

Hordyk, A.R., Ono, K., Prince, J.D., Walters, C.J. (2016). A simple
length-structured model based on life history ratios and incorporating
size-dependent selectivity: application to spawning potential ratios for
data-poor stocks. Canadian Journal of Fisheries and Aquatic Sciences 73,
1787-1799.
