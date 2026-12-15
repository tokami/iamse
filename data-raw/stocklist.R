## Builds data/stocklist.rda: example stocks of iamse
##
## Run from the package root (iamse/) with
##   Rscript data-raw/stocklist.R
## It needs rfishbase and access to the FishBase data (a few minutes).
##
## Three real species at the extremes of the fast-slow continuum, from
## fishbase_stock(), and three generic stocks of Wiedenmann et al. (2017,
## Table 3B). See ?stocklist.

devtools::load_all(quiet = TRUE)

## real species -----------------------------------------------------------
## The FishBase values are kept; documented exceptions are given here.
anchovy <- fishbase_stock("Engraulis encrasicolus")
cod <- fishbase_stock("Gadus morhua")
## Orange roughy: FishBase has a single growth study (Linf 70 cm, K 0.023),
## far from the New Zealand estimates. Growth and length-weight (standard
## length, cm; g) of the 2006 East Chatham Rise assessment, both sexes:
## Ministry of Fisheries (2008), Orange roughy (ORH), Table 1 (Hicks 2006).
## Natural mortality and steepness of the same table.
roughy <- fishbase_stock("Hoplostethus atlanticus", Linf = 37.78, K = 0.059,
                         t0 = -0.491, lwa = 0.0800, lwb = 2.75,
                         M = 0.045, h = 0.75)

## Selectivity of the fishery: fishbase_stock() sets it equal to maturity.
## Here it is a fraction of the length at 50% maturity that reflects the
## fishery (assumptions, not estimates): cod is caught by trawls well before
## maturity, anchovy by purse seines from age 1, partly immature, and orange
## roughy by trawls on spawning aggregations, mostly as adults. The length at
## 95% selectivity is 1.1 times that at 50%, as for maturity.
set_sel <- function(stock, frac){
    stock$Ls50 <- round(frac * stock$Lm50, 1)
    stock$Ls95 <- round(1.1 * stock$Ls50, 1)
    src <- attr(stock, "sources")
    if(!is.null(src)){
        i <- match(c("Ls50", "Ls95"), src$parameter)
        src$value[i] <- c(stock$Ls50, stock$Ls95)
        src$source[i] <- c(paste0("assumption: ", frac, " Lm50"),
                           "assumption: 1.1 Ls50")
        attr(stock, "sources") <- src
    }
    stock
}
anchovy <- set_sel(anchovy, 0.85)
cod <- set_sel(cod, 0.55)
roughy <- set_sel(roughy, 0.95)

## generic stocks (Wiedenmann et al. 2017, Table 3B) ------------------------
## Linf = 90 cm, t0 = 0, W = 3e-6 L^3 kg (here in g: 0.003); M constant at
## age; k = M / 1.5; age at 50% maturity 1.4 / M; maturity and fishery
## selectivity logistic in age with slope 1 and the same age at 50%.
wiedenmann <- function(M, amax, a50){
    ages <- 0:amax
    logis <- 1 / (1 + exp(-(ages - a50)))
    list(Linf = 90, K = M / 1.5, t0 = 0, lwa = 0.003, lwb = 3,
         amax = amax, M = M, Msel = rep(1, amax + 1),
         mat = logis, sel = logis)
}
short <- wiedenmann(M = 0.4, amax = 7, a50 = 1.75)
medium <- wiedenmann(M = 0.2, amax = 12, a50 = 3.5)
long <- wiedenmann(M = 0.1, amax = 20, a50 = 7)

## fishing histories of the real species --------------------------------------
## Each real species has its own history: annual F relative to its
## deterministic Fmsy, a monotone spline through knots in relative time (0:
## first year, 1: last year), stored as an annual vector `FM` of length
## `ny`. The generic stocks keep the default of check_dat(), so that they
## differ only in their life history.
##  - anchovy, 15 years: a developing fishery overshoots Fmsy, is cut back,
##    and the stock recovers above Bmsy in the last years;
##  - cod, 35 years: a one-way trip, F rises steadily far above Fmsy and the
##    stock declines below Bmsy;
##  - roughy, 55 years: an unfished stock, F rises fast, stays high, then is
##    cut to below Fmsy; the stock declines and starts to rebuild.
fhist <- list(
    anchovy = list(ny = 15, t = c(0, 0.35, 0.55, 0.75, 1),
                   f = c(0.3, 1.6, 1.6, 0.7, 0.6)),
    cod = list(ny = 35, t = c(0, 0.4, 1), f = c(0.2, 1.2, 2.5)),
    roughy = list(ny = 55, t = c(0, 0.15, 0.55, 0.8, 1),
                  f = c(0, 3, 3, 1, 0.8)))
add_fhist <- function(stock, h){
    stock$ny <- h$ny
    stock$FM <- NULL
    d <- check_dat(stock, verbose = FALSE)
    d <- suppressWarnings(est_ref_levels(d, stochastic = FALSE))
    frel <- stats::splinefun(h$t, h$f, method = "monoH.FC")(
        seq(0, 1, length.out = h$ny))
    stock$FM <- signif(frel * d$ref$Fmsy[1], 4)
    stock
}
anchovy <- add_fhist(anchovy, fhist$anchovy)
cod <- add_fhist(cod, fhist$cod)
roughy <- add_fhist(roughy, fhist$roughy)

stocklist <- list(anchovy = anchovy, cod = cod, roughy = roughy,
                  short = short, medium = medium, long = long)

## all are valid stocks
for(nm in names(stocklist)) invisible(check_dat(stocklist[[nm]], verbose = FALSE))

usethis::use_data(stocklist, overwrite = TRUE)
