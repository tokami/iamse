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

stocklist <- list(anchovy = anchovy, cod = cod, roughy = roughy,
                  short = short, medium = medium, long = long)

## all are valid stocks
for(nm in names(stocklist)) invisible(check_dat(stocklist[[nm]], verbose = FALSE))

usethis::use_data(stocklist, overwrite = TRUE)
