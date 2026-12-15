## Individual-based reference for the article "Length data: iamse and an
## individual-based model" (vignettes/articles/length-data.Rmd)
## ======================================================================
##
## fishdynr (github.com/marchtaylor/fishdynr) is not on CRAN and its
## individual-based model takes ~40 s per scenario, so the article reads its
## results from vignettes/articles/ibm_lfd.rds, made by this script:
##
##   remotes::install_github("marchtaylor/fishdynr")
##   Rscript data-raw/ibm_lfd.R          (from the package root)
##
## The stock: von Bertalanffy growth with individual variability in Linf only
## (CV 0.1 or 0.15, K the same for all), so that the CV of length at age is
## the same as iamse's dat$CVlen; constant M; logistic selectivity at length;
## constant recruitment once a year; monthly time steps; constant F from
## year 5. The catch of years 15-29 is pooled.

library(fishdynr)

out <- file.path("vignettes", "articles", "ibm_lfd.rds")

stock <- list(Linf = 80, K = 0.5, t0 = 0, lwa = 0.01, lwb = 3,
              Lmat = 40, wmat = 8, ns = 12, amax = 8, binwidth = 1)

## the scenarios: CV of Linf, M, F (fully selected), L50 and the width
## between the 25% and 75% selectivity (fishdynr's parameterisation)
scenarios <- list(
    base = list(label = "Moderate size selection", CV = 0.1, M = 0.7, FF = 0.7,
                L50 = 0.35 * 80, wqs = 0.2 * 0.35 * 80),
    lee = list(label = "Strong size selection", CV = 0.15, M = 0.4, FF = 1.5,
               L50 = 0.6 * 80, wqs = 0.2 * 0.6 * 80))

mids <- seq(stock$binwidth / 2, 2 * stock$Linf, by = stock$binwidth)

run.ibm <- function(sc, seed = 123){
    set.seed(seed)
    ibm <- fishdynr::virtualPop(
        tincr = 1 / stock$ns, K.mu = stock$K, K.cv = 0, Linf.mu = stock$Linf,
        Linf.cv = sc$CV, ts = 0, C = 0, LWa = stock$lwa, LWb = stock$lwb,
        Lmat = stock$Lmat, wmat = stock$wmat, rmax = 2e4, beta = 1,
        repro_wt = c(1, rep(0, stock$ns - 1)), M = sc$M,
        harvest_rate = sc$FF, L50 = sc$L50, wqs = sc$wqs,
        bin.size = stock$binwidth, timemin = 0, timemax = 30,
        fished_t = seq(5, 30, 1 / stock$ns), N0 = 2e4, lfqFrac = 1,
        progressBar = FALSE)
    ## caught individuals; fishdynr counts ages from 1
    caught <- do.call(rbind, lapply(names(ibm$inds), function(t){
        x <- ibm$inds[[t]]
        if(is.null(x) || nrow(x) == 0) return(NULL)
        data.frame(time = as.numeric(t), age = x$A - 1, L = x$L, Linf = x$Linf)
    }))
    caught <- caught[floor(caught$time) %in% 15:29, ]
    ages <- factor(floor(caught$age), levels = 0:stock$amax)
    list(lf = tabulate(findInterval(caught$L, c(mids - stock$binwidth / 2, Inf)),
                       nbins = length(mids)),
         n.age = as.numeric(table(ages)),
         L.age = as.numeric(tapply(caught$L, ages, mean)),
         Linf.age = as.numeric(tapply(caught$Linf, ages, mean)))
}

res <- lapply(scenarios, function(sc){
    cat(sc$label, "\n")
    c(sc, run.ibm(sc))
})
saveRDS(list(stock = stock, mids = mids, scenarios = res,
             fishdynr = as.character(utils::packageVersion("fishdynr"))), out)
cat("Saved", out, "\n")
