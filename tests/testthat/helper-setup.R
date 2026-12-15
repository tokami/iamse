## The stock of the tests: the pollack of the former stocklist$mlh (only the
## parameters check_dat() reads). Tests do not use stocklist, so that they do
## not change with the example data and stay fast (9 ages).
test_stock <- function(){
    list(Linf = 85.6, K = 0.19, t0 = -0.1, amax = 8, M = 0.282,
         Lm50 = 41, Lm95 = 51.99, lwa = 1e-5, lwb = 3, h = 0.79, ny = 50,
         CVlen = 1e-8, binwidth = 2, q = 0.005, pzbm = 0)
}

## A small two-season setup that runs in a few seconds. The last historical
## year has a different M in each season, so that a mix-up of seasons when M
## is extended to the projection period shows up.
small.setup <- function(nrep = 2, nysim = 3, seed = 1){
    dat0 <- test_stock()
    dat0$CVlen <- 0.1
    dat0$ns <- 2
    dat <- check_dat(dat0, verbose = FALSE)
    dat$M[dat$ny, ] <- dat$M[dat$ny, ] * c(0.5, 1.5)

    set <- check_set()
    set$nysim <- nysim
    set$nrep <- nrep
    set$refN <- 4
    set$refYears <- 30
    set$seed <- seed
    dat <- suppressWarnings(
        est_ref_levels(dat, set, plot = FALSE))
    set$hcr <- def_hcr_ref(consF = "fmsy", set. = set)
    list(dat = dat, set = set)
}
