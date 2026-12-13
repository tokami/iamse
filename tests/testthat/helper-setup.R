## A small two-season setup that runs in a few seconds. The last historical
## year has a different M in each season, so that a mix-up of seasons when M
## is extended to the projection period shows up.
small.setup <- function(nrep = 2, nysim = 3, seed = 1){
    data("stocklist", package = "iamse", envir = environment())
    dat0 <- stocklist$mlh
    dat0$CVlen <- 0.1
    dat0$ns <- 2
    dat <- check.dat(dat0, verbose = FALSE)
    dat$M[dat$ny, ] <- dat$M[dat$ny, ] * c(0.5, 1.5)

    set <- check.set()
    set$nysim <- nysim
    set$nrep <- nrep
    set$refN <- 4
    set$refYears <- 30
    set$seed <- seed
    dat <- suppressWarnings(
        est.ref.levels.stochastic(dat, set, ncores = 1, plot = FALSE))
    set$hcr <- def.hcr.ref(consF = "fmsy", set. = set)
    list(dat = dat, set = set)
}
