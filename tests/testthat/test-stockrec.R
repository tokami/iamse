## Stock-recruitment functions in all engines, and Fcrash in the conditioning

## a stock with "bevholt", and the same one written as "bevholt2"
bh.pair <- function(ns = 1, ny = 20){
    d <- utils::modifyList(test_stock(), list(CVlen = 0.1, ny = ny, ns = ns,
                                              Ls50 = 20, Ls95 = 25))
    if(ns == 2) d$spawning <- c(0, 1)
    a <- check_dat(d, verbose = FALSE)
    b <- a
    b$SR <- "bevholt2"
    b$recAlpha <- sbr(0, a) * (1 - a$h) / (4 * a$h)
    b$recBeta <- (5 * a$h - 1) / (4 * a$h * a$R0)
    list(a = a, b = b)
}

test_that("bevholt2 with the parameters of bevholt is the same stock", {
    set <- check_set()
    set$refN <- 3; set$refYears <- 100; set$seed <- 1
    set$nysim <- 4; set$nrep <- 1
    set$noise$time$R <- c(0.3, 0, 1)
    tac <- hcr(function(obs, tacs = NULL, pars = NULL)
        get_tacs(tacs. = tacs, id. = "tac", TAC. = tac.val, obs. = obs), id = "tac")
    for(ns in 1:2){
        p <- bh.pair(ns)
        ref <- lapply(p, function(d){ set.seed(1); est_ref_levels(d, set) })
        expect_equal(ref$b$ref, ref$a$ref, tolerance = 1e-6)
        environment(tac)$tac.val <- 0.8 * ref$a$ref$MSY[1]
        set$hcr <- list(tac, def_hcr_ref(consF = "fmsy", set. = set))
        r <- lapply(ref, run_mse, set = set, verbose = FALSE)
        for(i in 1:2) for(nm in c("CW", "TSB", "rec"))
            expect_equal(r$b[[i]][[1]][[nm]], r$a[[i]][[1]][[nm]], tolerance = 1e-6)
    }
})

test_that("noise on the stock-recruitment parameters is in sim_pop() too", {
    nyr <- 150
    p <- bh.pair(ny = nyr)
    ric <- p$a
    ric$SR <- "ricker"; ric$bp <- 5 / sbr(0, ric)
    ric$recBeta <- log(5) / (ric$R0 * sbr(0, ric))
    set <- check_set()
    set$recordLast <- 1; set$refYears <- nyr; set$refYearsMSY <- 20
    set$noise$time$Alpha <- set$noise$time$Beta <- c(0.3, 0, 1)
    set$noise$rep$Alpha <- set$noise$rep$Beta <- c(0.2, 0, 1)
    for(d in list(p$b, ric)){
        set.seed(1)
        set$errs <- list(time = get_errs(d, set, 1:nyr),
                         rep = get_errs(d, set, 1, rep = TRUE))
        d$FM <- matrix(0.1, nyr, 1)
        sp <- sim_pop(log(0.1), d, set, out = 0)
        ip <- init_pop(d, set, verbose = FALSE)
        expect_equal(tail(sp$ESB, 20), tail(ip$ESBfinal, 20), tolerance = 1e-5)
    }
})

test_that("unknown or incomplete stock-recruitment functions are rejected", {
    d <- test_stock()
    d$SR <- "bevholt3"
    expect_error(check_dat(d, verbose = FALSE), "dat\\$SR has to be one of")
    d$SR <- "bevholt2"
    expect_error(check_dat(d, verbose = FALSE), "recAlpha")
    expect_error(rec_func(0.7, 1, 1, method = "x"), "not known")
    dat <- check_dat(test_stock(), verbose = FALSE)
    dat$SR <- "x"
    set <- check_set(); set$refN <- 1
    expect_error(est_ref_levels(dat, set, stochastic = FALSE), "not known")
})

test_that("crash_years() finds F above Fcrash", {
    for(ns in 1:2) for(d in bh.pair(ns)){
        set <- zero_noise(check_set())
        errs <- list(time = get_errs(d, set, 1:d$ny), rep = get_errs(d, set, 1, rep = TRUE))
        pre <- prep_hist(d, set, errs)
        ## Fcrash: spawning output per recruit relative to unfished (1-h)/(4h)
        fcr <- uniroot(function(f) sbr(f, d) / sbr(0, d) - (1 - d$h) / (4 * d$h),
                       c(0.01, 20), tol = 1e-8)$root
        expect_false(any(crash_years(pre, rep(0.98 * fcr, d$ny))))
        expect_true(all(crash_years(pre, rep(1.02 * fcr, d$ny))))
        d$SR <- "average"
        expect_false(any(crash_years(prep_hist(d, set, errs), rep(20, d$ny))))
    }
})

test_that("a conditioning that fails because of Fcrash says so", {
    skip_if_not_installed("RTMB")
    d <- bh.pair()$a
    set <- check_set(); set$seed <- 1
    ## a steady biomass at an F the stock cannot sustain
    expect_error(cond_fit(d, set, nrep = 1, logObs = rep(log(1e5), d$ny), what = "ssbs",
                          logF0 = rep(log(8), d$ny), sdF = 0.1, maxtries = 1,
                          gr.tol = 1e-12, verbose = FALSE),
                 "cannot replace itself in 20 of 20 years.*steepness \\(dat\\$h = 0.79")
    ## a failure for another reason keeps the general message
    expect_error(cond_fit(d, set, nrep = 1, logObs = rep(log(1e5), d$ny), what = "ssbs",
                          logF0 = rep(log(0.1), d$ny), sdF = 0.1, maxtries = 1,
                          gr.tol = -1, verbose = FALSE), "Try method")
})
