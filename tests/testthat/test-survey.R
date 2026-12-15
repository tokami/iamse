## Survey hyperstability: I = q * B^beta with B the survey biomass, in the
## historical period (survey before and after recruitment) and in the projection. Without
## observation noise, I(beta) = q * (I(1) / q)^beta.
hs.check <- function(i1, ib, q, beta){
    expect_equal(ib, q * (i1 / q)^beta, tolerance = 1e-12)
}

test_that("survey hyperstability applies to the survey biomass (history)", {
    d <- test_stock()
    d$CVlen <- 0.1; d$ns <- 2; d$ny <- 20
    dat <- check_dat(d, verbose = FALSE)
    dat$beta <- 1   # explicit baseline
    dat$FM <- matrix(0.03 / 2 * exp(seq(-0.5, 0.5, length.out = 20)), 20, 2)
    for(sbr in c(FALSE, TRUE)){
        set <- check_set()
        set$burnin <- 0
        set$surveyBeforeRec <- sbr
        set$errs <- list(time = get_errs(dat, set, 1:20),
                         rep = get_errs(dat, set, 1, rep = TRUE))
        ip1 <- init_pop(dat, set, verbose = FALSE)
        datb <- dat
        datb$beta <- 0.5
        ipb <- init_pop(datb, set, verbose = FALSE)
        for(i in seq_along(ip1$obs$obsI))
            hs.check(ip1$obs$obsI[[i]], ipb$obs$obsI[[i]], dat$q, 0.5)
    }
})

test_that("survey hyperstability applies to the survey biomass (projection)", {
    s <- small.setup(nrep = 1, nysim = 3)
    s$dat$beta <- 1   # explicit baseline
    r1 <- run_mse(s$dat, s$set, verbose = FALSE)
    datb <- s$dat
    datb$beta <- 0.5
    rb <- run_mse(datb, s$set, verbose = FALSE)
    o1 <- r1[[1]][[1]]$obs$obsI
    ob <- rb[[1]][[1]]$obs$obsI
    ## the index covers the history and the projection years
    expect_gt(length(o1[[1]]), s$dat$ny)
    for(i in seq_along(o1)) hs.check(o1[[i]], ob[[i]], s$dat$q, 0.5)
})

test_that("the survey biomass uses the catch weight only with the fishery's selectivity", {
    expect_identical(survey_weight(1:3, 1:3, "w", "wF"), "wF")
    expect_identical(survey_weight(rep(1, 3), 1:3, "w", "wF"), "w")
    ## without noise and with the survey at the start of the year, before
    ## the recruits: I = q * sum(N * selI * w)
    d <- test_stock()
    d$CVlen <- 0.15; d$ny <- 10
    d$Ls50 <- 0.6 * d$Linf; d$Ls95 <- 0.7 * d$Linf   ## selection within groups
    dat <- check_dat(d, verbose = FALSE)
    expect_false(isTRUE(all.equal(dat$weight, dat$weightF)))
    dat$surveyTimes <- 0
    set <- check_set(); set$surveyBeforeRec <- TRUE; set$recordLast <- 0
    set$burnin <- 0
    set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    for(own in c(FALSE, TRUE)){
        if(own) dat$selI <- list(rep(1, dat$asmax))
        ip <- init_pop(dat, set, verbose = FALSE)
        ## TSBfinal = sum(N * weight): a flat survey selectivity of its own
        ## gives q * TSB, the fishery's selectivity less
        if(own) expect_equal(ip$obs$obsI[[1]], dat$q * ip$TSBfinal, tolerance = 1e-10)
        else expect_true(all(ip$obs$obsI[[1]] < dat$q * ip$TSBfinal))
    }
})
