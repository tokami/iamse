ip.setup <- function(ns, spawning = NULL, SR = "bevholt", extra = list(),
                     f = 0.03, ny = 30, burnin = 0){
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- ny; d$ns <- ns; d$SR <- SR
    if(!is.null(spawning)) d$spawning <- spawning
    for(n in names(extra)) d[[n]] <- extra[[n]]
    dat <- check_dat(d, verbose = FALSE)
    dat$FM <- matrix(f / ns, ny, ns)
    set <- check_set()
    set$burnin <- burnin
    set$errs <- list(time = get_errs(dat, set, 1:ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    list(dat = dat, set = set)
}

test_that("init_pop starts at the equilibrium for the initial F", {
    for(cc in list(list(1, NULL), list(4, NULL), list(4, c(0, 1, 0, 0)))){
        s <- ip.setup(cc[[1]], cc[[2]])
        ip <- init_pop(s$dat, s$set, verbose = FALSE)
        ## constant F, no noise: constant biomass from the first year on
        expect_equal(ip$TSBfinal, rep(ip$TSBfinal[1], s$dat$ny), tolerance = 1e-8)
        expect_equal(rowSums(ip$CW), rep(sum(ip$CW[1, ]), s$dat$ny), tolerance = 1e-8)
    }
})

test_that("init_pop does not depend on the length of the burn-in", {
    s0 <- ip.setup(2, burnin = 0)
    s1 <- ip.setup(2, burnin = 300)
    ip0 <- init_pop(s0$dat, s0$set, verbose = FALSE)
    ip1 <- init_pop(s1$dat, s1$set, verbose = FALSE)
    expect_equal(ip0$TSBfinal, ip1$TSBfinal, tolerance = 1e-8)
    expect_equal(ip0$CW, ip1$CW, tolerance = 1e-8)
})

test_that("init_pop and sim_pop agree on the equilibrium", {
    for(ns in c(1, 4)){
        s <- ip.setup(ns)
        s$set$recordLast <- 1
        s$set$refYears <- 50
        s$set$refYearsMSY <- 20
        ip <- init_pop(s$dat, s$set, verbose = FALSE)
        set2 <- s$set
        set2$errs <- NULL
        set2$errs <- list(time = get_errs(s$dat, set2, 1:50),
                          rep = get_errs(s$dat, set2, 1, rep = TRUE))
        sp <- sim_pop(log(0.03), s$dat, set2, out = 0)
        expect_equal(tail(ip$ESBfinal, 1), tail(sp$ESB, 1), tolerance = 1e-8)
    }
})

test_that("eq_rec covers the closed-form stock-recruitment functions", {
    s <- ip.setup(1, SR = "average")
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_equal(ip$TSBfinal, rep(ip$TSBfinal[1], s$dat$ny), tolerance = 1e-8)
    ## Ricker through init_pop()
    s <- ip.setup(1, SR = "ricker", extra = list(bp = 500, recBeta = 1e-8))
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_gt(ip$TSBfinal[1], 1e6)
    expect_equal(ip$TSBfinal, rep(ip$TSBfinal[1], s$dat$ny), tolerance = 1e-8)
    ## and eq_rec() directly: R = eR * bp * SSB * exp(-beta SSB)
    N1 <- c(0, 1, 0.5)
    Z <- c(0.3, 0.3, 0.3)
    w <- c(1, 2, 3); m <- c(0, 1, 1)
    R <- eq_rec(N1, Z, w, m, 0, 1, 3, 1, 1, "ricker", 0.8, NA, 1, bp = 5,
                beta = 0.01, alpha = NA, eR = 1)
    phi <- sum(N1 * w * m)
    expect_equal(R, 5 * R * phi * exp(-0.01 * R * phi))
    ## Beverton-Holt
    R <- eq_rec(N1, Z, w, m, 0, 1, 3, 1, 1, "bevholt", 0.8, 10, 100, 0, 0, 0, 1)
    expect_equal(R, rec_func(0.8, 10, R * phi, R0 = 100))
    ## no closed form: eq_rec() declines, init_pop() keeps the unfished start
    expect_null(eq_rec(N1, Z, w, m, 0, 1, 3, 1, 1, "hockey-stick",
                       0.8, 1, 1, 1, 1, 1, 1))
})

test_that("a stock above Fcrash starts at the recruitment floor", {
    s <- ip.setup(1, f = 5)    ## Fcrash is about 2.7
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_true(all(is.finite(ip$TSBfinal)))
    expect_lt(max(rowSums(ip$rec)), 1e-9)
})

test_that("rec_clamp", {
    expect_false(rec_clamp("bevholt", c(0.7, 0.9)))
    expect_true(rec_clamp("bevholt", c(0.7, 1.1)))
    expect_true(rec_clamp("bent-hyperbola", 0.7))
})

test_that("init_pop uses dat$recBeta for recruitment, not the survey beta", {
    ## used to take beta from dat$beta (survey hyperstability) and index it by
    ## year, which gave NA recruitment from year 2 on
    s <- ip.setup(1, SR = "ricker", extra = list(bp = 500, recBeta = 1e-8))
    s$dat$FM[] <- 0.03 * exp(seq(-0.5, 0.5, length.out = s$dat$ny))
    ip1 <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_true(all(is.finite(rowSums(ip1$rec))))
    s$dat$beta <- 0.5   # survey parameter only
    ip2 <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_equal(ip1$rec, ip2$rec)
    expect_equal(ip1$TSBfinal, ip2$TSBfinal)
})

test_that("sim_hist matches init_pop for the Ricker relationship", {
    s <- ip.setup(2, SR = "ricker", extra = list(bp = 500, recBeta = 1e-8),
                  burnin = 20)
    s$set$recordLast <- 1
    for(nm in c("R", "M", "H", "W", "Beta")) s$set$noise$time[[nm]] <- c(0.1, 0, 1)
    set.seed(2)
    s$set$errs <- list(time = get_errs(s$dat, s$set, 1:s$dat$ny),
                       rep = get_errs(s$dat, s$set, 1, rep = TRUE))
    Fann <- 0.03 * exp(seq(-0.5, 0.5, length.out = s$dat$ny))
    s$dat$FM <- matrix(Fann / 2, s$dat$ny, 2)
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    sh <- sim_hist(prep_hist(s$dat, s$set, s$set$errs), Fann)
    expect_equal(sh$esb, ip$ESBfinal, tolerance = 1e-12)
    expect_equal(sh$rec, rowSums(ip$rec), tolerance = 1e-12)
})

test_that("the noise of the recruitment shape parameters follows the year", {
    ## init_pop() and prep_hist() used the year-1 deviation in every year
    s <- ip.setup(1, SR = "ricker", extra = list(bp = 500, recBeta = 1e-8))
    ip1 <- init_pop(s$dat, s$set, verbose = FALSE)
    s$set$errs$time$eBeta[10] <- 2
    ip2 <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_equal(ip1$rec[1:9, ], ip2$rec[1:9, ])
    expect_false(isTRUE(all.equal(ip1$rec[10, ], ip2$rec[10, ])))
    sh <- sim_hist(prep_hist(s$dat, s$set, s$set$errs), rowSums(s$dat$FM))
    expect_equal(sh$rec, rowSums(ip2$rec), tolerance = 1e-12)
})

test_that("the default burn-in is none with an equilibrium start, 500 without", {
    expect_identical(burnin_years(NA, FALSE), 0L)
    expect_identical(burnin_years(NA, TRUE), 500L)
    expect_identical(burnin_years(NULL, TRUE), 500L)
    expect_identical(burnin_years(20, FALSE), 20L)
    expect_error(burnin_years(-1, FALSE), "non-negative")
    expect_true(is.na(check_set()$burnin))
    ## Beverton-Holt: the default equals a long burn-in
    s0 <- ip.setup(2, burnin = NA)
    s1 <- ip.setup(2, burnin = 300)
    expect_equal(init_pop(s0$dat, s0$set, verbose = FALSE)$TSBfinal,
                 init_pop(s1$dat, s1$set, verbose = FALSE)$TSBfinal, tolerance = 1e-8)
    ## hockey-stick starts unfished: the default burn-in settles it
    h0 <- ip.setup(1, SR = "hockey-stick", burnin = NA, f = 0.3,
                   extra = list(bp = 1e5))
    h1 <- ip.setup(1, SR = "hockey-stick", burnin = 500, f = 0.3,
                   extra = list(bp = 1e5))
    expect_equal(init_pop(h0$dat, h0$set, verbose = FALSE)$TSBfinal,
                 init_pop(h1$dat, h1$set, verbose = FALSE)$TSBfinal)
})

test_that("the hockey stick can be taped by RTMB and gives the same values", {
    skip_if_not_installed("RTMB")
    ssb <- c(0.2, 0.9, 1, 1.7, 5)
    num <- rec_func(SSB = ssb, R0 = 10, method = "hockey-stick", bp = 1)
    f <- function(p) sum(rec_func(SSB = exp(p$x), R0 = 10,
                                  method = "hockey-stick", bp = 1))
    obj <- RTMB::MakeADFun(f, list(x = log(ssb)), silent = TRUE)
    expect_equal(obj$fn(log(ssb)), sum(num))
    ## slope R0 / bp below the breakpoint, 0 above, per unit of log SSB
    expect_equal(as.numeric(obj$gr(log(ssb)))[c(1, 2, 4, 5)],
                 c(10 * ssb[1:2], 0, 0))
})
