## Averages over the lengths within the age-season groups (check_dat())

lw.stock <- function(CV = 0.15, ...){
    check_dat(utils::modifyList(
        list(ny = 10, ns = 4, amax = 8, Linf = 80, K = 0.5, t0 = 0,
             CVlen = CV, lwa = 0.01, lwb = 3, Lm50 = 40, Lm95 = 48,
             Ls50 = 48, Ls95 = 58), list(...)), verbose = FALSE)
}

## brute force: average over a fine grid of the normal length distribution
grid.mean <- function(mu, cv, f){
    sapply(mu, function(m){
        L <- seq(max(1e-6, m * (1 - 8 * cv)), m * (1 + 8 * cv), length.out = 4001)
        p <- dnorm(L, m, cv * m)
        sum(p * f(L)) / sum(p)
    })
}
logis <- function(L, L50, L95) 1 / (1 + exp(-log(19) * (L - L50) / (L95 - L50)))

test_that("weight at age is the mean weight of the group", {
    dat <- lw.stock(CV = 0.15)
    ## for b = 3 exactly E[L^3] = mu^3 (1 + 3 cv^2)
    expect_equal(dat$weight, 0.01 * dat$LA^3 * (1 + 3 * 0.15^2), tolerance = 1e-6)
    expect_equal(len_moment(c(5, 50), 0.1, 2.7),
                 grid.mean(c(5, 50), 0.1, function(L) L^2.7), tolerance = 1e-6)
})

test_that("catch weight is the mean weight of the caught fish", {
    dat <- lw.stock(CV = 0.15)
    sw <- grid.mean(dat$LA, 0.15, function(L) logis(L, 48, 58) * 0.01 * L^3)
    s <- grid.mean(dat$LA, 0.15, function(L) logis(L, 48, 58))
    ## the factor is computed on the length classes (binwidth 1)
    expect_equal(dat$weightF, sw / s, tolerance = 0.01)
    ## partly selected ages: caught fish are much heavier than the average
    i <- which.min(abs(dat$LA - 32))
    expect_gt(dat$weightF[i] / dat$weight[i], 1.5)
    ## fully selected old fish: hardly any difference
    expect_lt(dat$weightF[dat$asmax] / dat$weight[dat$asmax], 1.03)
})

test_that("the spawning maturity weights maturity by biomass", {
    dat <- lw.stock(CV = 0.15)
    wm <- grid.mean(dat$LA, 0.15, function(L) L^3 * logis(L, 40, 48))
    w <- grid.mean(dat$LA, 0.15, function(L) L^3)
    expect_equal(dat$matw, wm / w, tolerance = 0.01)
    expect_true(all(dat$matw >= as.numeric(dat$mat) - 1e-12))
    ## dat$mat stays the proportion mature
    expect_equal(as.numeric(dat$mat),
                 grid.mean(dat$LA, 0.15, function(L) logis(L, 40, 48)),
                 tolerance = 0.01)
})

test_that("the operating model uses the spawning maturity", {
    ## constant recruitment: the numbers do not depend on the SSB, so doubling
    ## matw doubles every SSB and leaves the total biomass as it is
    dat <- lw.stock(CV = 0.15, SR = "average", R0 = 1e6)
    set <- zero_noise(check_set())
    set$burnin <- 0
    p1 <- init_pop(dat, set, verbose = FALSE)
    d2 <- dat; d2$matw <- 2 * dat$matw
    p2 <- init_pop(d2, set, verbose = FALSE)
    expect_equal(p2$SSB, 2 * p1$SSB)
    expect_equal(p2$SSBfinal, 2 * p1$SSBfinal)
    expect_equal(p2$TSB, p1$TSB)
    ## ... and so do the equilibrium simulations of the reference points
    set$errs <- list(time = get_errs(dat, set, 1:set$refYears),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    s1 <- sim_pop(log(0.3), dat, set, 0)
    s2 <- sim_pop(log(0.3), d2, set, 0)
    expect_equal(s2$SSB, 2 * s1$SSB)
})

test_that("time-varying selectivity gives a catch weight per year", {
    dat <- lw.stock(CV = 0.1, Ls50 = seq(40, 50, length.out = 10),
                    Ls95 = seq(48, 58, length.out = 10))
    expect_true(is.matrix(dat$weightF))
    expect_equal(ncol(dat$weightF), 10)
    ## higher L50 -> heavier caught fish of the partly selected ages
    i <- which.min(abs(dat$LA - 40))
    expect_gt(dat$weightF[i, 10], dat$weightF[i, 1])
})

test_that("without length-based processes nothing changes", {
    ## processes at age, no growth parameters
    na <- 9
    dat <- check_dat(list(ny = 10, ns = 1, amax = na - 1,
                          weight = seq(0.1, 2, length.out = na),
                          weightF = seq(0.2, 2, length.out = na),
                          mat = matrix(seq(0, 1, length.out = na), na, 1),
                          sel = matrix(seq(0.1, 1, length.out = na), na, 1),
                          Msel = matrix(1, na, 1), M = 0.3),
                     verbose = FALSE)
    expect_identical(dat$matw, as.numeric(t(dat$mat)))
    expect_equal(dat$weight, seq(0.1, 2, length.out = na))
    expect_equal(dat$weightF, seq(0.2, 2, length.out = na))
})

test_that("fixProcs keeps the averaged processes", {
    dat <- lw.stock(CV = 0.15)
    dat$fixProcs <- TRUE
    dat$weightF <- dat$weightF * 2
    dat$matw <- dat$matw * 0.5
    d2 <- check_dat(dat, verbose = FALSE)
    expect_equal(d2$weightF, dat$weightF)
    expect_equal(d2$matw, dat$matw)
})

test_that("the length classes cover the upper tail", {
    dat <- lw.stock(CV = 0.15)
    expect_gte(max(dat$mids), 80 * (1 + 4 * 0.15) - 1)
    ## mean length of the oldest group from the classes ~ LA
    m <- sum(dat$plba[dat$asmax, ] * dat$mids)
    expect_equal(m, dat$LA[dat$asmax], tolerance = 0.005)
})
