## sbr(): equilibrium spawning output and yield per recruit of the
## operating model

sbr.setup <- function(ns, spawning, pzbm = 0, fecun = 1){
    data("stocklist", package = "iamse", envir = environment())
    d0 <- stocklist$mlh
    d0$ns <- ns
    d0$SR <- "average"
    d0$R0 <- 1
    d0$pzbm <- pzbm
    d0$spawning <- spawning
    d0$fecun <- fecun
    dat <- check_dat(d0, verbose = FALSE)
    set <- zero_noise(check_set())
    set$refYears <- 300
    set$errs <- list(time = get_errs(dat, set, 1:300),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    list(dat = dat, set = set)
}

test_that("sbr() is the equilibrium of sim_pop() per recruit", {
    cases <- list(list(ns = 1, spawning = 1, pzbm = 0),
                  list(ns = 4, spawning = c(0, 0, 0, 1), pzbm = 0.3))
    for(cs in cases){
        s <- sbr.setup(cs$ns, cs$spawning, cs$pzbm,
                       fecun = seq(0.5, 2, length.out = 9))
        sp <- sim_pop(log(0.3), ref_dat(s$dat), s$set, out = 0)
        ## sim_pop's SSB2 is the spawning output of the last season
        expect_equal(sbr(0.3, s$dat), tail(sp$SSB2, 1), tolerance = 1e-8)
        expect_equal(sbr(0.3, s$dat, out = 1), tail(sp$CW, 1), tolerance = 1e-8)
    }
})

test_that("sbr() averages over the spawning seasons and is vectorised", {
    s <- sbr.setup(4, c(0.2, 0.5, 0.3, 0))
    sp <- sim_pop(log(0.3), ref_dat(s$dat), s$set, out = 0)
    expect_equal(sbr(0.3, s$dat, out = 1), tail(sp$CW, 1), tolerance = 1e-8)
    fs <- c(0, 0.2, 0.5)
    expect_equal(sbr(fs, s$dat), sapply(fs, sbr, dat = s$dat))
    expect_equal(sbr(0, s$dat, out = 1), 0)
    expect_true(all(diff(sbr(fs, s$dat)) < 0))
})

test_that("sbr() uses the conditions of a given year", {
    s <- sbr.setup(1, 1)
    d <- s$dat
    d$sel <- c(rep(d$sel[1], d$ny - 1), list(d$sel[[1]] * 0.5))
    expect_equal(sbr(0.4, d, year = d$ny), sbr(0.2, s$dat))
    expect_equal(sbr(0.4, d, year = 1), sbr(0.4, s$dat))
    expect_error(sbr(0.2, d, year = 0), "year")
})

test_that("with pzbm > 0 an unfished stock recruits R0 and Beverton-Holt follows sbr()", {
    data("stocklist", package = "iamse", envir = environment())
    for(ns in c(1, 4)){
        d0 <- stocklist$mlh
        d0$ns <- ns
        d0$SR <- "bevholt"
        d0$R0 <- 1e6
        d0$h <- 0.7
        d0$pzbm <- 0.3
        d0$spawning <- if(ns == 1) 1 else c(0, 0.6, 0, 0.4)
        dat <- check_dat(d0, verbose = FALSE)
        set <- zero_noise(check_set())
        set$refYears <- 300
        set$errs <- list(time = get_errs(dat, set, 1:300),
                         rep = get_errs(dat, set, 1, rep = TRUE))
        datr <- ref_dat(dat)
        ## unfished: sim_pop() (rec of the last season) and init_pop()
        sp0 <- sim_pop(log(1e-12), datr, set, out = 0)
        expect_equal(tail(sp0$rec, 1) / dat$spawning[ns], 1e6,
                     tolerance = 1e-9)
        dat0 <- dat
        dat0$FM[] <- 0
        ip <- init_pop(dat0, set, verbose = FALSE)
        expect_equal(tail(rowSums(ip$rec), 1), 1e6, tolerance = 1e-9)
        ## fished, one spawning season: equilibrium recruitment from sbr()
        if(ns == 1){
            sp <- sim_pop(log(0.3), datr, set, out = 0)
            r <- sbr(0.3, dat) / sbr(0, dat)
            h <- 0.7
            expect_equal(tail(sp$rec, 1), 1e6 * (4*h*r - (1-h)) / ((5*h-1) * r),
                         tolerance = 1e-6)
        }
    }
})

test_that("an unfished stock recruits R0 in every one of several spawning seasons", {
    data("stocklist", package = "iamse", envir = environment())
    for(pz in c(0, 0.3)){
        d0 <- stocklist$mlh
        d0$ns <- 4
        d0$SR <- "bevholt"
        d0$R0 <- 1e6
        d0$h <- 0.7
        d0$pzbm <- pz
        d0$spawning <- c(0.3, 0.2, 0.5, 0)
        dat <- check_dat(d0, verbose = FALSE)
        dat$FM[] <- 0
        ip <- init_pop(dat, zero_noise(check_set()), verbose = FALSE)
        expect_equal(as.numeric(tail(ip$rec, 1)), 1e6 * dat$spawning,
                     tolerance = 1e-9)
    }
})
