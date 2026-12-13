ref.setup <- function(ns = 2){
    data("stocklist", package = "iamse", envir = environment())
    dat0 <- stocklist$mlh
    dat0$CVlen <- 0.1
    dat0$ns <- ns
    dat <- check.dat(dat0, verbose = FALSE)
    set <- check.set()
    set$refYears <- 100
    set$refYearsMSY <- 50
    list(dat = dat, set = set)
}

test_that("est.ref.levels returns dat$ref in the format run.mse expects", {
    s <- ref.setup()
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    expect_s3_class(d$ref, "data.frame")
    expect_equal(nrow(d$ref), s$dat$ny)          ## one row per year
    expect_setequal(names(d$ref),
                    c("Fmsy","Bmsy","MSY","ESBmsy","SSBmsy","B0","ESB0"))
    expect_true(all(is.finite(as.matrix(d$ref))))
    expect_true(all(as.matrix(d$ref) > 0))
    expect_gt(d$ref$B0[1], d$ref$Bmsy[1])
})

test_that("est.ref.levels finds the maximum of the surplus production", {
    s <- ref.setup()
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    fmsy <- d$ref$Fmsy[1]
    datx <- ref.dat(s$dat)
    setx <- zero.noise(s$set)
    setx$errs <- list(time = get.errs(s$dat, setx, 1:setx$refYears),
                      rep = get.errs(s$dat, setx, 1, rep = TRUE))
    sp <- function(f) unlist(simpop(log(f), datx, setx, out = 1))
    expect_gte(sp(fmsy), sp(0.8 * fmsy))
    expect_gte(sp(fmsy), sp(1.2 * fmsy))
    ## MSY and Bmsy: long-term mean catch and biomass at Fmsy
    r <- simpop(log(fmsy), datx, setx, out = 0)
    expect_equal(d$ref$MSY[1], mean(tail(r$CW, setx$refYearsMSY)))
    expect_equal(d$ref$Bmsy[1], mean(tail(r$TSB, setx$refYearsMSY)))
})

test_that("est.ref.levels(stochastic = FALSE) ignores the noise settings", {
    s <- ref.setup()
    d1 <- suppressWarnings(est.ref.levels(s$dat, s$set))
    s$set$noise$time$R <- c(0.6, 0.3, 1)
    s$set$noise$rep$M <- c(0.2, 0, 1)
    s$set$refN <- 3
    set.seed(1)
    d2 <- suppressWarnings(est.ref.levels(s$dat, s$set, stochastic = FALSE))
    expect_equal(d1$ref, d2$ref)
    ## stochastic (default): one estimate per replicate
    set.seed(1)
    d3 <- suppressWarnings(est.ref.levels(s$dat, s$set))
    expect_equal(dim(d3$refdist$Fmsy), c(3, 1))
    expect_gt(sd(d3$refdist$B0), 0)
    expect_equal(d3$ref$B0[1], mean(d3$refdist$B0))
    ## without noise, the stochastic version uses a single replicate
    s0 <- ref.setup(); s0$set$refN <- 50
    d4 <- suppressWarnings(est.ref.levels(s0$dat, s0$set))
    expect_equal(nrow(d4$refdist$Fmsy), 1)
    expect_equal(d4$ref, d1$ref)
})

test_that("reference points follow time-varying processes", {
    s <- ref.setup(ns = 2)
    s$dat$ny <- 10
    s$dat$M <- s$dat$M[1:10, ]
    s$dat$M[6:10, ] <- s$dat$M[6:10, ] * 1.5
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    expect_equal(nrow(d$ref), 10)
    expect_equal(d$refyear, rep(1:2, each = 5))
    expect_true(all(is.finite(as.matrix(d$ref))))
    ## each period has the reference points of a stock with its M throughout
    dc <- s$dat; dc$M[] <- rep(s$dat$M[10, ], each = 10)
    expect_equal(d$ref[10, ], suppressWarnings(est.ref.levels(dc, s$set))$ref[10, ],
                 ignore_attr = TRUE)
    expect_gt(d$ref$Fmsy[10], d$ref$Fmsy[1])
    ## average conditions, or those of the last year, for all years
    da <- suppressWarnings(est.ref.levels(s$dat, s$set, timevarying = FALSE))
    expect_equal(length(unique(da$ref$Fmsy)), 1)
    expect_true(da$ref$Fmsy[1] > d$ref$Fmsy[1] && da$ref$Fmsy[1] < d$ref$Fmsy[10])
    df <- suppressWarnings(est.ref.levels(s$dat, s$set, get.final = TRUE))
    expect_equal(df$ref$Fmsy, rep(d$ref$Fmsy[10], 10))
    ## seasonal M, constant over the years: one set, no missing rows (was NA
    ## for half the time steps)
    s$dat$M[] <- rep(c(0.05, 0.15), each = 10)
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    expect_true(all(is.finite(as.matrix(d$ref))))
    ## the projection uses the reference points of the last historical year
    expect_equal(extend.refs(d$ref, 13)[11:13, ], d$ref[c(10, 10, 10), ],
                 ignore_attr = TRUE)
})

test_that("run.mse runs with deterministic reference levels", {
    s <- ref.setup()
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    s$set$nysim <- 2
    s$set$nrep <- 1
    s$set$seed <- 1
    s$set$hcr <- def.hcr.ref(consF = "fmsy", set. = s$set)
    res <- run.mse(d, s$set, verbose = FALSE)
    expect_s3_class(res, "iamse")
})

test_that("MSY equals the long-term surplus production at Fmsy", {
    ## fails if the reference simulation has not reached equilibrium
    s <- ref.setup()
    d <- suppressWarnings(est.ref.levels(s$dat, s$set))
    datx <- ref.dat(s$dat)
    setx <- zero.noise(s$set)
    setx$errs <- list(time = get.errs(s$dat, setx, 1:setx$refYears),
                      rep = get.errs(s$dat, setx, 1, rep = TRUE))
    sp <- unlist(simpop(log(d$ref$Fmsy[1]), datx, setx, out = 1))
    expect_equal(d$ref$MSY[1], sp, tolerance = 1e-8)
})

eq.sim <- function(ns, spawning, pzbm, SR = "bevholt", extra = list(),
                   f = 0.03, ny = 100){
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$CVlen <- 0.1; d$ns <- ns; d$pzbm <- pzbm
    d$spawning <- spawning; d$SR <- SR
    for(n in names(extra)) d[[n]] <- extra[[n]]
    dat <- check.dat(d, verbose = FALSE)
    set <- zero.noise(check.set())
    set$refYears <- ny; set$refYearsMSY <- 50
    set$errs <- list(time = get.errs(dat, set, 1:ny),
                     rep = get.errs(dat, set, 1, rep = TRUE))
    simpop(log(f), ref.dat(dat), set, out = 0)
}

test_that("simpop starts at the equilibrium for F", {
    cases <- list(list(1, 1, 0),
                  list(2, c(1, 0), 0),
                  list(4, c(0, 1, 0, 0), 0.5),
                  list(4, c(0.25, 0.25, 0.25, 0.25), 0.5))
    for(cc in cases){
        r <- eq.sim(cc[[1]], cc[[2]], cc[[3]])
        expect_gt(r$TSB[1], 0)
        ## constant biomass from the first year on ...
        expect_equal(r$TSB, rep(r$TSB[1], length(r$TSB)), tolerance = 1e-8)
        ## ... so catch equals surplus production
        expect_equal(tail(r$CW, 50), tail(r$SP, 50), tolerance = 1e-8)
    }
    ## other stock-recruitment functions
    ## (unfished spawning biomass is about 17000)
    r <- eq.sim(1, 1, 0, "hockey-stick", list(bp = 5000))
    expect_gt(r$TSB[1], 1)
    expect_equal(r$TSB, rep(r$TSB[1], length(r$TSB)), tolerance = 1e-8)
    r <- eq.sim(4, c(0, 1, 0, 0), 0, "ricker", list(bp = 500, recBeta = 1e-8))
    expect_gt(r$TSB[1], 1)
    expect_equal(r$TSB, rep(r$TSB[1], length(r$TSB)), tolerance = 1e-8)
})

test_that("eqrec matches the closed-form Beverton-Holt equilibrium", {
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$CVlen <- 0.1; d$ns <- 1
    dat <- check.dat(d, verbose = FALSE)
    datx <- ref.dat(dat)
    MAA <- datx$M[1, datx$as2s] * as.numeric(t(datx$Msel[[1]]))
    sel <- as.numeric(t(datx$sel[[1]]))
    mat <- as.numeric(t(dat$mat))
    w <- datx$weight
    h <- dat$h
    phi <- function(f) sum(initdist(MAA, f * sel, 1, dat$spawning, dat$indage0) * mat * w)
    for(f in c(0, 0.3, 1)){
        ratio <- phi(f) / phi(0)
        expected <- (4 * h * ratio - (1 - h)) / ((5 * h - 1) * ratio)
        expect_equal(eqrec(MAA, f * sel, mat, w, 0, dat$spawning, dat$indage0,
                           "bevholt", 1, h, 0, 0, 0), expected, tolerance = 1e-10)
    }
    ## beyond Fcrash the stock cannot persist
    expect_equal(eqrec(MAA, 5 * sel, mat, w, 0, dat$spawning, dat$indage0,
                       "bevholt", 1, h, 0, 0, 0), 0)   ## Fcrash is about 2.7
    ## constant recruitment: R0
    expect_equal(eqrec(MAA, 0.1 * sel, mat, w, 0, dat$spawning, dat$indage0,
                       "average", 7, h, 0, 0, 0), 7, tolerance = 1e-10)
})

test_that("est.ref.levels works for any subset of reference levels", {
    s <- ref.setup()
    s$set$refN <- 2
    for(ref in list("Fmsy", "B0", c("Fmsy", "B0"), c("MSY", "ESB0"),
                    c("Fmsy","Bmsy","MSY","B0","ESBmsy","SSBmsy","ESB0"))){
        d <- suppressWarnings(est.ref.levels(s$dat, s$set, ref = ref))
        expect_setequal(names(d$ref), ref)
        expect_equal(nrow(d$ref), s$dat$ny)
        expect_true(all(is.finite(as.matrix(d$ref))))
    }
    expect_error(est.ref.levels(s$dat, s$set, ref = "Fmax"),
                 "Unknown reference level")
})

test_that("the stochastic functions are deprecated aliases", {
    s <- ref.setup()
    rm(list = ls(iamse:::.iamse.env), envir = iamse:::.iamse.env)
    expect_message(d1 <- suppressWarnings(
        est.ref.levels.stochastic(s$dat, s$set, ncores = 1)), "deprecated")
    expect_silent(suppressWarnings(
        est.ref.levels.stochastic(s$dat, s$set, ncores = 1)))  ## once only
    expect_equal(d1$ref, suppressWarnings(est.ref.levels(s$dat, s$set))$ref)
    expect_message(est.productivity.stochastic(s$dat, s$set, nf = 5, plot = FALSE),
                   "deprecated")
})

test_that("est.productivity() gives one curve per combination of time-varying processes", {
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh; d$ny <- 10; d$ns <- 2
    dat <- check.dat(d, verbose = FALSE)
    set <- check.set()
    set$refYears <- 60
    prod1 <- function(x) est.productivity(x, set, fmax = 2, nf = 15,
                                          plot = FALSE)
    ## sel changes in year 4, M in year 7: three distinct combinations
    dtv <- dat
    sel2 <- lapply(dat$sel, function(x) x * 0.8)
    dtv$sel <- c(rep(dat$sel, 3), rep(sel2, 7))
    dtv$M[7:10, ] <- dtv$M[7:10, ] * 1.2
    tv <- tv.combos(dtv)
    expect_equal(nrow(tv$combos), 3)
    expect_equal(tv$year, rep(1:3, c(3, 3, 4)))
    res <- prod1(dtv)
    expect_length(res$ests, 3)
    expect_true(all(is.finite(unlist(res$blims))))
    expect_s3_class(res, "iamse.prod")
    ## each curve equals the one of a stock with that combination throughout
    dc <- dat; dc$sel <- sel2; dc$M[] <- rep(dtv$M[10, ], each = 10)
    expect_equal(res$ests[[3]], prod1(dc)$ests[[1]])
    dc <- dat; dc$sel <- sel2
    expect_equal(res$ests[[2]], prod1(dc)$ests[[1]])
    ## constant processes: one curve
    expect_length(prod1(dat)$ests, 1)
})

test_that("weight and steepness given per year make periods of their own", {
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- 10
    d$lwa <- c(rep(d$lwa, 5), rep(0.8 * d$lwa, 5))
    d$h <- c(rep(0.8, 7), rep(0.6, 3))
    dat <- check.dat(d, verbose = FALSE)
    tv <- iamse:::tv.combos(dat)
    expect_equal(tv$first, c(1, 6, 8))
    set <- check.set()
    set$refYears <- 100
    dat <- est.ref.levels(dat, set)
    expect_equal(dat$refyear, tv$year)
    ## lighter fish: lower biomass; lower steepness: lower MSY
    expect_lt(dat$ref$B0[6], dat$ref$B0[1])
    expect_equal(dat$ref$B0[8], dat$ref$B0[6], tolerance = 1e-6)
    expect_lt(dat$ref$MSY[8], dat$ref$MSY[6])
})

test_that("the projection uses the weight and steepness of the last year", {
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- 10
    d$lwa <- c(rep(d$lwa, 9), 0.5 * d$lwa)
    dat <- check.dat(d, verbose = FALSE)
    set <- check.set()
    set$refYears <- 60
    set$nysim <- 3; set$nrep <- 1
    dat <- est.ref.levels(dat, set)
    set$hcr <- list(def.hcr.ref(consF = 0, set. = set))
    res <- run.mse(dat, set, verbose = FALSE)
    x <- res[[1]][[1]]
    ## half the weight in the last year: the biomass of the projection drops
    expect_false(anyNA(x$TSBfinal))
    expect_lt(x$TSBfinal[11], 0.75 * x$TSBfinal[9])
})

test_that("errors of the historical period in set$errs do not break the refs", {
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- 20
    dat <- check.dat(d, verbose = FALSE)
    set <- check.set()
    set$refYears <- 100
    r0 <- est.ref.levels(dat, set)$ref
    set$errs <- list(time = iamse:::get.errs(dat, set, 1:dat$ny),
                     rep = iamse:::get.errs(dat, set, 1, rep = TRUE))
    r1 <- est.ref.levels(dat, set)$ref
    expect_equal(r1, r0)
})
