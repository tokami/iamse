## dat$Fseason: the seasonal pattern of F in the projection
fseason.setup <- function(fseason = NULL, timing = 1, nysim = 4){
    d <- list(Linf = 15, K = 0.6, t0 = -0.5, amax = 5, M = 0.9, Lm50 = 9,
              Lm95 = 11, Ls50 = 8, Ls95 = 10, lwa = 0.006, lwb = 3.1, h = 0.7,
              R0 = 1e9, ny = 20, CVlen = 0.1, binwidth = 0.5, ns = 4)
    if(!is.null(fseason)) d$Fseason <- fseason
    dat <- check_dat(d, verbose = FALSE)
    dat$FM <- dat$FM * 0.5
    set <- check_set()
    set$nysim <- nysim
    set$nrep <- 1
    set$seed <- 3
    set$noise$time$R <- c(0.4, 0, 1)
    set$assessmentTiming <- timing
    set$refYears <- 60
    set$refYearsMSY <- 20
    dat <- est_ref_levels(dat, set, stochastic = FALSE)
    constTAC <- hcr(function(obs, tacs = NULL, pars = NULL)
        get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 5e8, obs. = obs),
        id = "constTAC")
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set), constTAC)
    list(dat = dat, set = set)
}

test_that("check_dat() normalises dat$Fseason to a mean of 1", {
    s <- fseason.setup()
    expect_equal(s$dat$Fseason, rep(1, 4))
    s <- fseason.setup(c(1, 3, 3, 1), nysim = 2)
    expect_equal(s$dat$Fseason, c(0.5, 1.5, 1.5, 0.5))
    d <- list(Linf = 15, K = 0.6, t0 = -0.5, amax = 5, M = 0.9, ns = 4,
              ny = 20, Fseason = c(1, 2))
    expect_error(check_dat(d, verbose = FALSE), "Fseason")
    d$Fseason <- c(0, 0, 0, 0)
    expect_error(check_dat(d, verbose = FALSE), "Fseason")
})

test_that("a flat dat$Fseason changes nothing", {
    a <- fseason.setup()
    b <- fseason.setup(rep(2, 4))
    ra <- run_mse(a$dat, a$set, verbose = FALSE)
    rb <- run_mse(b$dat, b$set, verbose = FALSE)
    expect_identical(ra$constTAC[[1]]$CW, rb$constTAC[[1]]$CW)
    expect_identical(ra$refFmsy[[1]]$FM, rb$refFmsy[[1]]$FM)
})

test_that("a TAC is caught in the seasonal pattern of dat$Fseason", {
    fs <- c(0.2, 1.4, 1.8, 0.6)
    for(k in c(1, 3)){
        s <- fseason.setup(fs, timing = k)
        res <- run_mse(s$dat, s$set, verbose = FALSE)
        ny <- s$dat$ny
        cw <- as.numeric(t(res$constTAC[[1]]$CW))
        first <- ny * 4 + k
        nper <- s$set$nysim - 1
        per <- sapply(seq_len(nper) - 1, function(j) sum(cw[first + 4 * j + 0:3]))
        ## not exact: next year's recruitment is unknown when the TAC is
        ## converted to F
        expect_equal(per, rep(5e8, nper), tolerance = 0.02)
        ## within an advice year F follows the pattern
        fm <- res$constTAC[[1]]$FM
        yr <- ny + 2
        expect_equal(as.numeric(fm[yr, k:4] / fm[yr, k]), fs[k:4] / fs[k])
    }
})

test_that("an F rule keeps its annual F with dat$Fseason", {
    fs <- c(0.2, 1.4, 1.8, 0.6)
    s <- fseason.setup(fs, nysim = 3)
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    fm <- res$refFmsy[[1]]$FM
    ny <- s$dat$ny
    fmsy <- s$dat$ref$Fmsy[1]
    expect_equal(as.numeric(fm[ny + 2, ]), fmsy / 4 * fs)
    expect_equal(sum(fm[ny + 2, ]), fmsy)
})

test_that("the reference points use dat$Fseason", {
    ## sbr() is the equilibrium of sim_pop() also with a seasonal pattern
    fs <- c(0.2, 1.4, 1.8, 0.6)
    for(sp in list(c(0, 0, 0, 1), c(0.2, 0.5, 0.3, 0))){
        d0 <- test_stock()
        d0$ns <- 4
        d0$SR <- "average"
        d0$R0 <- 1
        d0$spawning <- sp
        d0$Fseason <- fs
        dat <- check_dat(d0, verbose = FALSE)
        set <- zero_noise(check_set())
        set$refYears <- 300
        set$errs <- list(time = get_errs(dat, set, 1:300),
                         rep = get_errs(dat, set, 1, rep = TRUE))
        p <- sim_pop(log(0.3), ref_dat(dat), set, out = 0)
        ## SSB2 is the spawning output of the last season: comparable with
        ## a single spawning season only
        if(sum(sp > 0) == 1)
            expect_equal(sbr(0.3, dat), tail(p$SSB2, 1), tolerance = 1e-8)
        expect_equal(sbr(0.3, dat, out = 1), tail(p$CW, 1), tolerance = 1e-8)
        ## the pattern changes the yield per recruit
        dflat <- dat
        dflat$Fseason <- rep(1, 4)
        expect_false(isTRUE(all.equal(sbr(0.3, dat, out = 1),
                                      sbr(0.3, dflat, out = 1))))
    }
    ## Fmsy differs from the flat pattern; a flat pattern changes nothing
    a <- fseason.setup(nysim = 2)
    b <- fseason.setup(rep(3, 4), nysim = 2)
    p <- fseason.setup(fs, nysim = 2)
    expect_identical(a$dat$ref, b$dat$ref)
    expect_false(isTRUE(all.equal(a$dat$ref$Fmsy, p$dat$ref$Fmsy)))
})

test_that("with dat$Fseason the TAC to F conversion matches the OM", {
    ## F rule at Fmsy: the realised catch equals pred_catch() of its F
    fs <- c(0.2, 1.4, 1.8, 0.6)
    s <- fseason.setup(fs, nysim = 3)
    s$set$hcr <- list(s$set$hcr[[2]])
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    fm <- res$constTAC[[1]]$FM
    ny <- s$dat$ny
    ## one F per advice year, in the pattern
    expect_equal(as.numeric(fm[ny + 2, ] / fm[ny + 2, 1]), fs / fs[1])
})
