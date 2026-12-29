## Advice given in a later season (set$assessmentTiming > 1) covers one year
## from that season. It used to fail with "subscript out of bounds".
timing.setup <- function(timing, nysim = 4){
    d <- list(Linf = 15, K = 0.6, t0 = -0.5, amax = 5, M = 0.9, Lm50 = 9,
              Lm95 = 11, Ls50 = 8, Ls95 = 10, lwa = 0.006, lwb = 3.1, h = 0.7,
              R0 = 1e9, ny = 20, CVlen = 0.1, binwidth = 0.5, ns = 4)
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
    set$refN <- 20                     ## the default (1000) takes minutes
    dat <- est_ref_levels(dat, set)
    constTAC <- hcr(function(obs, tacs = NULL, pars = NULL)
        get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 5e8, obs. = obs),
        id = "constTAC")
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set), constTAC)
    list(dat = dat, set = set)
}

test_that("a TAC is taken over the year starting in the advice season", {
    for(k in c(1, 3)){
        s <- timing.setup(k)
        res <- run_mse(s$dat, s$set, verbose = FALSE)
        ny <- s$dat$ny
        cw <- as.numeric(t(res$constTAC[[1]]$CW))
        first <- ny * 4 + k               ## first season under the advice
        nper <- s$set$nysim - 1            ## complete advice years
        per <- sapply(seq_len(nper) - 1, function(j) sum(cw[first + 4 * j + 0:3]))
        ## not exact: next year's recruitment is unknown when the TAC is
        ## converted to F
        expect_equal(per, rep(5e8, nper), tolerance = 0.02)
    }
})

test_that("reference F applies from the advice season on", {
    s <- timing.setup(3, nysim = 3)
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    fm <- res$refFmsy[[1]]$FM
    ny <- s$dat$ny
    fq <- s$dat$ref$Fmsy[1] / 4
    ## before the first advice: the seasonal F of the last historical year
    expect_equal(fm[ny + 1, 1:2], s$dat$FM[ny, 1:2])
    expect_equal(fm[ny + 1, 3:4], rep(fq, 2))
    expect_equal(as.numeric(fm[(ny + 2):(ny + 3), ]), rep(fq, 8))
})

test_that("an invalid assessment timing is rejected", {
    s <- timing.setup(1, nysim = 2)
    s$set$assessmentTiming <- 5
    expect_error(run_mse(s$dat, s$set, verbose = FALSE), "assessmentTiming")
})
