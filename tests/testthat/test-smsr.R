## An smsR fit to the observations of a simulated stock with a known history

smsr.setup <- function(){
    d0 <- test_stock()
    d0$ny <- 30
    dat <- check_dat(d0, verbose = FALSE)
    set <- check_set()
    set$seed <- 1
    set$recordLast <- 1
    set$noise$time$R <- c(0.5, 0.3, 1)
    set$noise$time$CmvA <- c(0.1, 0, 1)
    set$noise$time$ImvA <- c(0.2, 0, 1)
    dat <- est_ref_levels(dat, set, stochastic = FALSE)
    Ftrue <- dat$ref$Fmsy[1] * c(seq(0.3, 1.8, length.out = 18),
                                 seq(1.7, 0.9, length.out = 12))
    dat$FM <- matrix(Ftrue / dat$ns, dat$ny, dat$ns)
    set.seed(3)
    pop <- init_pop(dat, set, verbose = FALSE)
    df <- smsr_data(pop$obs)
    fit <- suppressWarnings(suppressMessages(
        smsR::runAssessment(df, smsR::getParms(df), silent = TRUE)))
    list(dat = dat, set = set, pop = pop, df = df, fit = fit, Ftrue = Ftrue)
}

test_that("smsr_data() turns the observations into smsR's input", {
    skip_if_not_installed("smsR")
    dat <- check_dat(test_stock(), verbose = FALSE)
    set <- check_set()
    set$seed <- 1
    dat$FM <- matrix(0.3 / dat$ns, dat$ny, dat$ns)
    o <- init_pop(dat, set, verbose = FALSE)$obs
    df <- smsr_data(o)
    expect_equal(df$nyears, dat$ny)
    expect_equal(df$nseason, 1)
    expect_equal(df$nsurvey, length(o$obsIA))
    expect_equal(as.numeric(df$Catchobs[, 5, 1]), as.numeric(o$obsCA[5, ]))
    expect_equal(as.numeric(df$Surveyobs[, 5, 2]), as.numeric(o$obsIA[[2]][5, ]))
    expect_equal(as.numeric(df$west[, 5, 1]), as.numeric(o$WAAs[5, ]))
    ## a survey year beyond the catch years is dropped
    o2 <- o
    o2$obsIA[[1]] <- rbind(o$obsIA[[1]], "51" = o$obsIA[[1]][50, ])
    expect_equal(smsr_data(o2)$Surveyobs, df$Surveyobs)
    ## conf overrides the defaults
    expect_equal(smsr_data(o, conf = list(Fmaxage = 5))$Fmaxage, 5)
    ## list elements are replaced, not merged; NULL gives smsR's default
    sd <- list(c(0, 1, 2), c(1, 2, 3))[seq_along(o$obsIA)]
    ## (smsR adjusts the groups to the ages of a survey)
    expect_equal(smsr_data(o, conf = list(surveySD = sd))$surveySD[[1]], c(0, 1, 2))
})

test_that("smsR fits the simulated stock; targets and conditioning", {
    skip_if_not_installed("smsR")
    skip_if_not_installed("RTMB")
    skip_on_cran()
    s <- smsr.setup()
    expect_equal(s$fit$opt$convergence, 0)

    dat <- s$dat; dat$ref <- NULL
    obs <- get_smsr_targets(s$fit, dat, verbose = FALSE)
    expect_length(obs$ssb, dat$ny)
    expect_equal(dim(obs$faa), c(dat$ny, dat$amax + 1))
    ## smsR recovers the truth of the operating model
    expect_lt(abs(mean(log(obs$ssb / s$pop$SSB[, 1]))), log(1.1))
    expect_lt(abs(mean(log(obs$fmax / s$Ftrue))), log(1.1))
    expect_gt(cor(obs$logR, log(as.numeric(s$pop$rec))), 0.95)

    res <- condition_on_smsr(dat, s$set, s$fit, verbose = FALSE)
    expect_s3_class(res, c("iamse.cond.smsr", "iamse.cond.age", "iamse.cond"))
    expect_true(all(res$conv$converged))
    expect_length(res$dat$sel, dat$ny)
    expect_lt(sqrt(mean((log(res$ssbs[1, ]) - log(obs$ssb))^2)), 0.1)
    expect_lt(abs(mean(log(res$FM[1, ] / obs$fmax))), log(1.05))
    expect_lt(abs(mean(log(res$FM[1, ] / s$Ftrue))), log(1.15))

    ## init_pop() with the returned errs and FM gives the same history
    d2 <- res$dat
    d2$FM <- matrix(res$FM[1, ] / d2$ns, d2$ny, d2$ns)
    set2 <- s$set
    set2$errs <- list(time = res$errs$time[[1]], rep = res$errs$rep[[1]])
    p2 <- init_pop(d2, set2, verbose = FALSE)
    expect_equal(rowSums(p2$CW), res$cw[1, ], tolerance = 1e-8)

    expect_output(print(res), "smsR")
    pdf(NULL); on.exit(grDevices::dev.off())
    expect_null(plot_iamse_conditioning(res))
})

test_that("smsr_forecast(): status quo, F target and escapement", {
    skip_if_not_installed("smsR")
    skip_on_cran()
    s <- smsr.setup()
    sq <- smsr_forecast(s$fit, "sq")
    expect_true(is.finite(sq$TAC) && sq$TAC > 0)
    f0 <- smsr_forecast(s$fit, "f", Ftarget = 0)
    expect_equal(f0$TAC, 0)
    ## the status quo is the F target at the last year's largest F at age
    f1 <- smsr_forecast(s$fit, "f", Ftarget = sq$F)
    expect_equal(f1$TAC, sq$TAC, tolerance = 1e-8)
    ## escapement: the SSB of the following year meets the target
    es <- smsr_forecast(s$fit, "escape", Btarget = 0.9 * f0$SSB)
    expect_equal(es$SSB, 0.9 * f0$SSB, tolerance = 1e-3)
})

test_that("def_hcr_smsr() gives advice in run_mse() and falls back", {
    skip_if_not_installed("smsR")
    skip_on_cran()
    expect_error(def_hcr_smsr(rule = "f"), "Ftarget")
    expect_error(def_hcr_smsr(rule = "escape"), "Btarget")
    r <- def_hcr_smsr(rule = "f", Ftarget = 0.2)
    expect_s3_class(r, "iamse.hcr")
    expect_equal(attr(r, "id"), "smsr")

    dat <- check_dat(test_stock(), verbose = FALSE)
    set <- check_set()
    set$seed <- 1
    set$nysim <- 2
    set$nrep <- 1
    set$noise$time$CmvA <- c(0.1, 0, 1)
    set$noise$time$ImvA <- c(0.2, 0, 1)
    dat <- est_ref_levels(dat, set, stochastic = FALSE)
    set$hcr <- list(def_hcr_smsr(rule = "f", Ftarget = dat$ref$Fmsy[1]))
    mse <- suppressWarnings(run_mse(dat, set, verbose = FALSE))
    tacs <- mse[["smsr"]][[1]]$tacs
    expect_true(all(tacs$conv))
    expect_true(all(is.finite(tacs$TAC1) & tacs$TAC1 > 0))

    ## a failing fit falls back to the constant catch rule
    bad <- def_hcr_smsr(conf = list(ages = 0:3))
    o <- init_pop(within(dat, FM <- matrix(0.1, ny, ns)), set, verbose = FALSE)$obs
    tb <- bad(o, pars = list(ffmsy = 1, bbmsy = 1))
    expect_false(tb$conv[1])
    expect_true(is.finite(tb$TAC1[1]))
})


## ---- seasonal smsR ------------------------------------------------------

smsr.seas <- function(spawning = c(0, 1), ny = 30){
    d0 <- test_stock()
    d0$ny <- ny
    d0$ns <- 2
    d0$catchSeasons <- 2
    d0$spawning <- spawning
    dat <- check_dat(d0, verbose = FALSE)
    set <- check_set()
    set$seed <- 1
    set$noise$time$R <- c(0.5, 0.3, 1)
    set$noise$time$CmvA <- c(0.1, 0, 1)
    set$noise$time$ImvA <- c(0.2, 0, 1)
    dat <- est_ref_levels(dat, set, stochastic = FALSE)
    Ftrue <- dat$ref$Fmsy[1] * c(seq(0.3, 1.8, length.out = 18),
                                 seq(1.7, 0.9, length.out = ny - 18))
    dat$FM <- matrix(Ftrue / dat$ns, dat$ny, dat$ns)
    set.seed(3)
    pop <- init_pop(dat, set, verbose = FALSE)
    list(dat = dat, set = set, pop = pop, Ftrue = Ftrue)
}

test_that("smsr_data() builds a seasonal model; ages before recruitment move up", {
    skip_if_not_installed("smsR")
    s <- smsr.seas(spawning = c(0, 1), ny = 20)
    o <- s$pop$obs
    df <- smsr_data(o)
    na <- ncol(o$obsCA)
    expect_equal(df$nseason, 2)
    expect_equal(df$recseason, 2)
    expect_equal(dim(df$Catchobs), c(na, 20, 2))
    ## surveys at 1/12 and 7/12 of the year: seasons 1 and 2
    expect_equal(as.numeric(df$surveySeason), c(1, 2))
    ## season 2 (recruitment) as observed
    expect_equal(as.numeric(df$Catchobs[, 5, 2]), as.numeric(o$obsCAS[[2]][5, ]))
    ## season 1, before recruitment: one age up, the plus group the last two,
    ## no age 0
    x <- as.numeric(o$obsCAS[[1]][5, ])
    expect_equal(as.numeric(df$Catchobs[, 5, 1]),
                 c(-1, x[1:(na - 2)], x[na - 1] + x[na]))
    expect_equal(as.numeric(df$west[-1, 5, 1]),
                 as.numeric(c(o$WAAsS[[1]][5, 1:(na - 2)], o$WAAsS[[1]][5, na])))
    ## the annual model is still available
    expect_equal(smsr_data(o, seasonal = FALSE)$nseason, 1)
    ## data lag: the catch of the last year only up to season endFseason
    dl <- smsr_data(o, conf = list(endFseason = 1))
    expect_true(all(dl$Catchobs[, 20, 2] == -1))
    expect_equal(dl$Catchobs[, -20, ], df$Catchobs[, -20, ])
    expect_equal(dl$Catchobs[, 20, 1], df$Catchobs[, 20, 1])
    expect_equal(unname(dl$nocatch[20, ]), c(1, 0))
    expect_true(all(dl$nocatch[-20, ] == 1))
    expect_equal(dl$endFseason, 1)
    expect_error(smsr_data(o, conf = list(endFseason = 3)), "endFseason")
    expect_error(def_hcr_smsr(parms.fun = 1), "parms.fun")
})

test_that("smsr_data() collapses the oldest ages into a plus group", {
    skip_if_not_installed("smsR")
    s <- smsr.seas(spawning = c(0, 1), ny = 20)
    o <- s$pop$obs
    full <- smsr_data(o)
    na <- dim(full$Catchobs)[1]
    pg <- 3
    df <- smsr_data(o, plusgroup = pg)
    i <- seq_len(pg)               ## ages 0 to pg - 1
    ip <- (pg + 1):na              ## ages of the plus group
    expect_equal(as.numeric(df$age), 0:pg)
    expect_equal(dim(df$Catchobs), c(pg + 1, 20, 2))
    pos <- function(x) pmax(x, 0)
    ## numbers: the plus group is the sum, the other ages unchanged
    expect_equal(df$Catchobs[i, , ], full$Catchobs[i, , ])
    expect_equal(df$Catchobs[pg + 1, , ], apply(pos(full$Catchobs[ip, , ]), 2:3, sum))
    expect_equal(df$Surveyobs[pg + 1, 5, 1], sum(pos(full$Surveyobs[ip, 5, 1])))
    ## catch weight: weighted by the catch numbers, so the catch biomass of
    ## the plus group is kept
    w <- pos(full$Catchobs[ip, 5, 2])
    expect_equal(df$weca[pg + 1, 5, 2], sum(full$weca[ip, 5, 2] * w) / sum(w))
    yy <- seq_len(20)  ## smsR adds a year to the weights
    expect_equal(sum(pos(df$Catchobs) * df$weca[, yy, ]),
                 sum(pos(full$Catchobs) * full$weca[, yy, ]))
    ## no change at the oldest age; errors
    expect_equal(smsr_data(o, plusgroup = na - 1)$Catchobs, full$Catchobs)
    expect_error(smsr_data(o, plusgroup = na), "older")
    expect_error(smsr_data(o, plusgroup = 1), "at least 2")
    expect_error(def_hcr_smsr(plusgroup = 2.5), "at least 2")
    ## annual model
    expect_equal(dim(smsr_data(o, seasonal = FALSE, plusgroup = pg)$Catchobs),
                 c(pg + 1, 20, 1))
})

test_that("a seasonal smsR fit recovers the truth; seasonal forecast", {
    skip_if_not_installed("smsR")
    skip_on_cran()
    s <- smsr.seas(spawning = c(0, 1))
    df <- smsr_data(s$pop$obs)
    fit <- suppressWarnings(suppressMessages(
        smsR::runAssessment(df, smsR::getParms(df), silent = TRUE)))
    expect_true(smsr_converged(fit))
    dat <- s$dat; dat$ref <- NULL
    obs <- get_smsr_targets(fit, dat, verbose = FALSE)
    expect_equal(obs$nseason, 2)
    expect_lt(abs(mean(log(obs$ssb / s$pop$SSB[, 1]))), log(1.1))
    expect_lt(abs(mean(log(obs$fmax / s$Ftrue))), log(1.1))
    expect_gt(cor(log(obs$fmax), log(s$Ftrue)), 0.98)

    sq <- smsr_forecast(fit, "sq")
    expect_true(is.finite(sq$TAC) && sq$TAC > 0)
    expect_equal(smsr_forecast(fit, "f", Ftarget = sq$F)$TAC, sq$TAC, tolerance = 1e-8)
    expect_equal(smsr_forecast(fit, "f", Ftarget = 0)$TAC, 0)

    ## F as Fbar over Fbarage: the status quo is the F target at the last
    ## year's Fbar; the escapement F is capped in Fbar
    df <- fit$dat
    sv <- summary(fit$reps)
    lf <- sv[rownames(sv) == "logF0", 1]
    fs <- exp(lf); fs[lf == 0] <- 0
    fa <- rowSums(array(fs, c(df$nage, df$nyears, df$nseason))[, df$nyears, ])
    fa[df$age < df$Fminage] <- 0
    fbar <- mean(fa[df$age >= df$Fbarage[1] & df$age <= df$Fbarage[2]])
    sqb <- smsr_forecast(fit, "sq", Fscale = "fbar")
    expect_equal(sqb$F, fbar)
    expect_equal(sqb$TAC, sq$TAC)
    expect_equal(smsr_forecast(fit, "f", Ftarget = fbar, Fscale = "fbar")$TAC, sq$TAC,
                 tolerance = 1e-8)
    f0 <- smsr_forecast(fit, "f", Ftarget = 0)
    es <- smsr_forecast(fit, "escape", Btarget = 0.5 * f0$SSB, Fcap = 0.5 * fbar,
                        Fscale = "fbar")
    expect_lte(es$F, 0.5 * fbar + 1e-6)
    ## recruitment years relative to the last assessment year
    ly <- df$years[df$nyears]
    expect_equal(smsr_forecast(fit, "sq", rec.years = -3:-1)$TAC,
                 smsr_forecast(fit, "sq", rec.years = ly - 3:1)$TAC)
    expect_error(smsr_forecast(fit, "sq", rec.years = 1800), "rec.years")
    ## catch weights of the forecast: the mean of the last years
    fit3 <- fit
    fit3$dat$weca[, df$nyears + 1, ] <-
        apply(df$weca[, df$nyears - 2:0, , drop = FALSE], c(1, 3), mean)
    expect_equal(smsr_forecast(fit, "sq", weca.years = 3)$TAC,
                 smsr_forecast(fit3, "sq")$TAC)
})

test_that("def_hcr_smsr() fits the seasonal model in run_mse()", {
    skip_if_not_installed("smsR")
    skip_on_cran()
    s <- smsr.seas(spawning = c(1, 0), ny = 25)
    set <- s$set
    set$nysim <- 2
    set$nrep <- 1
    set$hcr <- list(def_hcr_smsr(rule = "f", Ftarget = s$dat$ref$Fmsy[1]))
    mse <- suppressWarnings(run_mse(s$dat, set, verbose = FALSE))
    tacs <- mse[["smsr"]][[1]]$tacs
    expect_true(all(tacs$conv))
    expect_true(all(is.finite(tacs$TAC1) & tacs$TAC1 > 0))
})
