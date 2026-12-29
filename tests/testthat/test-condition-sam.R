## A SAM fit to the observations of a simulated stock with a known history

sam.setup <- function(){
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
    o <- pop$obs
    sd <- stockassessment::setup.sam.data(
        surveys = o$obsIA, residual.fleet = o$obsCA,
        prop.mature = o$propMature, stock.mean.weight = o$WAAs,
        catch.mean.weight = o$WAAc, dis.mean.weight = o$WAAc,
        land.mean.weight = o$WAAc, prop.f = o$propFemale,
        prop.m = o$propFemale, natural.mortality = o$obsMAA,
        land.frac = o$landFrac)
    conf <- stockassessment::defcon(sd)
    ## the OM's F at age is separable, so with the default AR(1) correlation
    ## of F between ages rho -> 1: false convergence and a random-effects
    ## Hessian so ill-conditioned (kappa ~ 1e11) that sdreport()'s solve()
    ## fails on some platforms. Independent F deviations: kappa ~ 500.
    conf$corFlag <- 0
    par <- stockassessment::defpar(sd, conf)
    ## SAM's standard errors can be NaN for this short series; not used here
    ## (sam.fit() prints the trace of nlminb() in any case)
    utils::capture.output(fit <- suppressWarnings(
        stockassessment::sam.fit(sd, conf, par, silent = TRUE)))
    list(dat = dat, set = set, pop = pop, fit = fit, Ftrue = Ftrue)
}

test_that("condition_on_sam() fits, and run_mse()'s history reproduces it", {
    skip_if_not_installed("stockassessment")
    skip_if_not_installed("RTMB")
    skip_on_cran()
    s <- sam.setup()
    dat <- s$dat; dat$ref <- NULL
    obs <- get_sam_targets(s$fit, dat, verbose = FALSE)
    expect_length(obs$ssb, dat$ny)
    expect_equal(nrow(obs$faa), dat$ny)

    res <- condition_on_sam(dat, s$set, s$fit, verbose = FALSE)
    expect_s3_class(res, "iamse.cond.sam")
    expect_true(all(res$conv$converged))
    expect_length(res$dat$sel, dat$ny)
    expect_true(res$dat$fixProcs)
    expect_equal(res$dat$startYear, obs$years[1])

    ## the fit follows SAM's spawning biomass (level by R0) and F, and
    ## recovers the true F; the fitted recruitment follows the true one
    expect_lt(sqrt(mean((log(res$ssbs[1, ]) - log(obs$ssb))^2)), 0.1)
    expect_lt(abs(mean(log(res$FM[1, ] / obs$fmax))), log(1.05))
    expect_lt(abs(mean(log(res$FM[1, ] / s$Ftrue))), log(1.15))
    eR <- s$pop$errs$time$eR[1:dat$ny] * s$pop$errs$rep$eR
    eRfit <- res$errs$time[[1]]$eR * res$errs$rep[[1]]$eR
    expect_gt(cor(log(eR), log(eRfit)), 0.9)

    ## init_pop() with the returned errs and FM gives the same history
    d2 <- res$dat
    d2$FM <- matrix(res$FM[1, ] / d2$ns, d2$ny, d2$ns)
    set2 <- s$set
    set2$errs <- list(time = res$errs$time[[1]], rep = res$errs$rep[[1]])
    p2 <- init_pop(d2, set2, verbose = FALSE)
    expect_equal(rowSums(p2$CW), res$cw[1, ], tolerance = 1e-8)
    expect_equal(as.numeric(p2$ESBfinal), res$esb[1, ], tolerance = 1e-8)

    expect_output(print(res), "SAM")
    pdf(NULL); on.exit(grDevices::dev.off())
    expect_null(plot_iamse_conditioning(res))

    ## SAM's process error on survival: SAM's numbers are the survivors of
    ## the year before times the process error
    f <- s$fit; N <- exp(t(f$pl$logN)); ny <- dat$ny; A <- ncol(N)
    Z <- unname(stockassessment::faytable(f) + f$data$natMor)
    k <- 3
    expect_equal(as.numeric(N[-1, k + 1]),
                 as.numeric((N * exp(-Z))[-ny, k] * exp(obs$logNdev[-1, k + 1])))
    expect_equal(as.numeric(N[-1, A]),
                 as.numeric(rowSums((N * exp(-Z))[-ny, A - 1:0]) *
                            exp(obs$logNdev[-1, A])))
    expect_true(all(apply(obs$logNdev[-1, -1], 2, sd) < 1.5 * obs$sdN[-1]))

    resN <- condition_on_sam(dat, s$set, s$fit, survival = TRUE, verbose = FALSE)
    eN <- resN$errs$time[[1]]$eN
    expect_equal(eN[-1, -(1:(min(obs$ages) + 1))],
                 unname(exp(obs$logNdev[-1, -1])))
    expect_null(res$errs$time[[1]]$eN)
    expect_output(print(resN), "survival")
    ## init_pop() reproduces it, and run_mse() continues it with SAM's sd
    d3 <- resN$dat
    d3$FM <- matrix(resN$FM[1, ] / d3$ns, d3$ny, d3$ns)
    set3 <- s$set
    set3$errs <- list(time = resN$errs$time[[1]], rep = resN$errs$rep[[1]])
    p3 <- init_pop(d3, set3, verbose = FALSE)
    expect_equal(rowSums(p3$CW), resN$cw[1, ], tolerance = 1e-8)
    set3$errs <- resN$errs
    set3$noise$time$N <- resN$noiseN
    set3 <- check_set(set3)
    set3$nrep <- 1; set3$nysim <- 3
    set3$hcr <- list(def_hcr_ref(consF = 0.2, set. = set3))
    d3$ref <- data.frame(Fmsy = rep(0.2, ny), Bmsy = 1, MSY = 1)
    e <- run_mse(d3, set3, fest = resN$FM, verbose = FALSE)[[1]][[1]]$errs$time$eN
    expect_equal(e[1:ny, ], eN)
    expect_true(all(e[ny + 1:3, resN$noiseN$sd > 0] != 1))
})

test_that("surv_noise() maps the assessment's ages onto the operating model", {
    dev <- cbind(NA, c(NA, 0.1), c(NA, 0.2))      ## ages 1-3+, 2 years
    obs <- list(ages = 1:3, logNdev = dev, sdN = c(NA, 0.3, 0.4),
                bias.corN = 0, plus = TRUE)
    dat <- check_dat(list(ns = 2, amax = 5, Linf = 50, K = 0.4, M = 0.3, ny = 2),
                     verbose = FALSE)
    x <- surv_noise(obs, dat)
    expect_equal(x$eN, rbind(rep(1, 6), exp(c(0, 0, 0.1, 0.2, 0.2, 0.2))))
    expect_equal(x$noise$sd, c(0, 0, 0.3, 0.4, 0.4, 0.4))
    ## one value for the plus group (ages 3-5)
    set.seed(1)
    e <- mv_noise(50, noise_spec(x$noise, what = "N"), dat)
    expect_equal(e[, 4], e[, 6], tolerance = 1e-5)
    expect_lt(abs(cor(e[, 3], e[, 4])), 0.5)
    ## born in season 2: one year younger (since birth) at the start of a year
    dat$spawning <- c(0, 1)
    expect_equal(surv_noise(obs, dat)$eN[2, ], exp(c(0, 0.1, 0.2, 0.2, 0.2, 0.2)))
})

test_that("faa_sel() maps SAM's ages onto the age-season groups", {
    dat <- check_dat(list(ns = 2, amax = 4, Linf = 50, K = 0.4, M = 0.3),
                     verbose = FALSE)
    faa <- rbind(c(0.1, 0.4, 0.5), c(0.2, 0.2, 0.4))   ## ages 1-3
    sel <- faa_sel(faa, 1:3, dat)
    expect_length(sel, 2)
    expect_equal(sel[[1]], c(0, 0, 0.2, 0.2, 0.8, 0.8, 1, 1, 1, 1))
    expect_equal(faa_sel(faa, 1:3, dat, mean = TRUE)[[1]],
                 c(0, 0, 0.35, 0.35, 0.65, 0.65, 1, 1, 1, 1))
})

test_that("faa_sel() with seasonal F gives the assessment's F at age and season", {
    dat <- check_dat(list(ns = 2, amax = 4, Linf = 50, K = 0.4, M = 0.3,
                          spawning = c(0, 1)), verbose = FALSE)
    ## ages 0-2, 2 years, 2 seasons; age 0 fished only in season 2
    faas <- array(c(0, 0.3, 0.6,  0, 0.5, 0.4,
                    0.2, 0.3, 0.6,  0.1, 0.1, 0.8), c(3, 2, 2))
    faas <- aperm(faas, c(2, 1, 3))          ## years x ages x seasons
    faa <- apply(faas, c(1, 2), sum)
    sel <- faa_sel(faa, 0:2, dat, faas = faas)
    cs <- dat$as2c                           ## spawning in season 2
    a <- pmin(dat$as2a, 3)
    for(y in 1:2){
        Fy <- max(faa[y, ])
        expect_equal(Fy / dat$ns * sel[[y]], faas[cbind(y, a, cs)])
    }
    expect_true(any(unlist(sel) > 1))
    ## annual F as before
    expect_equal(faa_sel(faa, 0:2, dat)[[1]],
                 rep(faa[1, ] / max(faa[1, ]), each = 2)[c(1:6, 5, 6, 5, 6)])
})

test_that("rules print with stockassessment loaded (it has its own print.hcr)", {
    skip_if_not_installed("stockassessment")
    loadNamespace("stockassessment")
    r <- def_hcr_ref(consF = "fmsy", set. = check_set())
    expect_s3_class(r, "iamse.hcr")
    expect_output(print(r), "<HCR> refFmsy")
})
