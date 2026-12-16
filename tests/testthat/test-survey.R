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

test_that("compositions can be samples of n fish", {
    s <- small.setup(nrep = 2, nysim = 4)
    s$set$hcr <- list(s$set$hcr, def_hcr_ref(consF = 0.1, set. = s$set))
    set <- s$set
    set$sampling <- list(CL = list(n = 150), CA = list(n = 80, theta = 5),
                         IL = list(n = 60), IA = list(n = 50))
    set <- check_set(set)
    dat <- s$dat
    ## without sampling the noise and results are those of before
    set0 <- s$set
    r0 <- run_mse(dat, set0, verbose = FALSE)
    r1 <- run_mse(dat, set, verbose = FALSE)
    expect_equal(r0[[1]][[1]]$TSB, r1[[1]][[1]]$TSB)
    ## no seeds of samples without sampling (`$eS` would partially match eSel)
    expect_null(r0[[1]][[1]]$errs$time[["eS"]])
    expect_length(r1[[1]][[1]]$errs$time[["eS"]], dat$ny + set$nysim)
    o <- r1[[1]][[1]]$obs
    ## every year (history and projection) a sample of n fish
    expect_true(all(rowSums(o$obsCL) == 150))
    expect_true(all(rowSums(o$obsCA) == 80))
    expect_equal(nrow(o$obsCL), dat$nyC + set$nysim)
    expect_true(all(o$obsCL == round(o$obsCL)))
    for(i in seq_along(o$obsIL)){
        il <- o$obsIL[[i]]; ia <- o$obsIA[[i]]
        expect_true(all(rowSums(il) %in% c(0, 60)))
        expect_true(all(rowSums(ia) %in% c(0, 50)))
        ## every survey has compositions in the projection too
        expect_true(any(rownames(il) == as.character(dat$ny + set$nysim)))
        expect_true(any(rownames(ia) == as.character(dat$ny + set$nysim)))
    }
    ## the same samples for all rules (common random numbers)
    expect_equal(r1[[1]][[1]]$obs$obsCL[1:dat$nyC, ], r1[[2]][[1]]$obs$obsCL[1:dat$nyC, ])
    ## the main random stream is not touched: the same seed, the same noise
    expect_equal(r0[[1]][[1]]$errs$time$eR, r1[[1]][[1]]$errs$time$eR)
    ## the samples follow the expected composition
    ex <- r0[[1]][[1]]$obs$obsCL
    p <- colSums(ex) / sum(ex)
    expect_gt(cor(p, colSums(o$obsCL) / sum(o$obsCL)), 0.95)
    ## validation
    expect_error(check_set(list(sampling = list(XL = list(n = 1)))), "CL, CA")
    expect_error(check_set(list(sampling = list(CL = list(n = 0)))), "number of fish")
})

test_that("sample_comp() is multinomial, or overdispersed with theta", {
    x <- c(0, 10, 30, 60)
    a <- sample_comp(x, list(n = 1000, theta = Inf), 1)
    expect_equal(sum(a), 1000); expect_equal(a[1], 0)
    expect_identical(a, sample_comp(x, list(n = 1000, theta = Inf), 1))
    ## the seed of the sample does not change the main stream
    set.seed(9); u1 <- runif(1)
    set.seed(9); sample_comp(x, list(n = 10, theta = Inf), 3); u2 <- runif(1)
    expect_equal(u1, u2)
    ## theta: larger variance of the proportions than multinomial
    v <- function(theta) var(sapply(1:300, function(i)
        sample_comp(x, list(n = 200, theta = theta), i)[4] / 200))
    expect_gt(v(5), 2 * v(Inf))
    expect_equal(sample_comp(c(0, 0), list(n = 5, theta = Inf), 1), c(0, 0))
})

test_that("survey numbers decay with the time since the start of the season (ns > 1)", {
    ## two surveys in season 1 of 4 (at 0 and 0.2 years), no fishing, the
    ## same M at all ages: N(0.2) / N(0) = exp(-0.2 M) at every age
    dat <- stocklist$cod
    dat$ns <- 4; dat$ny <- 3
    dat$FM <- matrix(0, 3, 4)
    dat$Msel <- matrix(1, dat$amax + 1, 4)
    dat$M <- 0.4
    dat$surveyTimes <- c(0, 0.2)
    dat$q <- c(1, 1)
    dat$selI <- list(rep(1, dat$amax + 1), rep(1, dat$amax + 1))
    dat$surveyBeforeAssessment <- c(TRUE, TRUE)
    dat <- check_dat(dat, verbose = FALSE)
    for(before in c(TRUE, FALSE)){
        set <- check_set()
        set$surveyBeforeRec <- before
        pop <- init_pop(dat, set, verbose = FALSE)
        r <- pop$obs$obsIA[[2]][3, 2:10] / pop$obs$obsIA[[1]][3, 2:10]
        expect_equal(unname(r), rep(exp(-0.2 * 0.4), 9), tolerance = 1e-10)
    }
})
