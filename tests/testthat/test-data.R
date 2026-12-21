test_that("the default historical F peaks at M of the exploited ages", {
    dat <- check_dat(test_stock(), verbose = FALSE)
    Ma <- as.numeric(matrix(dat$Msel[[1]], ncol = dat$ns) %*% dat$M[dat$ny, ])
    sela <- rowMeans(matrix(dat$sel[[1]], ncol = dat$ns))
    ## the smoothed effort shape peaks at ~1.01
    expect_equal(max(rowSums(dat$FM)), sum(Ma * sela) / sum(sela),
                 tolerance = 0.02)

    ## the history no longer drives the stock extinct (it used to end at a
    ## total biomass of ~1)
    set <- zero_noise(check_set())
    set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    pop <- init_pop(dat, set, verbose = FALSE)
    expect_gt(sum(pop$TSB[dat$ny, ]), 0.1 * sum(pop$TSB[1, ]))
})

test_that("stocklist does not set the survey hyperstability", {
    for(st in stocklist){
        expect_false("beta" %in% names(st))
        expect_equal(check_dat(st, verbose = FALSE)$beta, 1)
    }
})

test_that("check_dat sets depletion defaults that est_depletion accepts", {
    dat <- check_dat(test_stock(), verbose = FALSE)
    expect_equal(dat$depl.quant, "Bmsy")
    expect_equal(dat$depl.prob, 0.5)
})

test_that("get_tacs is exported and appends rows", {
    tc <- get_tacs(id. = "a", TAC. = 1, obs. = list(obsI = list(1:3, 1:3)))
    tc <- get_tacs(tc, id. = "a", TAC. = 2, obs. = list(obsI = list(1:3, 1:3)))
    expect_equal(tc$TAC1, c(1, 2))
    expect_true(all(c("sdi.est2", "sdi.sd2") %in% names(tc)))
})

test_that("def_hcr_index rejects an unsupported assessment interval", {
    skip_if_not_installed("spict")
    expect_error(def_hcr_index(id = "r23x", assessmentInterval = 2),
                 "assessmentInterval")
})

test_that("a single M is the average natural mortality of the adults", {
    data("stocklist", package = "iamse", envir = environment())
    for(nm in names(stocklist)){
        st <- stocklist[[nm]]
        dat <- check_dat(st, verbose = FALSE)
        Mg <- dat$M[1, 1] * dat$ns * as_age_season(dat$Msel[[1]])
        expect_equal(adult_mean(Mg, dat$mat), st$M, tolerance = 1e-10, label = nm)
        ## younger fish have a higher M (Gislason), unless M is given at age
        if(is.null(st$Msel)) expect_gt(Mg[1], st$M, label = nm)
        else expect_equal(Mg, rep(st$M, length(Mg)), label = nm)
    }
    ## seasons: the same adult average
    d <- test_stock(); d$ns <- 4
    dat <- check_dat(d, verbose = FALSE)
    Mg <- dat$M[1, ][(seq_len(dat$asmax) - 1) %% 4 + 1] * 4 *
        as_age_season(dat$Msel[[1]])
    expect_equal(adult_mean(Mg, dat$mat), d$M, tolerance = 1e-10)
    ## without M: Gislason M at age as it is, M is its adult average; M is
    ## averaged over the continuous length distribution (constant below 10 cm)
    d <- test_stock(); d$M <- NULL
    dat <- check_dat(d, verbose = FALSE)
    Mg <- dat$M[1, 1] * as_age_season(dat$Msel[[1]])
    expect_equal(Mg, exp(0.55) * dat$K * dat$Linf^1.44 *
                     len_moment(dat$LA, dat$CVlen, -1.61, lmin = 10), tolerance = 1e-10)
    ## close to the average over the length classes, but smooth in age (the
    ## classes are coarse for the young fish)
    Mb <- get_msel(dat$Linf, dat$K, dat$mids, dat$plba, scale = FALSE)[[1]]
    expect_lt(max(abs(Mg / Mb - 1)), 0.06)
    k <- which(dat$LA > 12)
    expect_true(all(diff(Mg[k]) < 0))
    ## the decline slows with age (length grows ever slower): the binned M
    ## jumped up and down around it
    expect_true(all(diff(diff(log(Mg[k]))) > -1e-12))
})

test_that("the Gislason M of the growth-type groups is smooth across the groups", {
    ## exact slices of 21 groups: a young group's lengths span less than one
    ## length class. M at the class midpoints gave neighbouring groups the
    ## same M (plateaus, then steps in their survival); averaged over the
    ## continuous distribution it falls steadily with the group's Linf
    d <- stocklist$cod
    d$ngtg <- 21; d$ns <- 4; d$spawning <- c(1, 0, 0, 0); d$ny <- 2
    d$FM <- matrix(0.05, 2, 4); d$MLinf <- "population"; d$gtgNodes <- "slice"
    dat <- check_dat(d, verbose = FALSE)
    for(a in c(2, 5, 9)){
        m <- dat$Msel[[1]][(0:20) * dat$asmax + a]
        expect_true(all(diff(m) < 0), label = paste("age-season group", a))
    }
})

test_that("pollack Fmsy agrees with a per-recruit calculation", {
    ## with M = 0.282 for the adults, Fmsy was 0.03 when M was applied to
    ## age 0 and scaled down for older fish
    dat <- check_dat(test_stock(), verbose = FALSE)
    r <- est_ref_levels(dat, check_set())$ref[1, ]
    expect_gt(r$Fmsy, 0.2)
    expect_lt(r$Fmsy, 0.5)
})

test_that("the Fmsy search extends its bound and warns when Fmsy is undefined", {
    f <- function(x) -(x - log(30))^2            ## maximum at F = 30
    expect_equal(exp(search_fmsy(f, fmax = 10, fmax.limit = 100)$maximum), 30,
                 tolerance = 1e-3)
    g <- function(x) x                           ## increases throughout
    expect_gt(exp(search_fmsy(g, fmax = 10, fmax.limit = 100)$maximum), 95)
})

test_that("an annual F vector is spread over the seasons", {
    d <- test_stock()
    d$ns <- 2; d$ny <- 10
    d$FM <- seq(0.1, 1, length.out = 10)
    dat <- check_dat(d, verbose = FALSE)
    expect_equal(dim(dat$FM), c(10, 2))
    expect_equal(rowSums(dat$FM), d$FM)
})

test_that("an annual F vector of another length than ny is replaced", {
    d <- test_stock()
    d$ny <- 10
    d$FM <- seq(0.1, 1, length.out = 12)
    expect_output(dat <- check_dat(d, verbose = FALSE), "correct dimensions")
    expect_equal(dim(dat$FM), c(10, 1))
    d$FM <- NULL
    expect_equal(dat$FM, check_dat(d, verbose = FALSE)$FM)
})

test_that("the example species have their own fishing histories", {
    for(nm in c("anchovy", "cod", "roughy")){
        st <- stocklist[[nm]]
        expect_length(st$FM, st$ny)
    }
    expect_equal(vapply(stocklist[c("anchovy", "cod", "roughy")],
                        function(st) st$ny, 1),
                 c(anchovy = 15, cod = 35, roughy = 55))
    for(nm in c("short", "medium", "long")) expect_null(stocklist[[nm]]$FM)
})

test_that("weight at age follows lwb given per year with a single lwa", {
    d <- test_stock()
    d$ny <- 4
    d$lwb <- c(3, 3, 3.1, 3.1)
    dat <- check_dat(d, verbose = FALSE)
    expect_false(anyNA(dat$weight))
    expect_equal(ncol(dat$weight), 4)
    expect_true(all(dat$weight[-1, 3] > dat$weight[-1, 1]))
})

test_that("check_par() extends with the last value and cuts longer vectors", {
    expect_equal(iamse:::check_par(c(1, 2), 4), c(1, 2, 2, 2))
    expect_equal(iamse:::check_par(5, 3), c(5, 5, 5))
    ## values for projection years (add_future()) are not historical
    expect_equal(iamse:::check_par(1:4, 3), 1:3)
})

test_that("the length-based check_dat() pads a short M matrix", {
    d <- test_stock()
    d$ns <- 2
    d$M <- matrix(c(0.1, 0.2, 0.15, 0.25), 2, 2, byrow = TRUE)
    dat <- check_dat(d, verbose = FALSE)
    expect_equal(dim(dat$M), c(dat$ny, 2))
    expect_equal(dat$M[dat$ny, ], c(0.15, 0.25))
    d$M <- matrix(0.1, 2, 3)
    expect_error(check_dat(d, verbose = FALSE), "dimensions")
})

test_that("observation periods longer than the history give a warning", {
    d <- test_stock()
    d$nyC <- d$ny + 5
    expect_warning(dat <- check_dat(d, verbose = FALSE), "nyC")
    expect_equal(dat$nyC, dat$ny)
})

test_that("check_dat() defaults maturity from Linf as fishbase_stock() does", {
    d <- list(Linf = 60, K = 0.3, t0 = -0.2, lwa = 0.01, lwb = 3, M = 0.4)
    dat <- check_dat(d, verbose = FALSE)
    Lm50 <- 10^(0.8979 * log10(60) - 0.0782)
    expect_equal(dat$Lm50, Lm50)
    expect_equal(dat$Lm95, 1.1 * Lm50)
    expect_true(all(is.finite(dat$mat)) && all(is.finite(dat$sel[[1]])))
    ## selectivity follows maturity
    expect_equal(dat$sel[[1]], dat$mat)
    ## a given Lm50 alone gets Lm95 = 1.1 Lm50; Lm95 alone is an error
    expect_equal(check_dat(c(d, Lm50 = 30), verbose = FALSE)$Lm95, 33)
    expect_error(check_dat(c(d, Lm95 = 30), verbose = FALSE), "Lm50")
    ## maturity at age given: no default
    d2 <- c(d, list(mat = c(0, 0, 0.5, rep(1, 8))))
    expect_null(check_dat(d2, verbose = FALSE)$Lm50)
    ## the reference points exist
    dat <- est_ref_levels(dat, check_set(), stochastic = FALSE)
    expect_true(all(is.finite(unlist(dat$ref[dat$ny, ]))))
})

test_that("check_dat(NULL) is a usable generic stock", {
    dat <- check_dat(NULL, verbose = FALSE)
    expect_equal(c(dat$Linf, dat$K, dat$t0, dat$lwa, dat$lwb), c(100, 0.1, -0.1, 0.01, 3))
    expect_true(all(is.finite(dat$weight)) && all(is.finite(dat$mat)) &&
                all(is.finite(dat$sel[[1]])) && all(is.finite(dat$M)))
    dat <- est_ref_levels(dat, check_set(), stochastic = FALSE)
    expect_true(all(is.finite(unlist(dat$ref[dat$ny, ]))))
    ## only Linf given: K and t0 default (failed before, K was not defined)
    expect_equal(check_dat(list(Linf = 50), verbose = FALSE)$K, 0.1)
    ## weight at age without growth: no length-based defaults
    d <- check_dat(list(amax = 3, weight = c(1, 2, 3, 4), mat = c(0, 0.5, 1, 1),
                        sel = c(0, 0.5, 1, 1), M = 0.3), verbose = FALSE)
    expect_null(d$Linf)
    expect_null(d$lwa)
    expect_equal(d$weight, c(1, 2, 3, 4))
})

test_that("dat$MLinf: Gislason M with each group's or the stock's Linf", {
    d <- stocklist$cod
    d$ngtg <- 7; d$ny <- 2; d$FM <- matrix(0.1, 2, 1)
    expect_error(check_dat(modifyList(d, list(MLinf = "age")), verbose = FALSE), "MLinf")
    grp <- check_dat(d, verbose = FALSE)
    pop <- check_dat(modifyList(d, list(MLinf = "population")), verbose = FALSE)
    expect_equal(grp$MLinf, "group")
    ## the group Linf enters as Linf_g^1.44, the same lengths otherwise
    Lg <- rep(grp$Linfgtg, each = grp$asmax)
    rel <- function(dat, f = 1) {
        m <- dat$Msel[[1]] * f
        m / adult_mean(m, dat$mat)
    }
    expect_equal(rel(grp), rel(pop, (Lg / pop$Linf)^1.44), tolerance = 1e-12)
    ## the adult average M is d$M in both
    Ma <- function(dat) dat$ns * dat$M[1, dat$as2s] * dat$Msel[[1]]
    expect_equal(adult_mean(Ma(pop), pop$mat), d$M, tolerance = 1e-10)
    ## at an adult age, M of the fastest vs the slowest group: nearly the same
    ## with the group Linf, by (L_fast / L_slow)^-1.61 with the stock's Linf
    a <- which(grp$as2a == 10)[1]
    fast <- 6 * grp$asmax + a
    r_grp <- Ma(grp)[fast] / Ma(grp)[a]
    r_pop <- Ma(pop)[fast] / Ma(pop)[a]
    expect_gt(r_grp, 0.9)
    expect_lt(r_pop, 0.75)
    expect_equal(r_pop, (grp$LA[fast] / grp$LA[a])^-1.61, tolerance = 0.05)
    ## the same with one group
    d1 <- modifyList(d, list(ngtg = 1))
    expect_equal(check_dat(modifyList(d1, list(MLinf = "population")), verbose = FALSE)$Msel,
                 check_dat(d1, verbose = FALSE)$Msel, tolerance = 1e-12)
})

test_that("dat$Mstep = 'mean' averages Gislason M within the time step", {
    d <- stocklist$cod
    d$ngtg <- 3; d$ny <- 2; d$MLinf <- "population"
    expect_error(check_dat(modifyList(d, list(Mstep = "end")), verbose = FALSE), "Mstep")
    cum_m <- function(ns, ms){
        x <- modifyList(d, list(ns = ns, Mstep = ms, FM = matrix(0.05 / ns, 2, ns)))
        x <- check_dat(x, verbose = FALSE)
        expect_equal(x$Mstep, ms)
        Ma <- x$ns * x$M[1, x$as2s] * x$Msel[[1]]
        ## cumulative M of group 2 to the end of age 0 and age 2
        ix <- x$asmax + seq_len(x$asmax)
        cm <- cumsum(Ma[ix] / ns)
        c(cm[ns], cm[3 * ns])
    }
    q_mid <- cum_m(4, "mid"); q_mean <- cum_m(4, "mean"); y_mean <- cum_m(12, "mean")
    ## the default is the M at the mid-step length; "mean" is larger for the
    ## young fish (M convex in length) and does not depend on the time step
    expect_equal(check_dat(modifyList(d, list(ns = 4, FM = matrix(0.0125, 2, 4))),
                           verbose = FALSE)$Mstep, "mid")
    expect_gt(q_mean[1], q_mid[1])
    expect_equal(q_mean, y_mean, tolerance = 2e-3)
    expect_gt(abs(q_mid[1] - y_mean[1]) / y_mean[1], 4 * abs(q_mean[1] - y_mean[1]) / y_mean[1])
    ## the adult average is still dat$M
    x <- check_dat(modifyList(d, list(ns = 4, Mstep = "mean", FM = matrix(0.0125, 2, 4))),
                   verbose = FALSE)
    expect_equal(adult_mean(x$ns * x$M[1, x$as2s] * x$Msel[[1]], x$mat), d$M, tolerance = 1e-10)
})
