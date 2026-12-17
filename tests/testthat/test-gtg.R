## Growth-type groups: the stock they describe

test_that("gtg_groups() keeps the mean and the CV of Linf", {
    for(n in c(3, 9, 25)){
        g <- gtg_groups(n, 0.12)
        expect_equal(mean(g$mult), 1)
        ## variance between groups + within = CV^2
        expect_equal(mean((g$mult - 1)^2) + g$cvw^2, 0.12^2)
    }
    expect_equal(gtg_groups(1, 0.1)$cvw, 0.1)
    expect_error(gtg_groups(25, 0.5), "too large")
})

test_that("ageing and recruitment work group by group", {
    N <- c(0, 1, 2, 3, 0, 10, 20, 30)
    expect_equal(age_naas(N, 4, 1), c(0, 0, 1, 5, 0, 0, 10, 50))
    expect_equal(rec_naas(rep(0, 8), 6, 4, 1), c(3, 0, 0, 0, 3, 0, 0, 0))
    expect_equal(age_naas(N[1:4], 4, 1), c(0, 0, 1, 5))
    expect_equal(gtg_mean(1:8, 4), c(3, 4, 5, 6))
})

test_that("check_dat() stacks the processes over the growth-type groups", {
    d <- test_stock(); d$CVlen <- 0.1
    d1 <- check_dat(d, verbose = FALSE)
    d$ngtg <- 7
    d7 <- check_dat(d, verbose = FALSE)
    n <- d7$asmax
    expect_equal(d7$ngtg, 7)
    for(nm in c("weight", "weightF", "mat", "matw", "LA", "as2a", "as2s"))
        expect_length(d7[[nm]], 7 * n)
    expect_length(d7$sel[[1]], 7 * n); expect_length(d7$Msel[[1]], 7 * n)
    expect_equal(nrow(d7$plba), 7 * n)
    ## the fast growers are larger and heavier at age
    w <- matrix(d7$weight, n)
    expect_true(all(w[-1, 7] > w[-1, 1]))
    ## the groups together have the stock's mean weight at age
    expect_equal(gtg_mean(d7$weight, n), d1$weight, tolerance = 1e-3)
    ## and the CV of length at age of CVlen
    L <- matrix(d7$LA, n)
    sdL <- sqrt(rowMeans((L - rowMeans(L))^2) + (rowMeans(L) * d7$CVgtg)^2)
    expect_equal(sdL / rowMeans(L), rep(0.1, n), tolerance = 1e-10)
    ## re-checking keeps the stock
    expect_equal(check_dat(d7, verbose = FALSE)$weight, d7$weight)
    ## inputs at age of one group are used for all
    d$Msel <- rep(1, n); d$fecun <- seq(1, 2, length.out = n)
    d7b <- check_dat(d, verbose = FALSE)
    expect_equal(d7b$Msel[[1]], rep(1, 7 * n))
    expect_equal(d7b$fecun, rep(seq(1, 2, length.out = n), 7))
    ## without growth parameters
    expect_error(check_dat(list(amax = 5, ngtg = 3, weight = 1:6, mat = 1, sel = 1,
                                Msel = 1, M = 0.2), verbose = FALSE), "growth")
    expect_error(check_dat(list(ngtg = 0), verbose = FALSE), "positive integer")
})

test_that("length-selective fishing removes the fast growers (Lee's phenomenon)", {
    d <- test_stock(); d$CVlen <- 0.15; d$ngtg <- 11; d$ny <- 30
    d$Ls50 <- 0.6 * d$Linf; d$Ls95 <- 0.7 * d$Linf
    d$Msel <- rep(1, d$amax + 1)
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set(); set$burnin <- 0
    set$errs <- list(time = get_errs(dat, set, 1:30), rep = get_errs(dat, set, 1, rep = TRUE))
    len.at.age <- function(f){
        dat$FM <- matrix(f, 30, 1)
        ip <- init_pop(dat, set, verbose = FALSE)
        N <- matrix(ip$lastNAA, dat$asmax)     ## age x group, end of history
        L <- matrix(dat$LA, dat$asmax)
        rowSums(N * L) / rowSums(N)
    }
    l0 <- len.at.age(0); l1 <- len.at.age(1.5)
    ## unfished: the groups keep their proportions
    expect_equal(l0[-1], gtg_mean(dat$LA, dat$asmax)[-1], tolerance = 1e-8)
    ## fished: the survivors of the selected ages are smaller
    old <- (dat$amax - 3):(dat$amax + 1)
    expect_true(all(l1[old] < l0[old] * 0.98))
    ## the catch at length comes from the groups' own lengths
    expect_true(is.matrix(dat$plba))
})

test_that("reference points with growth-type groups", {
    d <- test_stock(); d$CVlen <- 0.1; d$Msel <- rep(1, d$amax + 1)
    set <- check_set(); set$refN <- 1; set$refYears <- 300
    r1 <- est_ref_levels(check_dat(d, verbose = FALSE), set, ncores = 1)$ref[1, ]
    d$ngtg <- 9
    r9 <- est_ref_levels(check_dat(d, verbose = FALSE), set, ncores = 1)$ref[1, ]
    ## unfished: the same biomass (mean weight at age is the same)
    expect_equal(r9$B0, r1$B0, tolerance = 1e-3)
    ## size-selective F removes the fast growers: a lower Fmsy
    expect_lt(r9$Fmsy, r1$Fmsy)
    expect_true(is.finite(get_leslie_r(check_dat(d, verbose = FALSE))$r))
})

test_that("gtgNodes = 'slice' keeps the CV and the tails of the normal", {
    for(n in c(3, 7, 21)){
        g <- gtg_groups(n, 0.1, "slice")
        expect_length(g$cvw, n)
        expect_equal(mean(g$mult), 1, tolerance = 1e-12)
        ## total variance of length relative to Linf: between + within groups
        expect_equal(mean((g$mult - 1)^2) + mean((g$cvw * g$mult)^2), 0.1^2, tolerance = 1e-10)
    }
    ## the mixture's upper tail at 2.8 sd is closer to the normal's than with
    ## the midpoints
    tail_p <- function(g) mean(stats::pnorm(1.28, g$mult, g$mult * g$cvw, lower.tail = FALSE))
    p_norm <- stats::pnorm(2.8, lower.tail = FALSE)
    expect_lt(abs(tail_p(gtg_groups(7, 0.1, "slice")) / p_norm - 1),
              abs(tail_p(gtg_groups(7, 0.1)) / p_norm - 1))
    d <- stocklist$cod; d$ny <- 2; d$ngtg <- 7; d$FM <- matrix(0.1, 2, 1)
    expect_error(check_dat(modifyList(d, list(gtgNodes = "x")), verbose = FALSE), "gtgNodes")
    ds <- check_dat(modifyList(d, list(gtgNodes = "slice")), verbose = FALSE)
    expect_length(ds$CVgtg, 7)
    expect_equal(rowSums(ds$plba), rep(1, nrow(ds$plba)), tolerance = 1e-12)
    expect_equal(check_dat(d, verbose = FALSE)$gtgNodes, "midpoint")
})
