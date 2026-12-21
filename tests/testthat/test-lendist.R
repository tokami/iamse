## The length distribution of the age-season groups (R/lendist.R): exact
## slices of the growth-type groups, spread of the birth date, lengths at the
## survey date

old_plba <- function(LA, cv, mids, bw){
    hi <- mids + bw / 2; lo <- mids - bw / 2; sdl <- LA * rep_len(cv, length(LA))
    pl <- t(vapply(seq_along(LA), function(i) pnorm(hi, LA[i], sdl[i]) - pnorm(lo, LA[i], sdl[i]),
                   numeric(length(mids))))
    pl / rowSums(pl)
}
ld_stock <- function(...){
    d <- test_stock(); d$CVlen <- 0.1; d$ns <- 4; d$ny <- 5; d$binwidth <- 1
    modifyList(d, list(...))
}
mix_of <- function(p, asmax, ng) Reduce(`+`, lapply(seq_len(ng), function(g)
    p[(g - 1) * asmax + seq_len(asmax), , drop = FALSE])) / ng

test_that("one normal per group is unchanged (midpoint nodes, no spawning spread)", {
    for(ng in c(1, 7)){
        dat <- check_dat(ld_stock(ngtg = ng), verbose = FALSE)
        gg <- gtg_groups(ng, dat$CVlen, "midpoint")
        cvw <- if(length(gg$cvw) > 1) rep(gg$cvw, each = dat$asmax) else gg$cvw
        expect_equal(dat$plba, old_plba(dat$LA, cvw, dat$mids, dat$binwidth), tolerance = 1e-14)
        expect_equal(as.numeric(dat$weight),
                     dat$lwa * len_moment(dat$LA, cvw, dat$lwb), tolerance = 1e-14)
    }
})

test_that("exact slices add up to the normal distribution, tails included", {
    dat <- check_dat(ld_stock(ngtg = 21, gtgNodes = "slice"), verbose = FALSE)
    L0 <- dat$Linf * (1 - exp(-dat$K * (as.vector(t(dat$ages)) - dat$t0)))
    mix <- mix_of(dat$plba, dat$asmax, 21)
    ex <- old_plba(L0, dat$CVlen, dat$mids, dat$binwidth)
    expect_lt(max(abs(mix - ex)), 1e-5)
    ## far tail of the youngest group (> 2.5 sd above the mean)
    up <- dat$mids - 0.5 > L0[1] * (1 + 2.5 * dat$CVlen)
    expect_equal(sum(mix[1, up]), sum(ex[1, up]), tolerance = 1e-3)
    ## the mean weight over the groups is that of the normal distribution
    mw <- rowMeans(matrix(as.numeric(dat$weight), dat$asmax))
    expect_equal(mw, dat$lwa * len_moment(L0, dat$CVlen, dat$lwb), tolerance = 1e-5)
})

test_that("the spread of the birth date widens the young fish", {
    d0 <- check_dat(ld_stock(), verbose = FALSE)
    d1 <- check_dat(ld_stock(spawnSD = 0.05), verbose = FALSE)
    sdv <- function(p) { m <- sum(p * d0$mids); sqrt(sum(p * d0$mids^2) - m^2) }
    ## row 4 (age 0.875): the spread is well above the width of a length class
    r <- 4
    slope <- d0$K * (d0$Linf - d0$LA[r])
    expect_equal(sdv(d1$plba[r, ]), sqrt(sdv(d0$plba[r, ])^2 + (slope * 0.05)^2),
                 tolerance = 0.01)
    ## the old fish hardly change
    expect_lt(abs(sdv(d1$plba[d1$asmax - 4, ]) / sdv(d0$plba[d0$asmax - 4, ]) - 1), 0.01)
    expect_error(check_dat(ld_stock(spawnSD = -1), verbose = FALSE), "spawnSD")
    ## with growth-type groups too
    d2 <- check_dat(ld_stock(ngtg = 11, gtgNodes = "slice", spawnSD = 0.05), verbose = FALSE)
    expect_equal(sdv(mix_of(d2$plba, d2$asmax, 11)[r, ]), sdv(d1$plba[r, ]), tolerance = 0.01)
})

test_that("the survey's lengths are those at the survey date", {
    expect_equal(survey_offset(1.5 / 12, 4), 0)
    expect_equal(survey_offset(0, 4), -1 / 8)
    expect_equal(survey_offset(1.5 / 12, 1), 1.5 / 12 - 0.5)
    dat <- check_dat(ld_stock(surveyTimes = c(1.5 / 12, 0.01)), verbose = FALSE)
    expect_null(dat$plbaI[[1]])
    expect_identical(survey_plba(dat, 1), dat$plba)
    ## mean length of the age-season groups at the survey date (rows 5 to
    ## 12: large enough for the length classes of 1 cm)
    r <- 5:12
    age <- as.vector(t(dat$ages))[r] + survey_offset(0.01, 4)
    Ls <- dat$Linf * (1 - exp(-dat$K * (age - dat$t0)))
    expect_equal(as.numeric(survey_plba(dat, 2)[r, ] %*% dat$mids), Ls, tolerance = 0.01)
    ## the survey compositions use them
    s <- check_set()
    p <- init_pop(dat, s, verbose = FALSE)
    expect_true(all(is.finite(p$obs$obsIL[[2]])))
})

test_that("gtgNodes = 'smooth' keeps the numbers of the groups and the normal", {
    n <- 11
    u <- seq(0, 1, length.out = 2001)
    ## each hat has mass 1 (times ngtg), and the hats sum to ngtg
    expect_equal(vapply(seq_len(n), function(g) hat_cdf(1, g, n), 0), rep(1, n))
    expect_equal(rowSums(sapply(seq_len(n), function(g) hat_pdf(u, g, n))), rep(n, length(u)))
    mk <- function(nodes){
        d <- stocklist$cod
        d$ngtg <- 21; d$ns <- 4; d$spawning <- c(1, 0, 0, 0); d$ny <- 2
        d$FM <- matrix(0.05, 2, 4); d$gtgNodes <- nodes
        check_dat(d, verbose = FALSE)
    }
    sl <- mk("slice"); sm <- mk("smooth")
    expect_equal(rowSums(sm$plba), rep(1, nrow(sm$plba)))
    ## equal numbers in the groups: the same composition as the exact slices
    pop <- function(d) Reduce(`+`, lapply(seq_len(21), function(g)
        d$plba[(g - 1) * d$asmax + seq_len(d$asmax), ])) / 21
    expect_lt(max(abs(pop(sm) - pop(sl))), 1e-5)
    ## but a group is spread over its neighbours' slices (wider)
    a <- 10 * sm$asmax + 40
    sdl <- function(d) { p <- d$plba[a, ]; m <- sum(p * d$mids); sqrt(sum(p * d$mids^2) - m^2) }
    expect_gt(sdl(sm), 1.05 * sdl(sl))
})
