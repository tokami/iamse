## get_leslie_r(): Euler-Lotka on the age-season groups

test_that("get_leslie_r() is the eigenvalue of an annual Leslie matrix with plus group", {
    d <- test_stock()
    d$ns <- 1
    d$fecun <- 2
    dat <- check_dat(d, verbose = FALSE)
    A <- dat$asmax
    MAA <- dat$M[nrow(dat$M), ] * dat$Msel[[1]]
    s <- exp(-MAA)
    f <- dat$weight * spawn_mat(dat) * fecun_of(dat)
    nper <- init_dist_r(MAA, FM = 0, 1, A, 1, 1, 1)
    alpha <- 4 * dat$h / ((1 - dat$h) * sum(nper * f))
    ## state: numbers at the start of the year, group 1 = this year's recruits,
    ## which come from this year's spawning output of the older groups (as in
    ## get_ssb0(), the recruits do not spawn in their first season)
    L <- matrix(0, A, A)
    for(k in 2:A) L[k, k - 1] <- s[k - 1]
    L[A, A] <- s[A]
    L[1, ] <- alpha * colSums(f[2:A] * L[2:A, , drop = FALSE])
    lambda <- max(Re(eigen(L, only.values = TRUE)$values))
    expect_equal(get_leslie_r(dat)$r, log(lambda), tolerance = 1e-8)
})

test_that("get_leslie_r() gives r = 0 at the replacement steepness, and uses fecundity", {
    d <- test_stock()
    d$h <- 0.2
    for(ns in c(1, 4)){
        d$ns <- ns
        expect_equal(get_leslie_r(check_dat(d, verbose = FALSE))$r, 0,
                     tolerance = 1e-10)
    }
    ## r is the growth at low density: a constant fecundity cancels with the
    ## unfished spawning output, fecundity increasing with age does not
    d <- test_stock()
    d1 <- check_dat(d, verbose = FALSE)
    d$fecun <- 3
    expect_equal(get_leslie_r(check_dat(d, verbose = FALSE))$r,
                 get_leslie_r(d1)$r)
    d$fecun <- seq_len(d1$amax + 1)
    r2 <- get_leslie_r(check_dat(d, verbose = FALSE))
    expect_gt(r2$gt, get_leslie_r(d1)$gt)
    ## steeper stock-recruitment: faster growth
    d <- test_stock(); d$h <- 0.9
    expect_gt(get_leslie_r(check_dat(d, verbose = FALSE))$r, get_leslie_r(d1)$r)
    d <- test_stock(); d$SR <- "average"
    expect_true(is.na(get_leslie_r(check_dat(d, verbose = FALSE))$r))
})
