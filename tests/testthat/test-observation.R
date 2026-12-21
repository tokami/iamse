## Observation models: calendar seasons, the trawl survey, ageing error

test_that("F and M are by calendar season with spawning in another season", {
    d <- test_stock(); d$CVlen <- 0.1; d$ns <- 4; d$ny <- 10; d$spawning <- c(0, 0, 1, 0)
    d$FM <- matrix(c(0.4, 0, 0, 0), 10, 4, byrow = TRUE)
    dat <- check_dat(d, verbose = FALSE)
    p <- init_pop(dat, check_set(), verbose = FALSE)
    expect_gt(sum(p$CW[, 1]), 0)
    expect_equal(sum(p$CW[, 2:4]), 0)
    ## data lists from before dat$as2c: the season since birth
    dat$as2c <- NULL
    expect_identical(as2c_of(dat), dat$as2s)
})

test_that("the ageing error matrix", {
    A <- age_error_matrix(0.4, 6)
    expect_equal(rowSums(A), rep(1, 6))
    expect_equal(A[3, 2], A[3, 4])
    expect_identical(age_error_matrix(0, 3), diag(3))
    M <- matrix(c(0.8, 0.2, 0.1, 0.9), 2, byrow = TRUE)
    expect_equal(age_error_matrix(M, 2), M)
    expect_error(age_error_matrix(M, 3), "3 x 3")
    expect_error(check_set(list(ageError = -1)), "ageError")
})

test_that("ageing error reads the age compositions", {
    d <- test_stock(); d$CVlen <- 0.1; d$ny <- 10
    dat <- check_dat(d, verbose = FALSE)
    s <- check_set()
    set.seed(1); p0 <- init_pop(dat, s, verbose = FALSE)
    s$ageError <- 0.5
    set.seed(1); p1 <- init_pop(dat, s, verbose = FALSE)
    A <- age_error_matrix(0.5, ncol(p0$obs$obsCA))
    expect_equal(unname(p1$obs$obsCA), unname(p0$obs$obsCA %*% A))
    expect_equal(unname(p1$obs$obsIA[[1]]), unname(p0$obs$obsIA[[1]] %*% A), ignore_attr = TRUE)
    expect_equal(rowSums(p1$obs$obsCA), rowSums(p0$obs$obsCA))
})

test_that("the trawl survey is unbiased and reproducible", {
    mids <- seq(0.5, 99.5, 1)
    x <- 50 * dnorm(mids, 40, 12)
    spec <- survey_spec(list(type = "survey", nhaul = 4000, sdHaul = 1, pPres = 0.7,
                             sdSeg = 0.5, L50 = 20, L95 = 30, Ldome = 60, wdome = 30,
                             Lall = 50, nsub = 30, qh = 2))
    r <- sample_survey(x, mids, spec, 42)
    ex <- x * survey_gear_sel(mids, spec)
    ## the CPUE is unbiased (no year effect)
    expect_equal(sum(r$cpue), sum(ex), tolerance = 0.03)
    expect_equal(sum(r$cpue * mids) / sum(r$cpue), sum(ex * mids) / sum(ex), tolerance = 0.01)
    ## at most nsub small fish measured per haul
    expect_lte(sum(r$measured[mids < 50]), 30 * 4000)
    expect_identical(sample_survey(x, mids, spec, 42), r)
    expect_error(survey_spec(list(type = "survey", nhaul = 0)), "nhaul")
    expect_error(survey_spec(list(type = "survey", foo = 1)), "foo")
})

test_that("set$sampling$IL with type = \"survey\" in the operating model", {
    d <- test_stock(); d$CVlen <- 0.1; d$ny <- 10; d$binwidth <- 1
    dat <- check_dat(d, verbose = FALSE)
    s <- check_set()
    s$noise$time$ImvL <- c(0, 0, 0)
    s$sampling <- list(IL = list(list(type = "survey", nhaul = 30, sdYear = 0.2, nsub = 20,
                                      Lall = 40), NULL),
                       IA = list(n = 100))
    s <- check_set(s)
    set.seed(2); p <- init_pop(dat, s, verbose = FALSE)
    o <- p$obs
    expect_equal(dim(o$obsILn[[1]]), dim(o$obsIL[[1]]))
    expect_true(all(o$obsILn[[1]] == round(o$obsILn[[1]])))
    expect_gt(sum(o$obsILn[[1]]), 0)
    ## the second survey is not sampled: expected numbers
    expect_false(all(o$obsIL[[2]] == round(o$obsIL[[2]])))
    expect_equal(unname(rowSums(o$obsIA[[1]])), rep(100, nrow(o$obsIA[[1]])))
    set.seed(2); p2 <- init_pop(dat, s, verbose = FALSE)
    expect_identical(p2$obs$obsIL, o$obsIL)
    expect_error(check_set(list(sampling = list(CA = list(type = "survey")))), "only available for IL")
})
