## sim_pop(): the window of years averaged for the yield

test_that("sim_pop() clamps set$refYearsMSY to the simulated years", {
    ## check_set() keeps refYearsMSY < refYears, but refYears changed later
    ## (as in the tests' setups) left refYearsMSY = 100 > refYears = 30, and
    ## Rcpp's tail() read 70 values before the start of SP: the yield, and
    ## so Fmsy, differed from call to call with identical inputs
    data("stocklist", package = "iamse", envir = environment())
    d0 <- stocklist$mlh
    d0$ns <- 2
    dat <- check_dat(d0, verbose = FALSE)
    set <- check_set()
    set$refYears <- 30
    set.seed(1)
    set$errs <- list(time = get_errs(dat, set, 1:30),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    datx <- ref_conditions(dat)$dat[[1]]

    set$refYearsMSY <- 100
    sp <- replicate(5, unlist(sim_pop(log(0.3), datx, set, out = 1)))
    expect_true(all(is.finite(sp)))
    expect_identical(length(unique(sp)), 1L)

    ## the same as the longest valid window, all years but the first
    set$refYearsMSY <- 29
    expect_identical(sp[1], unlist(sim_pop(log(0.3), datx, set, out = 1)))

    ## and so in R
    set$refYearsMSY <- 100
    expect_identical(ref_years_msy(set), 29L)
})

test_that("est_ref_levels() is reproducible with refYearsMSY > refYears", {
    s <- small.setup(nrep = 1)
    set <- s$set
    expect_gt(set$refYearsMSY, set$refYears)
    set.seed(96)
    a <- est_ref_levels(s$dat, set)
    set.seed(96)
    b <- est_ref_levels(s$dat, set)
    expect_identical(a$ref, b$ref)
    expect_true(all(is.finite(as.matrix(a$ref))))
})
