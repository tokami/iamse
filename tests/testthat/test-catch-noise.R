## Noise of the catch at age: per age, per year, per season, correlated ages

cn.setup <- function(catchSeasons = 2){
    d0 <- test_stock()
    d0$ny <- 20
    d0$ns <- 2
    d0$catchSeasons <- catchSeasons
    dat <- check_dat(d0, verbose = FALSE)
    dat$FM <- matrix(0.3 / dat$ns, dat$ny, dat$ns)
    set <- check_set()
    set$seed <- 1
    list(dat = dat, set = set)
}

test_that("a list with one sd draws the same noise as the vector", {
    s <- cn.setup(catchSeasons = 1)
    s$set$noise$time$CmvA <- c(0.3, 0.2, 1)
    set.seed(3); e1 <- get_errs(s$dat, check_set(s$set), 1:20)$eCmvA
    s$set$noise$time$CmvA <- list(sd = 0.3, rho = 0.2, bias.cor = 1)
    set.seed(3); e2 <- get_errs(s$dat, check_set(s$set), 1:20)$eCmvA
    expect_equal(e1, e2)
})

test_that("the sd per age, per year and the correlation are used", {
    s <- cn.setup(catchSeasons = 1)
    na <- s$dat$amax + 1
    sda <- seq(0.1, 0.5, length.out = na)
    s$set$noise$time$CmvA <- list(sd = sda)
    set <- check_set(s$set)
    set.seed(1)
    e <- get_errs(s$dat, set, 1:4000)$eCmvA
    expect_equal(unname(apply(log(e), 2, sd)), sda, tolerance = 0.05)

    ## the last ages perfectly correlated: the same deviate relative to sd
    cr <- diag(na); cr[(na - 1):na, (na - 1):na] <- 1
    set$noise$time$CmvA <- list(sd = sda, cor = cr)
    set.seed(1)
    e <- log(get_errs(s$dat, set, 1:50)$eCmvA)
    expect_equal(e[, na - 1] / sda[na - 1], e[, na] / sda[na], tolerance = 1e-6)
    expect_gt(abs(cor(e[, 1], e[, 2]) - 1), 0.1)

    ## an sd per year: none in years 1-10; the last row beyond its end
    sdm <- matrix(0.3, 12, na); sdm[1:10, ] <- 0
    set$noise$time$CmvA <- list(sd = sdm)
    set.seed(1)
    e <- get_errs(s$dat, set, 1:20)$eCmvA
    expect_true(all(e[1:10, ] == 1))
    expect_true(all(e[11:20, ] != 1))
    ## continued from a history: rows are absolute years
    hist <- list(errs = list(time = get_errs(s$dat, set, 1:5)))
    e2 <- get_errs(s$dat, set, 1:10, hist = hist)$eCmvA
    expect_equal(nrow(e2), 15)
    expect_true(all(e2[1:10, ] == 1))
    expect_true(all(e2[11:15, ] != 1))
})

test_that("one noise per season for the catch at age per season", {
    s <- cn.setup()
    na <- s$dat$amax + 1
    s$set$noise$time$CmvA <- list(c(0, 0, 0), list(sd = rep(0.3, na)))
    set <- check_set(s$set)
    set.seed(1)
    pop <- init_pop(s$dat, set, verbose = FALSE)
    e <- pop$errs$time$eCmvAS
    expect_true(all(e[[1]] == 1))
    expect_equal(sd(log(e[[2]])), 0.3, tolerance = 0.15)

    ## the projection continues with the season's noise
    dat <- est_ref_levels(s$dat, set, stochastic = FALSE)
    set$nysim <- 3; set$nrep <- 1
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    e <- res[[1]][[1]]$errs$time$eCmvAS
    expect_equal(nrow(e[[1]]), dat$ny + 3)
    expect_true(all(e[[1]] == 1))
    expect_true(all(e[[2]] != 1))

    ## only with catches per season, and only over time
    s1 <- cn.setup(catchSeasons = 1)
    s1$set$noise$time$CmvA <- set$noise$time$CmvA
    expect_error(get_errs(s1$dat, check_set(s1$set), 1:20), "per season")
    s$set$noise$rep$CmvA <- list(c(0, 0, 0), c(0.1, 0, 0))
    expect_error(check_set(s$set), "cannot have one element per season")
    s$set$noise$rep$CmvA <- NULL
    s$set$noise$time$CmvA <- list(list(sd = 0.2, cor = 1:3))
    expect_error(check_set(s$set), "square matrix")
})
