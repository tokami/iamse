## est_depletion(): init_pop()'s single-number outputs and the root search

test_that("init_pop() returns the same depletion without the observations", {
    s <- small.setup()
    dat <- s$dat; set <- s$set
    dat$depl.quant <- "Bmsy"
    set$noise$time$R <- c(0.5, 0.3, 1)
    set$noise$time$I <- c(0.2, 0, 1)
    set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    full <- init_pop(dat, set, verbose = FALSE)
    ny <- dat$ny
    expect_equal(init_pop(dat, set, out.opt = 2, verbose = FALSE),
                 full$TSBfinal[ny] / dat$ref$Bmsy[ny])
    expect_equal(init_pop(dat, set, out.opt = 4, verbose = FALSE), full$TSBfinal[ny])
    expect_equal(init_pop(dat, set, out.opt = 5, verbose = FALSE), full$CW[ny])
})

test_that("est_depletion() reaches the target depletion", {
    s <- small.setup()
    dat <- s$dat; set <- s$set
    dat$ref$Blim <- 0.2 * dat$ref$B0
    dat$depl <- 0.6; dat$depl.quant <- "Bmsy"; dat$depl.prob <- 0.5
    set$noise$time$R <- c(0.5, 0.3, 1)
    set.seed(1)
    d <- est_depletion(dat, set, nrep = 5, verbose = FALSE)
    ## the same noise as est_depletion()
    set.seed(1)
    errs <- lapply(1:5, function(i)
        list(time = get_errs(dat, set, 1:dat$ny), rep = get_errs(dat, set, 1, rep = TRUE)))
    dreal <- vapply(errs, function(e){
        setx <- set; setx$errs <- e
        init_pop(d, setx, out.opt = 2, verbose = FALSE)
    }, numeric(1))
    expect_equal(unname(stats::quantile(dreal, 0.5)), 0.6, tolerance = 1e-3)
    ## out of reach
    dat$depl <- 50
    expect_warning(est_depletion(dat, set, nrep = 2, verbose = FALSE), "fmin")
})
