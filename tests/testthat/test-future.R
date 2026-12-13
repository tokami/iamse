fut.setup <- function(ns = 1, ny = 20){
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- ny; d$ns <- ns
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set()
    set$refYears <- 150
    list(d = d, dat = dat, set = set)
}

test_that("add_future() extends the inputs and checks its arguments", {
    s <- fut.setup(ns = 2)
    dat <- s$dat
    ny <- dat$ny
    expect_error(add_future(dat, 0), "nyears")
    expect_error(add_future(dat, 3, M = 0.3, Mfac = 1.2), "not both")
    expect_error(add_future(dat, 3, Mfac = c(1, 2)), "one per future year")
    expect_error(add_future(dat, 3, M = matrix(0.1, 3, 3)), "column per season")
    expect_error(add_future(dat, 3, sel = matrix(1, 2, 2)), "age-season")
    expect_error(add_future(dat, 3, weight = 1:3), "age-season")
    expect_error(add_future(dat, 3, Wfac = 0.9, weight = dat$weight), "not both")
    expect_error(add_future(dat, 3, h = 0.1), "h")

    f <- add_future(dat, 5, Mfac = 1.2, sel = dat$sel[[1]] * 0.5, Wfac = 0.9,
                    h = 0.6, R0 = c(1, 2, 3, 4, 5) * 1e6)
    expect_equal(cond_years(f), ny + 5)
    expect_equal(nrow(f$M), ny + 5)
    expect_equal(f$M[ny + 1, ], 1.2 * dat$M[ny, ])
    expect_equal(f$M[1:ny, ], dat$M)
    expect_length(f$sel, ny + 5)
    expect_equal(f$sel[[ny + 1]], dat$sel[[1]] * 0.5)
    expect_equal(dim(f$weight), c(dat$asmax, ny + 5))
    expect_equal(f$weight[, ny + 3], 0.9 * dat$weight)
    expect_equal(f$weightF[, ny + 3], 0.9 * dat$weightF)
    expect_equal(f$h, c(rep(dat$h, ny), rep(0.6, 5)))
    expect_equal(f$R0[ny + 5], 5e6)

    ## M as annual values keeps the seasonal split of the last year
    f2 <- add_future(dat, 2, M = c(0.4, 0.5))
    expect_equal(rowSums(f2$M[ny + 1:2, ]), c(0.4, 0.5))
    expect_equal(f2$M[ny + 1, ] / sum(f2$M[ny + 1, ]), dat$M[ny, ] / sum(dat$M[ny, ]))

    ## Msel is scaled so that M stays the adult mean
    f3 <- add_future(dat, 2, Msel = dat$Msel[[1]] * 3)
    expect_equal(f3$Msel[[ny + 1]], dat$Msel[[1]], tolerance = 1e-12)

    ## a second, shorter call cuts the conditions of the first
    f4 <- add_future(f, 2, M = 0.3)
    expect_equal(cond_years(f4), ny + 2)
    expect_length(f4$sel, ny + 2)

    ## reference points of the old conditions are removed
    dat$ref <- data.frame(Fmsy = rep(0.2, ny))
    expect_message(f5 <- add_future(dat, 2, Mfac = 1.1), "est_ref_levels")
    expect_null(f5$ref)
})

test_that("the history does not change with future conditions", {
    s <- fut.setup()
    set <- s$set
    set$errs <- list(time = get_errs(s$dat, set, 1:s$dat$ny),
                     rep = get_errs(s$dat, set, 1, rep = TRUE))
    f <- add_future(s$dat, 5, Mfac = 1.5, Wfac = 0.8, h = 0.5,
                    sel = s$dat$sel[[1]]^2)
    ip0 <- init_pop(s$dat, set, verbose = FALSE)
    ip1 <- init_pop(f, set, verbose = FALSE)
    expect_equal(ip1$TSBfinal, ip0$TSBfinal)
    expect_equal(ip1$rec, ip0$rec)
    expect_equal(ip1$CW, ip0$CW)
})

test_that("reference points of future years equal those of their conditions", {
    s <- fut.setup()
    ny <- s$dat$ny
    f <- add_future(s$dat, 4, Mfac = c(1.1, 1.2, 1.3, 1.3), Wfac = c(1, 1, 1, 0.8))
    f <- est_ref_levels(f, s$set, stochastic = FALSE)
    expect_equal(nrow(f$ref), ny + 4)
    expect_equal(length(unique(f$refyear)), 5)
    ## the historical refs are unchanged
    h <- est_ref_levels(s$dat, s$set, stochastic = FALSE)
    expect_equal(f$ref[1:ny, ], h$ref)
    ## the last future year: a stock with these conditions throughout
    d2 <- s$dat
    d2$M[] <- rep(f$M[ny + 4, ], each = ny)
    d2$weight <- f$weight[, ny + 4]
    d2$weightF <- f$weightF[, ny + 4]
    d2 <- est_ref_levels(d2, s$set, stochastic = FALSE)
    expect_equal(unlist(f$ref[ny + 4, ]), unlist(d2$ref[1, ]), tolerance = 1e-8)
    ## averaged and final refs use the historical years only
    expect_equal(est_ref_levels(f, s$set, stochastic = FALSE,
                                timevarying = FALSE)$ref[1, ],
                 est_ref_levels(s$dat, s$set, stochastic = FALSE,
                                timevarying = FALSE)$ref[1, ])
    expect_equal(unlist(est_ref_levels(f, s$set, stochastic = FALSE,
                                       get.final = TRUE)$ref[1, ]),
                 unlist(h$ref[ny, ]))
    expect_silent(plot_iamse_refs(f))
})

test_that("the projection follows the future conditions and their refs", {
    s <- fut.setup()
    ny <- s$dat$ny
    f <- add_future(s$dat, 5, Mfac = seq(1.1, 1.5, length.out = 5))
    set <- zero_noise(s$set)
    f <- est_ref_levels(f, set, stochastic = FALSE)
    set$nysim <- 8; set$nrep <- 1; set$seed <- 1
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set))
    res <- run_mse(f, set, verbose = FALSE)
    r <- res[[1]][[1]]
    yrs <- ny + 1:8
    fmsy <- extend_refs(f$ref, ny + 8)$Fmsy
    expect_equal(rowSums(r$FM)[yrs], fmsy[yrs], tolerance = 1e-6)
    expect_equal(r$refs$Fmsy[yrs], fmsy[yrs])
    ## the stock has the future M
    expect_true(fmsy[ny + 5] > fmsy[ny])
})
