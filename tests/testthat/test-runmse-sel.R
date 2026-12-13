test_that("pad.list repeats the last year and leaves single elements alone", {
    x <- list("a", "b", "c")
    expect_identical(pad.list(x, 5), list("a", "b", "c", "c", "c"))
    expect_identical(pad.list(x, 2), x)
    expect_identical(pad.list(list("a"), 5), list("a"))
})

## time-varying selectivity and Msel: one matrix per historical year, the last
## year differs from the others
tv.setup <- function(){
    s <- small.setup()
    dat <- s$dat
    ny <- dat$ny
    dat$sel <- rep(dat$sel[1], ny)
    dat$sel[[ny]] <- dat$sel[[ny]] * 0.7
    dat$Msel <- rep(dat$Msel[1], ny)
    dat$Msel[[ny]] <- dat$Msel[[ny]] * 1.3
    s$dat <- dat
    s
}

test_that("run.mse extends time-varying sel and Msel with the last year", {
    s <- tv.setup()
    dat <- s$dat
    nyall <- dat$ny + s$set$nysim
    datfull <- dat
    datfull$sel <- c(dat$sel, rep(dat$sel[dat$ny], s$set$nysim))
    datfull$Msel <- c(dat$Msel, rep(dat$Msel[dat$ny], s$set$nysim))

    r1 <- run.mse(dat, s$set, verbose = FALSE)
    r2 <- run.mse(datfull, s$set, verbose = FALSE)
    for(i in seq_len(s$set$nrep)){
        expect_equal(r1[[1]][[i]]$TSB, r2[[1]][[i]]$TSB)
        expect_equal(r1[[1]][[i]]$CW, r2[[1]][[i]]$CW)
    }

    ## and the last year's sel is used, not the first year's
    datfirst <- dat
    datfirst$sel <- c(dat$sel, rep(dat$sel[1], s$set$nysim))
    r3 <- run.mse(datfirst, s$set, verbose = FALSE)
    expect_false(isTRUE(all.equal(r1[[1]][[1]]$CW, r3[[1]][[1]]$CW)))
})

test_that("run.mse warns about sel or Msel shorter than the history", {
    s <- tv.setup()
    s$set$nrep <- 1
    dat <- s$dat
    dat$sel <- dat$sel[1:(dat$ny - 5)]
    expect_warning(run.mse(dat, s$set, verbose = FALSE), "dat\\$sel has fewer")
    dat <- s$dat
    dat$Msel <- dat$Msel[1:(dat$ny - 5)]
    expect_warning(run.mse(dat, s$set, verbose = FALSE), "dat\\$Msel has fewer")
})
