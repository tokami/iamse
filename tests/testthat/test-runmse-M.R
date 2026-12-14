test_that("run_mse extends seasonal M with the seasons in order", {
    ## run_mse() has to project the last historical year's M, season by
    ## season. A run with only the historical M must therefore be identical
    ## to a run where that projection M is supplied explicitly.
    s <- small.setup()
    dat <- s$dat
    nysim <- s$set$nysim
    expect_false(isTRUE(all.equal(dat$M[dat$ny, 1], dat$M[dat$ny, 2])))

    datfull <- dat
    datfull$M <- rbind(dat$M, matrix(dat$M[dat$ny, ], nysim, dat$ns, byrow = TRUE))

    r1 <- run_mse(dat, s$set, verbose = FALSE)
    r2 <- run_mse(datfull, s$set, verbose = FALSE)
    for(i in seq_len(s$set$nrep)){
        expect_equal(r1[[1]][[i]]$TSB, r2[[1]][[i]]$TSB)
        expect_equal(r1[[1]][[i]]$CW, r2[[1]][[i]]$CW)
    }
})

test_that("run_mse warns about an M matrix shorter than the history", {
    s <- small.setup(nrep = 1, nysim = 2)
    dat <- s$dat
    dat$M <- dat$M[1:(dat$ny - 5), , drop = FALSE]
    expect_warning(run_mse(dat, s$set, verbose = FALSE), "fewer rows")
})
