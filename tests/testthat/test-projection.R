test_that("projection quantities before the assessment are not NA", {
    ## ZAA used to be NA until the TAC set F, so surveys before the
    ## assessment and the start-of-year SSB were NA in every projection year
    s <- small.setup(nrep = 1, nysim = 3)
    s$set$recordLast <- 0
    expect_true(s$dat$surveyBeforeAssessment[1])
    r <- run.mse(s$dat, s$set, verbose = FALSE)[[1]][[1]]
    ny <- s$dat$ny
    expect_true(all(is.finite(r$SSBfinal)))
    for(i in seq_along(r$obs$obsI)){
        expect_true(all(is.finite(r$obs$obsI[[i]])))
        expect_length(r$obs$obsI[[i]], ny + s$set$nysim)
    }
})

test_that("the index rule uses the new survey values and aligns several surveys", {
    skip_if_not_installed("spict")
    skip_if_not_installed("mgcv")   ## spict::check.inp() needs it
    s <- small.setup(nrep = 1, nysim = 4)
    s$set$noise$time$I <- c(0.2, 0, 1)
    s$set$hcr <- def.hcr.index(id = "r23")
    ## several surveys of different length at the assessment: no recycling
    expect_no_warning(r <- run.mse(s$dat, s$set, verbose = FALSE)[[1]][[1]])
    ## new survey values enter the ratio every year
    expect_gt(length(unique(r$tacs$n.est)), 1)

    ## the ratio is the mean of the per-survey ratios (x = 2, y = 3)
    rule <- s$set$hcr
    obs <- list(obsC = 100 + sin(1:10), timeC = 1:10,
                obsI = list(c(rep(1, 7), 3, 3, 3),       # 3 / ((1 + 1 + 3) / 3) = 1.8
                            c(rep(4, 6), 8, 8, 8)),      # one value less: 8 / ((4 + 4 + 8) / 3) = 1.5
                timeI = list(1:10 + 0.1, 1:9 + 0.6))
    tc <- rule(obs, NULL, list(ffmsy = 0.5, bbmsy = 1))
    expect_equal(tc$n.est, mean(c(1.8, 1.5)))
})

test_that("the index rule flags the lower stability bound", {
    skip_if_not_installed("spict")
    skip_if_not_installed("mgcv")   ## spict::check.inp() needs it
    rule <- def.hcr.index(id = "r23low")
    obs <- list(obsC = 100 + sin(1:10), timeC = 1:10,
                obsI = list(c(rep(10, 8), 1, 1)), timeI = list(1:10 + 0.5))
    tc <- rule(obs, NULL, list(ffmsy = 0.5, bbmsy = 1))
    expect_equal(tc$hitSC, 1)
    ## reference catch: mean of the last three catches
    expect_equal(tc$TAC1, 0.8 * mean(tail(obs$obsC, 3)))
})
