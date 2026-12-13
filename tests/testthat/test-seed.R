test_that("resolve.seed keeps a given seed and draws one when missing", {
    expect_identical(resolve.seed(42, 10), 42L)
    s <- resolve.seed(NA, 10)
    expect_true(is.integer(s) && length(s) == 1 && !is.na(s))
    expect_lte(s + 10, .Machine$integer.max)
    expect_true(is.integer(resolve.seed(NULL, 10)))
    set.seed(3); a <- resolve.seed(NA, 10)
    set.seed(3); b <- resolve.seed(NA, 10)
    expect_identical(a, b)
    expect_error(resolve.seed("a", 10), "single number")
    expect_error(resolve.seed(c(1, 2), 10), "single number")
    expect_error(resolve.seed(.Machine$integer.max, 10), "too large")
})

test_that("run.mse without a seed is reproducible after set.seed", {
    s <- small.setup(seed = NA)
    set.seed(11); r1 <- run.mse(s$dat, s$set, verbose = FALSE)
    set.seed(11); r2 <- run.mse(s$dat, s$set, verbose = FALSE)
    expect_false(is.na(attr(r1, "seed")))
    expect_identical(attr(r1, "seed"), attr(r2, "seed"))
    expect_equal(r1[[1]][[1]]$TSB, r2[[1]][[1]]$TSB)
})

test_that("run.mse in parallel works without a seed and matches serial", {
    skip_on_cran()
    skip_on_ci()
    s <- small.setup(seed = NA)
    set.seed(5)
    rp <- run.mse(s$dat, s$set, ncores = 2, verbose = FALSE)
    expect_s3_class(rp, "iamse")
    expect_length(rp[[1]], s$set$nrep)

    ## same seed: serial and parallel give the same replicates
    s$set$seed <- attr(rp, "seed")
    rs <- run.mse(s$dat, s$set, ncores = 1, verbose = FALSE)
    for(i in seq_len(s$set$nrep))
        expect_equal(rp[[1]][[i]]$TSB, rs[[1]][[i]]$TSB)
})
