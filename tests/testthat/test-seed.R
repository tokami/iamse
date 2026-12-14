test_that("resolve_seed keeps a given seed and draws one when missing", {
    expect_identical(resolve_seed(42, 10), 42L)
    s <- resolve_seed(NA, 10)
    expect_true(is.integer(s) && length(s) == 1 && !is.na(s))
    expect_lte(s + 10, .Machine$integer.max)
    expect_true(is.integer(resolve_seed(NULL, 10)))
    set.seed(3); a <- resolve_seed(NA, 10)
    set.seed(3); b <- resolve_seed(NA, 10)
    expect_identical(a, b)
    expect_error(resolve_seed("a", 10), "single number")
    expect_error(resolve_seed(c(1, 2), 10), "single number")
    expect_error(resolve_seed(.Machine$integer.max, 10), "too large")
})

test_that("run_mse without a seed is reproducible after set.seed", {
    s <- small.setup(seed = NA)
    set.seed(11); r1 <- run_mse(s$dat, s$set, verbose = FALSE)
    set.seed(11); r2 <- run_mse(s$dat, s$set, verbose = FALSE)
    expect_false(is.na(attr(r1, "seed")))
    expect_identical(attr(r1, "seed"), attr(r2, "seed"))
    expect_equal(r1[[1]][[1]]$TSB, r2[[1]][[1]]$TSB)
})

test_that("run_mse in parallel works without a seed and matches serial", {
    skip_on_cran()
    skip_on_ci()
    ## the workers load the installed package, so this is only meaningful
    ## when the tests run against it (R CMD check), not against
    ## devtools::load_all(), whose source may differ from the installed one
    dev <- "pkgload" %in% loadedNamespaces() &&
        getExportedValue("pkgload", "is_dev_package")("iamse")
    skip_if(dev, "workers use the installed iamse, not the loaded source")
    s <- small.setup(seed = NA)
    set.seed(5)
    rp <- run_mse(s$dat, s$set, ncores = 2, verbose = FALSE)
    expect_s3_class(rp, "iamse")
    expect_length(rp[[1]], s$set$nrep)

    ## same seed: two parallel runs agree
    s$set$seed <- attr(rp, "seed")
    rp2 <- run_mse(s$dat, s$set, ncores = 2, verbose = FALSE)
    for(i in seq_len(s$set$nrep))
        expect_equal(rp[[1]][[i]]$TSB, rp2[[1]][[i]]$TSB)

    ## serial == parallel
    rs <- run_mse(s$dat, s$set, ncores = 1, verbose = FALSE)
    for(i in seq_len(s$set$nrep))
        expect_equal(rp[[1]][[i]]$TSB, rs[[1]][[i]]$TSB)
})
