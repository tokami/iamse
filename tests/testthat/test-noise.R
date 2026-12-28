noise.setup <- function(ns = 1, nysim = 6){
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- 20; d$ns <- ns
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set()
    set$refN <- 1; set$refYears <- 100
    dat <- est_ref_levels(dat, set, stochastic = FALSE)
    set$noise$time$R <- c(0.5, 0.3, 1)
    set$noise$time$I <- c(0.2, 0, 1)
    set$noise$rep$R0 <- c(0.3, 0, 1)
    set$nysim <- nysim; set$nrep <- 2; set$seed <- 1
    list(dat = dat, set = set)
}

test_that("autocorrelated noise with bias correction has mean 1", {
    set.seed(1)
    for(p in list(c(0.5, 0.3, 1), c(0.3, 0.8, 1), c(0.4, 0.5, 2))){
        x <- vapply(1:4000, function(i) gen_noise(30, p[1], p[2], bias.cor = p[3])[30], 0)
        expect_equal(mean(x), 1, tolerance = 4 * sd(x) / sqrt(length(x)))
        ## stationary from the first value on
        x1 <- vapply(1:4000, function(i) gen_noise(30, p[1], p[2], bias.cor = p[3])[1], 0)
        expect_equal(sd(log(x1)), sd(log(x)), tolerance = 0.1)
    }
    ## the median of the noise is 1 without bias correction
    x <- vapply(1:4000, function(i) gen_noise(30, 0.5, 0.5, bias.cor = 0)[30], 0)
    expect_equal(median(log(x)), 0, tolerance = 0.05)
    ## continues from the history
    set.seed(2)
    a <- gen_noise(1, 0.3, 0.99, bias.cor = 1, hist = 5)
    expect_gt(a, 3)
    expect_equal(gen_noise(5, 0, 0.5, bias.cor = 1), rep(1, 5))
})

test_that("all rules of a replicate see the same projection noise", {
    s <- noise.setup()
    s$set$hcr <- list(def_hcr_ref(consF = 0.1, id = "a", set. = s$set),
                      def_hcr_ref(consF = 0.5, id = "b", set. = s$set),
                      def_hcr_conscat(set. = s$set))
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    for(i in 1:2){
        ea <- res$a[[i]]$errs; eb <- res$b[[i]]$errs; ec <- res$conscat[[i]]$errs
        expect_identical(ea$time$eR, eb$time$eR)
        expect_identical(ea$time$eR, ec$time$eR)
        expect_identical(ea$time$eI, eb$time$eI)
        expect_length(ea$time$eR, s$dat$ny + s$set$nysim)
    }
    ## replicates differ
    expect_false(identical(res$a[[1]]$errs$time$eR, res$a[[2]]$errs$time$eR))
})

test_that("between-replicate noise stays the same in the projection", {
    s <- noise.setup()
    s$set$hcr <- list(def_hcr_ref(consF = 0.2, set. = s$set))
    set.seed(s$set$seed + 1)
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    expect_identical(res[[1]][[1]]$errs$rep$eR0, ip$errs$rep$eR0)
    expect_true(ip$errs$rep$eR0 != 1)
})

test_that("given historical errors are not reused in the projection", {
    s <- noise.setup()
    ny <- s$dat$ny
    s$set$errs <- list(time = lapply(1:2, function(i) get_errs(s$dat, s$set, 1:ny)),
                       rep = lapply(1:2, function(i) get_errs(s$dat, s$set, 1, rep = TRUE)))
    s$set$hcr <- list(def_hcr_ref(consF = 0.2, set. = s$set))
    fest <- matrix(0.2, 2, ny)
    res <- run_mse(s$dat, s$set, fest = fest, verbose = FALSE)
    e <- res[[1]][[1]]$errs$time$eR
    expect_identical(e[1:ny], s$set$errs$time[[1]]$eR)
    expect_false(isTRUE(all.equal(e[ny + 1:s$set$nysim], e[1:s$set$nysim])))
})

test_that("the index has no jump at the start of the projection", {
    for(ns in c(1, 4)) for(sbr in c(FALSE, TRUE)){
        s <- noise.setup(ns = ns, nysim = 3)
        set <- s$set
        for(lev in c("time", "rep")) for(nm in names(set$noise[[lev]]))
            set$noise[[lev]][[nm]][1] <- 0
        set$surveyBeforeRec <- sbr
        set$nrep <- 1
        dat <- s$dat
        F <- dat$ref$Fmsy[1]
        dat$FM <- matrix(F / ns, dat$ny, ns)
        set$hcr <- list(def_hcr_ref(consF = F, set. = set))
        r <- run_mse(dat, set, verbose = FALSE)[[1]][[1]]
        for(I in r$obs$obsI)
            expect_equal(I[dat$ny + 1:3], rep(I[dat$ny], 3), tolerance = 1e-8,
                         info = paste("ns =", ns, "surveyBeforeRec =", sbr))
    }
})

test_that("multivariate noise takes one sd per age; a scalar sd is unchanged", {
    dat <- check_dat(list(ns = 2, amax = 3, weight = rep(1, 8)), verbose = FALSE)
    set.seed(1); a <- gen_noise(5, 0.3, 0.2, mv = TRUE, dat = dat)
    set.seed(1); b <- gen_noise(5, rep(0.3, 4), 0.2, mv = TRUE, dat = dat)
    expect_equal(a, b)
    set.seed(2)
    e <- gen_noise(4000, c(0, 0.2, 0.6, 0.4), 0, mv = TRUE, dat = dat)
    expect_equal(as.numeric(e[, 1]), rep(1, 4000))
    expect_equal(apply(log(e), 2, sd)[-1], c(0.2, 0.6, 0.4), tolerance = 0.05)
    expect_error(gen_noise(2, c(0.1, 0.2), mv = TRUE, dat = dat), "one per column")
})

test_that("survey index noise per survey and age", {
    set <- check_set()
    set$noise$time$ImvA <- list(c(0.2, 0, 0),
                                list(sd = c(0, 0.3, 0.5, 0.5), rho = 0.1, bias.cor = 0))
    set <- check_set(set)
    expect_true(is.list(set$noise$time$ImvA))
    expect_equal(noise_spec(set$noise$time$ImvA, 2)$sd, c(0, 0.3, 0.5, 0.5))
    expect_equal(noise_spec(set$noise$time$ImvA, 1)$sd, 0.2)
    expect_true(has_noise(set))
    z <- zero_noise(set)
    expect_false(has_noise(z))
    expect_equal(noise_spec(z$noise$time$ImvA, 2)$sd, rep(0, 4))
    set$noise$time$ImvA <- list(list(rho = 0))
    expect_error(check_set(set), "ImvA")
})
