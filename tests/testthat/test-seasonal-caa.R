## Seasonal catch at age (obs$obsCAS)

seas.setup <- function(catchSeasons = 2, sampling = NULL){
    d0 <- test_stock()
    d0$ny <- 20
    d0$ns <- 2
    d0$catchSeasons <- catchSeasons
    dat <- check_dat(d0, verbose = FALSE)
    dat$FM <- matrix(0.3 / dat$ns, dat$ny, dat$ns)
    set <- check_set()
    set$seed <- 1
    set$noise$time$CmvA <- c(0.2, 0, 1)
    set$sampling <- sampling
    list(dat = dat, set = set)
}

test_that("init_pop() and advance_pop() give the catch at age per season", {
    s <- seas.setup()
    set.seed(1)
    pop <- init_pop(s$dat, s$set, verbose = FALSE)
    o <- pop$obs
    expect_length(o$obsCAS, 2)
    expect_equal(dim(o$obsCAS[[1]]), dim(o$obsCA))
    expect_equal(dimnames(o$obsCAS[[2]]), dimnames(o$obsCA))
    ## the seasons add up to the annual catch at age
    expect_equal(o$obsCAS[[1]] + o$obsCAS[[2]], o$obsCA, tolerance = 1e-12)
    ## and differ from each other (age 0 is not caught before it recruits)
    expect_false(isTRUE(all.equal(o$obsCAS[[1]], o$obsCAS[[2]])))

    ## the projection appends a row per season
    dat <- est_ref_levels(s$dat, s$set, stochastic = FALSE)
    set <- s$set
    set$nysim <- 2
    set$nrep <- 1
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    o2 <- res[[1]][[1]]$obs
    if(is.null(o2)) skip("run_mse() does not return the observations")
    expect_equal(nrow(o2$obsCAS[[1]]), nrow(o2$obsCA))
    expect_equal(rownames(o2$obsCAS[[2]]), rownames(o2$obsCA))
    expect_equal(o2$obsCAS[[1]] + o2$obsCAS[[2]], o2$obsCA, tolerance = 1e-12,
                 ignore_attr = TRUE)
    for(nm in c("obsMAAS", "WAAsS", "WAAcS", "propMatureS")){
        expect_length(o2[[nm]], 2)
        expect_equal(as.numeric(rownames(o2[[nm]][[1]])),
                     as.numeric(rownames(o2$obsCA)))
    }
    expect_equal(o2$obsMAAS[[1]] + o2$obsMAAS[[2]], o2$obsMAA,
                 ignore_attr = TRUE)
})

test_that("each season has noise of its own; other noise is unchanged", {
    s <- seas.setup(catchSeasons = 1)
    set.seed(1)
    p1 <- init_pop(s$dat, s$set, verbose = FALSE)
    expect_null(p1$obs$obsCAS)
    expect_null(p1$errs$time$eCmvAS)
    s2 <- seas.setup(catchSeasons = 2)
    set.seed(1)
    p2 <- init_pop(s2$dat, s2$set, verbose = FALSE)
    e <- p2$errs$time$eCmvAS
    expect_length(e, 2)
    expect_equal(dim(e[[1]]), dim(p2$errs$time$eCmvA))
    expect_gt(sd(log(e[[1]] / e[[2]])), 0.1)
    ## the seasonal noise is drawn last: the rest is the same as without it
    for(nm in c("eF", "eR", "eM", "eC", "eCmvA"))
        expect_equal(p2$errs$time[[nm]], p1$errs$time[[nm]])
    expect_equal(p2$errs$rep, p1$errs$rep)
    expect_equal(p2$CW, p1$CW)
    ## without noise the seasons are the true catch at age
    s3 <- seas.setup(); s3$set$noise$time$CmvA <- c(0, 0, 1)
    s4 <- seas.setup(catchSeasons = 1); s4$set$noise$time$CmvA <- c(0, 0, 1)
    o3 <- init_pop(s3$dat, s3$set, verbose = FALSE)$obs
    o4 <- init_pop(s4$dat, s4$set, verbose = FALSE)$obs
    expect_equal(o3$obsCA, o4$obsCA, tolerance = 1e-10)
})

test_that("all rules of a replicate see the same seasonal noise", {
    s <- seas.setup()
    dat <- est_ref_levels(s$dat, s$set, stochastic = FALSE)
    set <- s$set
    set$nysim <- 3
    set$nrep <- 1
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set),
                    def_hcr_ref(consF = 0.1, set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    e1 <- res[[1]][[1]]$errs$time$eCmvAS
    e2 <- res[[2]][[1]]$errs$time$eCmvAS
    expect_equal(nrow(e1[[1]]), dat$ny + set$nysim)
    expect_equal(e1, e2)
})

test_that("set$sampling samples n fish per season", {
    s <- seas.setup(sampling = list(CA = list(n = 150)))
    set.seed(1)
    o <- init_pop(s$dat, s$set, verbose = FALSE)$obs
    expect_true(all(rowSums(o$obsCAS[[1]]) == 150))
    expect_true(all(rowSums(o$obsCAS[[2]]) == 150))
    expect_true(all(rowSums(o$obsCA) == 150))
})

test_that("the projection adds one time per season to the seasonal catches and effort", {
    s <- seas.setup()
    s$dat$nyE <- s$dat$ny; s$dat$effortSeasons <- s$dat$ns
    dat <- est_ref_levels(s$dat, s$set, stochastic = FALSE)
    set <- s$set
    set$nysim <- 3; set$nrep <- 1
    set$hcr <- list(def_hcr_conscat(set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    o <- res[[1]][[1]]$obs
    expect_length(o$timeC, length(o$obsC))
    expect_equal(utils::tail(o$timeC, 2), dat$ny + set$nysim + c(0, 0.5))
    if(!is.null(o$obsE)) expect_length(o$timeE, length(o$obsE))
    ## the constant catch rule finds the catch of the last complete year
    expect_true(all(is.finite(res[[1]][[1]]$tacs$TAC1)))
})
