## Fecundity: the spawning output that drives recruitment is
## sum(N * w * mat * fecun * exp(-pzbm * Z)); the reported SSB excludes it.

fec.dat <- function(fecun = NULL, ns = 1){
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ns <- ns
    d$ny <- 20
    d$fecun <- fecun
    d$Ls50 <- 30; d$Ls95 <- 38   ## caught before maturity: Fmsy is defined
    check_dat(d, verbose = FALSE)
}

fec.set <- function(dat){
    set <- check_set()
    set$refYears <- 100
    set$burnin <- 50
    set$errs <- list(time = iamse:::get_errs(dat, set, 1:dat$ny),
                     rep = iamse:::get_errs(dat, set, 1, rep = TRUE))
    set
}

test_that("check_dat() accepts fecundity per stock, age or age-season", {
    d <- fec.dat()
    expect_equal(d$fecun, rep(1, d$asmax))
    d <- fec.dat(2, ns = 2)
    expect_equal(d$fecun, rep(2, d$asmax))
    na <- max(d$as2a)
    d <- fec.dat(seq_len(na), ns = 2)
    expect_equal(d$fecun, seq_len(na)[d$as2a])
    expect_equal(fec.dat(seq_len(2 * na), ns = 2)$fecun, seq_len(2 * na))
    expect_error(fec.dat(1:3), "Fecundity")
    expect_error(fec.dat(-1), "non-negative")
})

test_that("a constant fecundity changes nothing with Beverton-Holt", {
    d1 <- fec.dat()
    d2 <- fec.dat(5)
    set <- fec.set(d1)
    p1 <- init_pop(d1, set, verbose = FALSE)
    p2 <- init_pop(d2, set, verbose = FALSE)
    expect_equal(p2$TSBfinal, p1$TSBfinal)
    expect_equal(p2$SSBfinal, p1$SSBfinal)
    r1 <- est_ref_levels(d1, set)$ref
    r2 <- est_ref_levels(d2, set)$ref
    expect_equal(r2$Fmsy, r1$Fmsy, tolerance = 1e-6)
    expect_equal(r2$MSY, r1$MSY, tolerance = 1e-6)
})

test_that("fecundity at age changes the dynamics", {
    d1 <- fec.dat()
    d2 <- fec.dat(seq(0.2, 3, length.out = max(d1$as2a)))
    set <- fec.set(d1)
    p1 <- init_pop(d1, set, verbose = FALSE)
    p2 <- init_pop(d2, set, verbose = FALSE)
    expect_false(isTRUE(all.equal(p1$rec, p2$rec)))
    r1 <- est_ref_levels(d1, set)$ref
    r2 <- est_ref_levels(d2, set)$ref
    expect_false(isTRUE(all.equal(r1$Fmsy, r2$Fmsy, tolerance = 1e-4)))
})

test_that("reference points agree with a long projection at Fmsy, with fecundity", {
    d <- fec.dat(seq(0.2, 3, length.out = 9))
    set <- fec.set(d)
    d <- est_ref_levels(d, set)
    set$nysim <- 80; set$nrep <- 1
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set))
    res <- run_mse(d, set, verbose = FALSE)
    x <- res[[1]][[1]]
    ny <- d$ny + set$nysim
    expect_equal(mean(rowSums(x$CW)[ny - 0:9]), d$ref$MSY[d$ny], tolerance = 0.01)
})
