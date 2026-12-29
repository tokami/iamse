## process noise on the numbers at age (set$noise$time$N, errs$time$eN)

n.setup <- function(ns = 1, ny = 20, N = c(0.2, 0, 1), ...){
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- ny; d$ns <- ns
    d <- utils::modifyList(d, list(...))
    set <- check_set()
    set$noise$time$N <- N
    list(dat = check_dat(d, verbose = FALSE), set = check_set(set))
}
with.errs.n <- function(dat, set, ny = dat$ny, seed = 1){
    set.seed(seed)
    set$errs <- list(time = get_errs(dat, set, 1:ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    set
}

test_that("check_set() reads the noise on the numbers", {
    expect_equal(check_set()$noise$time$N, c(0, 0, 0))
    expect_null(check_set()$noise$rep$N)
    s <- n.setup(N = list(sd = c(0, rep(0.2, 8))))
    expect_true(has_noise(s$set))
    expect_false(has_noise(zero_noise(s$set)))
    set <- check_set()
    set$noise$rep$N <- c(0.1, 0, 0)
    expect_error(check_set(set), "between replicates")
    set <- check_set()
    set$noise$time$N <- list(c(0.1, 0, 0), c(0.2, 0, 0))
    expect_error(check_set(set), "time\\$N")
})

test_that("the noise on the numbers is drawn last, only if there is any", {
    s <- n.setup()
    off <- s$set; off$noise$time$N <- c(0, 0, 0)
    set.seed(1); e1 <- get_errs(s$dat, s$set, 1:20)
    set.seed(1); e0 <- get_errs(s$dat, off, 1:20)
    expect_null(e0$eN)
    expect_equal(dim(e1$eN), c(20, s$dat$amax + 1))
    expect_identical(e1[names(e0)], e0)
    ## sd per age and year
    m <- rbind(rep(0, 9), rep(0.3, 9))
    s$set$noise$time$N <- list(sd = m)
    e <- get_errs(s$dat, s$set, 1:20)$eN
    expect_true(all(e[1, ] == 1) && all(e[-1, ] != 1))
})

test_that("a deviation changes the survivors of its year and age only", {
    for(ns in c(1, 4)) for(ngtg in c(1, 3)){
        s <- n.setup(ns = ns, ngtg = ngtg, N = c(0, 0, 0), SR = "average")
        ny <- s$dat$ny; na <- s$dat$amax + 1
        s$dat$FM <- matrix(0.2 / ns, ny, ns)
        set <- with.errs.n(s$dat, s$set)
        p0 <- init_pop(s$dat, set, verbose = FALSE)
        ## age 3 at the start of the last year: age 4 at its end
        eN <- matrix(1, ny, na); eN[ny, 4] <- 2
        set$errs$time$eN <- eN
        p1 <- init_pop(s$dat, set, verbose = FALSE)
        r <- p1$lastNAA / p0$lastNAA
        ch <- which(is.finite(r) & abs(r - 1) > 1e-10)
        expect_equal(r[ch], rep(2, length(ch)), tolerance = 1e-10)
        expect_equal(unique(s$dat$as2a[ch]), 5)
        expect_length(ch, ngtg)
        expect_equal(p1$TSBfinal[-ny], p0$TSBfinal[-ny])
        expect_gt(p1$TSBfinal[ny], p0$TSBfinal[ny])
    }
})

test_that("sim_hist() is identical to init_pop() with noise on the numbers", {
    for(ns in c(1, 4)) for(ngtg in c(1, 3)){
        s <- n.setup(ns = ns, ngtg = ngtg)
        s$set$recordLast <- 1
        s$set$noise$time$R <- c(0.4, 0.2, 1)
        s$dat$FM <- matrix(0.2 / ns, s$dat$ny, ns)
        set <- with.errs.n(s$dat, s$set)
        p <- init_pop(s$dat, set, verbose = FALSE)
        h <- sim_hist(prep_hist(s$dat, set, set$errs), rep(0.2, s$dat$ny))
        expect_equal(h$esb, p$ESBfinal, tolerance = 1e-12)
        expect_equal(h$cw, rowSums(p$CW), tolerance = 1e-12)
    }
})

test_that("sim_pop() agrees with init_pop() with noise on the numbers", {
    nyr <- 200
    for(ns in c(1, 4)) for(ngtg in c(1, 3)){
        s <- n.setup(ns = ns, ny = nyr, ngtg = ngtg)
        s$set$recordLast <- 1
        s$set$refYears <- nyr; s$set$refYearsMSY <- 20
        s$dat$FM <- matrix(0.1 / ns, nyr, ns)
        set <- with.errs.n(s$dat, s$set)
        sp <- sim_pop(log(0.1), s$dat, set, out = 0)
        p <- init_pop(s$dat, set, verbose = FALSE)
        expect_equal(tail(sp$ESB, 20), tail(p$ESBfinal, 20), tolerance = 1e-6)
        ## and the noise does something
        expect_gt(sd(tail(sp$ESB, 20)) / mean(tail(sp$ESB, 20)), 0.01)
    }
})

test_that("the noise continues in the projection, the same for all rules", {
    for(ns in c(1, 2)){
        s <- n.setup(ns = ns)
        s$set$refN <- 2; s$set$refYears <- 100
        s$dat <- est_ref_levels(s$dat, s$set)
        s$set$nysim <- 4; s$set$nrep <- 1; s$set$seed <- 1
        s$set$hcr <- list(def_hcr_ref(consF = 0.1, id = "a", set. = s$set),
                          def_hcr_ref(consF = 0.4, id = "b", set. = s$set))
        r <- run_mse(s$dat, s$set, verbose = FALSE)
        ea <- r$a[[1]]$errs$time$eN
        expect_equal(dim(ea), c(s$dat$ny + 4, s$dat$amax + 1))
        expect_true(all(ea != 1))
        expect_identical(ea, r$b[[1]]$errs$time$eN)

        ## advance_pop() is init_pop() continued: the same F and noise
        ## over a longer history give the same stock
        set <- s$set
        s$dat$FM <- matrix(0.2 / ns, s$dat$ny, ns)
        set$hcr <- list(def_hcr_ref(consF = 0.2, id = "f", set. = set))
        q <- run_mse(s$dat, set, verbose = FALSE)[[1]][[1]]
        l <- n.setup(ns = ns, ny = s$dat$ny + 4)
        l$dat$FM <- q$FM
        set$errs <- q$errs
        p <- init_pop(l$dat, set, verbose = FALSE)
        expect_equal(q$TSBfinal, p$TSBfinal, tolerance = 1e-10)
    }
})

test_that("noise only in the history is not repeated in the projection", {
    s <- n.setup()
    ip <- init_pop(s$dat, s$set, verbose = FALSE)
    off <- s$set; off$noise$time$N <- c(0, 0, 0)
    e <- draw_proj_errs(s$dat, off, ip, 3)$time$eN
    expect_equal(e, matrix(1, 3, s$dat$amax + 1))
    ## only in the projection
    ip <- init_pop(s$dat, off, verbose = FALSE)
    e <- draw_proj_errs(s$dat, s$set, ip, 3)$time$eN
    expect_true(all(e != 1) && nrow(e) == 3)
})
