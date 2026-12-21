## Consistency of the implementations of the population model
##
## Moved from dev/conditioning_checks.R. Everything the conditioning concludes
## rests on sim_hist() (the AD-safe operating model of condition_on_spict()
## and condition_on_sam()) being identical to init_pop(), and the reference
## points rest on sim_pop() (C++) agreeing with init_pop(). The three
## implementations of the equilibrium age distribution (init_dist_r(),
## init_dist(), init_dist_ad()) are pinned against the operating model's own
## season loop. See CLAUDE.md, "The initial age distribution".

reldiff <- function(a, b) max(abs(a - b) / pmax(abs(a), 1e-300))

cons.dat <- function(ns, ny, tvW = FALSE){
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- ny; d$ns <- ns
    if(tvW){ d$lwaF <- 1.1 * d$lwa; d$lwbF <- d$lwb }   ## catch weight != stock weight
    check_dat(d, verbose = FALSE)
}
cons.set <- function(noisy = FALSE){
    s <- check_set()
    s$recordLast <- 1; s$burnin <- 50
    if(noisy){
        for(nm in c("R","M","H","Mat","W","Sel","R0")) s$noise$time[[nm]] <- c(0.15, 0, 1)
        s$noise$time$R <- c(0.6, 0.3, 1)
        for(nm in c("M","H","R0","W","Sel","Mat")) s$noise$rep[[nm]] <- c(0.10, 0, 1)
    }
    s
}
with.errs <- function(dat, set, ny, seed){
    set.seed(seed)
    set$errs <- list(time = get_errs(dat, set, 1:ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    set
}

## the operating model's season loop (init_pop()) under constant recruitment,
## iterated to equilibrium: the state at the start of season 1
om.equilibrium <- function(ZAA, asmax, ns, indage0, spawning, R0, nyr = 300){
    N <- rep(0, asmax)
    for(y in 1:nyr) for(s in 1:ns){
        N[indage0] <- R0 * spawning[s]
        N <- N * exp(-ZAA)
        N[asmax] <- N[asmax] + N[asmax-1]
        for(a in (asmax-1):2) N[a] <- N[a-1]
        N[indage0] <- 0
    }
    N
}

test_that("init_dist_r(), init_dist() and init_dist_ad() are the operating model's equilibrium", {
    for(ns in c(1, 2, 4)){
        dat <- cons.dat(ns, 10)
        ## spawning spread over the seasons: the plus-group discounting
        if(ns > 1) dat$spawning <- seq_len(ns) / sum(seq_len(ns))
        asmax <- dat$asmax; i0 <- dat$indage0
        M <- dat$M[1, dat$as2s] * dat$Msel[[1]]
        idw <- init_dist_weights(ns, asmax, i0, dat$spawning)
        for(f in c(0, 0.3, 1)){
            FAA <- f / ns * dat$sel[[1]]
            tr <- om.equilibrium(M + FAA, asmax, ns, i0, dat$spawning, dat$R0)
            lbl <- paste0("ns = ", ns, ", F = ", f)
            expect_lt(reldiff(tr, init_dist_r(M, FAA, ns, asmax, i0, dat$spawning,
                                              dat$R0)), 1e-12, label = lbl)
            expect_lt(reldiff(tr, init_dist(M, FAA, dat$R0, dat$spawning, i0)),
                      1e-12, label = lbl)
            expect_lt(reldiff(tr, init_dist_ad(M, FAA, idw, asmax, i0, ns, dat$R0)),
                      1e-12, label = lbl)
        }
    }
})

test_that("sim_pop() and init_pop() reach the same equilibrium", {
    ## pzbm > 0, ns > 1 and fecundity at age are what make this discriminating
    nyr <- 400
    for(ns in c(1, 4)) for(case in c("plain", "pzbm", "fecundity")){
        d <- test_stock()
        d$CVlen <- 0.1; d$ny <- nyr; d$ns <- ns
        if(case != "plain") d$pzbm <- 0.5
        if(case == "fecundity") d$fecun <- seq(0.3, 3, length.out = d$amax + 1)
        dat <- check_dat(d, verbose = FALSE)
        set <- check_set()
        set$recordLast <- 1; set$burnin <- 300
        set$refYears <- nyr; set$refYearsMSY <- 20
        set <- with.errs(dat, set, nyr, 1)
        f <- 0.1
        sp <- sim_pop(log(f), dat, set, out = 0)
        dat$FM <- matrix(f / ns, nyr, ns)
        ip <- init_pop(dat, set, verbose = FALSE)
        expect_lt(reldiff(tail(sp$ESB, 1), tail(ip$ESBfinal, 1)), 1e-6,
                  label = paste0("ns = ", ns, ", ", case))
    }
})

test_that("sim_hist() is identical to init_pop()", {
    ny <- 20
    set.seed(3); Fann <- 0.25 * exp(cumsum(rnorm(ny, 0, 0.12)))
    cmp <- function(lbl, dat, set, Fann){
        dat$FM <- matrix(Fann / dat$ns, ny, dat$ns)
        set <- with.errs(dat, set, ny, 11)
        pop <- init_pop(dat, set, verbose = FALSE)
        sh <- sim_hist(prep_hist(dat, set, set$errs), Fann)
        expect_lt(reldiff(pop$ESBfinal, sh$esb), 1e-13, label = paste(lbl, "ESB"))
        expect_lt(reldiff(rowSums(pop$CW), sh$cw), 1e-13, label = paste(lbl, "catch"))
        expect_lt(reldiff(pop$SSBfinal, sh$ssb), 1e-13, label = paste(lbl, "SSB"))
        expect_lt(reldiff(rowSums(pop$rec), sh$rec), 1e-13,
                  label = paste(lbl, "recruitment"))
    }
    for(ns in c(1, 4)){
        lb <- function(x) paste0("ns = ", ns, ", ", x)
        for(noisy in c(FALSE, TRUE))
            cmp(lb(paste("noise", noisy)), cons.dat(ns, ny), cons.set(noisy), Fann)
        cmp(lb("weightF != weight"), cons.dat(ns, ny, tvW = TRUE), cons.set(TRUE), Fann)
        d <- cons.dat(ns, ny); d$M <- d$M * seq(0.8, 1.3, length.out = ny)
        cmp(lb("time-varying M"), d, cons.set(TRUE), Fann)
        d <- cons.dat(ns, ny)
        d$sel <- lapply(1:ny, function(y) d$sel[[1]] * seq(0.7, 1, length.out = d$asmax)^(y/ny))
        d$Msel <- lapply(1:ny, function(y) d$Msel[[1]] * (1 + 0.2 * y/ny))
        cmp(lb("time-varying sel/Msel"), d, cons.set(TRUE), Fann)
        d <- cons.dat(ns, ny, tvW = TRUE)
        d$weight <- outer(as.numeric(d$weight), seq(0.9, 1.1, length.out = ny))
        d$weightF <- outer(as.numeric(d$weightF), seq(1.1, 0.9, length.out = ny))
        cmp(lb("time-varying weight"), d, cons.set(TRUE), Fann)
        d <- cons.dat(ns, ny); d$fecun <- seq(0.3, 3, length.out = d$asmax)
        cmp(lb("fecundity at age"), d, cons.set(TRUE), Fann)
        s <- cons.set(TRUE); s$burnin <- 0
        cmp(lb("burnin = 0"), cons.dat(ns, ny), s, Fann)
        ## above Fcrash: the stock collapses to the recruitment floor
        cmp(lb("F > Fcrash"), cons.dat(ns, ny), cons.set(TRUE), Fann * 20)
    }
})

test_that("sim_hist() has correct gradients and recovers a known F", {
    skip_if_not_installed("RTMB")
    skip_on_cran()
    ny <- 12
    for(ns in c(1, 4)) for(fl in c(0.3, 3)){   ## alive / collapsed
        dat <- cons.dat(ns, ny)
        set <- with.errs(dat, cons.set(TRUE), ny, 5)
        pre <- prep_hist(dat, set, set$errs)
        Ftrue <- rep(fl, ny)
        target <- sim_hist(pre, Ftrue)$esb
        f <- function(p) sum((log(sim_hist(pre, exp(p$logF))$esb) - log(target))^2)
        obj <- RTMB::MakeADFun(f, list(logF = log(rep(0.8 * fl, ny))), silent = TRUE)
        g <- obj$gr(obj$par)
        fd <- sapply(seq_along(obj$par), function(i){
            e <- rep(0, length(obj$par)); e[i] <- 1e-6
            (obj$fn(obj$par + e) - obj$fn(obj$par - e)) / 2e-6 })
        lbl <- paste0("ns = ", ns, ", F = ", fl)
        expect_lt(max(abs(g - fd)) / max(abs(g)), 1e-5, label = lbl)
        opt <- nlminb(obj$par, obj$fn, obj$gr,
                      control = list(iter.max = 1e3, eval.max = 1e3))
        expect_lt(max(abs(exp(opt$par) / Ftrue - 1)), 1e-4, label = lbl)
    }
})


## Growth-type groups (R/gtg.R): the vectors at age are stacked over the
## groups, each with 1 / ngtg of the recruits. The same pins as above.
gtg.dat <- function(ns, ny, ngtg = 5, ...){
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- ny; d$ns <- ns; d$ngtg <- ngtg
    for(nm in names(list(...))) d[[nm]] <- list(...)[[nm]]
    check_dat(d, verbose = FALSE)
}

test_that("with growth-type groups the equilibria are each group's", {
    for(ns in c(1, 4)){
        dat <- gtg.dat(ns, 10)
        if(ns > 1) dat$spawning <- seq_len(ns) / sum(seq_len(ns))
        nas <- dat$asmax; i0 <- dat$indage0; ng <- dat$ngtg
        expect_length(dat$weight, nas * ng)
        M <- dat$M[1, dat$as2s] * dat$Msel[[1]]
        idw <- init_dist_weights(ns, nas, i0, dat$spawning)
        for(f in c(0, 0.5)){
            FAA <- f / ns * dat$sel[[1]]
            ## reference: the single-group loop, group by group
            tr <- unlist(lapply(seq_len(ng), function(g){
                i <- (g - 1) * nas + seq_len(nas)
                om.equilibrium(M[i] + FAA[i], nas, ns, i0, dat$spawning, dat$R0 / ng)
            }))
            lbl <- paste0("ns = ", ns, ", F = ", f)
            expect_lt(reldiff(tr, init_dist_r(M, FAA, ns, nas, i0, dat$spawning, dat$R0)),
                      1e-12, label = lbl)
            expect_lt(reldiff(tr, init_dist(M, FAA, dat$R0, dat$spawning, i0, nas)),
                      1e-12, label = lbl)
            expect_lt(reldiff(tr, init_dist_ad(M, FAA, idw, nas, i0, ns, dat$R0)),
                      1e-12, label = lbl)
        }
    }
})

test_that("with growth-type groups sim_pop(), init_pop() and sim_hist() agree", {
    nyr <- 400
    for(ns in c(1, 4)) for(case in c("plain", "pzbm-fecundity")){
        d <- if(case == "plain") gtg.dat(ns, nyr) else
                 gtg.dat(ns, nyr, pzbm = 0.5, fecun = seq(0.3, 3, length.out = 9))
        set <- check_set()
        set$recordLast <- 1; set$burnin <- 300
        set$refYears <- nyr; set$refYearsMSY <- 20
        set <- with.errs(d, set, nyr, 1)
        f <- 0.3
        sp <- sim_pop(log(f), d, set, out = 0)
        d$FM <- matrix(f / ns, nyr, ns)
        ip <- init_pop(d, set, verbose = FALSE)
        expect_lt(reldiff(tail(sp$ESB, 1), tail(ip$ESBfinal, 1)), 1e-6,
                  label = paste0("sim_pop, ns = ", ns, ", ", case))
    }
    ny <- 20
    set.seed(3); Fann <- 0.25 * exp(cumsum(rnorm(ny, 0, 0.12)))
    for(ns in c(1, 4)){
        dat <- gtg.dat(ns, ny)
        dat$FM <- matrix(Fann / ns, ny, ns)
        set <- with.errs(dat, cons.set(TRUE), ny, 11)
        pop <- init_pop(dat, set, verbose = FALSE)
        sh <- sim_hist(prep_hist(dat, set, set$errs), Fann)
        lbl <- paste0("sim_hist, ns = ", ns)
        expect_lt(reldiff(pop$ESBfinal, sh$esb), 1e-13, label = lbl)
        expect_lt(reldiff(rowSums(pop$CW), sh$cw), 1e-13, label = lbl)
        expect_lt(reldiff(rowSums(pop$rec), sh$rec), 1e-13, label = lbl)
    }
})

test_that("sim_hist() with growth-type groups has correct gradients", {
    skip_if_not_installed("RTMB")
    skip_on_cran()
    ny <- 8
    dat <- gtg.dat(2, ny, ngtg = 3)
    set <- with.errs(dat, cons.set(TRUE), ny, 5)
    pre <- prep_hist(dat, set, set$errs)
    target <- sim_hist(pre, rep(0.4, ny))$esb
    f <- function(p) sum((log(sim_hist(pre, exp(p$logF))$esb) - log(target))^2)
    obj <- RTMB::MakeADFun(f, list(logF = log(rep(0.3, ny))), silent = TRUE)
    g <- obj$gr(obj$par)
    fd <- sapply(seq_along(obj$par), function(i){
        e <- rep(0, length(obj$par)); e[i] <- 1e-6
        (obj$fn(obj$par + e) - obj$fn(obj$par - e)) / 2e-6 })
    expect_lt(max(abs(g - fd)) / max(abs(g)), 1e-5)
})

test_that("with spawning in season 3 and M by calendar season the implementations agree", {
    ## dat$M and dat$FM are by calendar season (dat$as2c): sim_pop() (C++),
    ## init_pop() and sim_hist() have to map the age-season groups alike
    ns <- 4; nyr <- 400
    d <- test_stock()
    d$CVlen <- 0.1; d$ny <- nyr; d$ns <- ns; d$spawning <- c(0, 0, 1, 0)
    d$M <- matrix(d$M / ns * c(0.6, 1.4, 0.8, 1.2), nyr, ns, byrow = TRUE)
    dat <- check_dat(d, verbose = FALSE)
    expect_equal(dat$as2c[1:ns], c(3, 4, 1, 2))
    set <- check_set()
    set$recordLast <- 1; set$burnin <- 300
    set$refYears <- nyr; set$refYearsMSY <- 20
    set <- with.errs(dat, set, nyr, 1)
    f <- 0.2
    sp <- sim_pop(log(f), dat, set, out = 0)
    dat$FM <- matrix(f / ns, nyr, ns)
    ip <- init_pop(dat, set, verbose = FALSE)
    expect_lt(reldiff(tail(sp$ESB, 1), tail(ip$ESBfinal, 1)), 1e-6)

    ny <- 20
    set.seed(3); Fann <- 0.25 * exp(cumsum(rnorm(ny, 0, 0.12)))
    d$ny <- ny; d$M <- d$M[1:ny, ]
    dat <- check_dat(d, verbose = FALSE)
    dat$FM <- matrix(Fann / ns, ny, ns)
    s <- with.errs(dat, cons.set(TRUE), ny, 11)
    pop <- init_pop(dat, s, verbose = FALSE)
    sh <- sim_hist(prep_hist(dat, s, s$errs), Fann)
    expect_lt(reldiff(pop$ESBfinal, sh$esb), 1e-13)
    expect_lt(reldiff(rowSums(pop$CW), sh$cw), 1e-13)
})
