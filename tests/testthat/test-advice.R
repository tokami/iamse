## From the advice to F: implementation noise and the stock-recruitment
## parameters of the year

advice.setup <- function(..., nysim = 5){
    d <- utils::modifyList(test_stock(), list(CVlen = 0.1, ny = 20, ...))
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set()
    set$refN <- 1; set$refYears <- 100
    set$nysim <- nysim; set$nrep <- 1; set$seed <- 1
    list(dat = dat, set = set)
}

test_that("implementation noise applies to rules that advise F", {
    for(ns in c(1, 2)){
        s <- advice.setup(ns = ns)
        dat <- est_ref_levels(s$dat, s$set, stochastic = FALSE)
        set <- s$set
        set$hcr <- list(def_hcr_ref(consF = 0.2, set. = set))
        fm <- function(set){
            r <- run_mse(dat, set, verbose = FALSE)[[1]][[1]]
            list(F = rowSums(r$FM)[dat$ny + 1:set$nysim],
                 e = r$errs$time$eImp[dat$ny + 1:set$nysim] * r$errs$rep$eImp)
        }
        expect_equal(fm(set)$F, rep(0.2, set$nysim))
        set$noise$time$Imp <- c(0.3, 0, 1)
        set$noise$rep$Imp <- c(0.1, 0, 1)
        x <- fm(set)
        expect_true(all(x$e != 1))
        expect_equal(x$F, 0.2 * x$e)
        ## also between the assessments
        set$assessmentInterval <- 2
        set$hcr <- list(def_hcr_ref(consF = 0.2, set. = set))
        x <- fm(set)
        expect_equal(x$F, 0.2 * x$e)
    }
})

test_that("a TAC is converted to F with the year's recBeta", {
    ## spawning in season 2, after the advice in season 1: get_f() has to
    ## predict the recruits, which are caught in the same year
    s <- advice.setup(ns = 2, spawning = c(0, 1), Ls50 = 1, Ls95 = 2)
    dat <- s$dat
    phi <- sbr(0, dat)
    dat$SR <- "ricker"
    dat$bp <- 5 / phi                     ## slope at the origin
    b0 <- log(5) / (dat$R0 * phi)         ## unfished recruitment R0
    dat$FM[] <- 0.05
    tac <- hcr(function(obs, tacs = NULL, pars = NULL)
        get_tacs(tacs. = tacs, id. = "tac", TAC. = tac.val, obs. = obs), id = "tac")
    set <- s$set
    set$hcr <- list(tac)
    run <- function(dat, set){
        dat$ref <- data.frame(Fmsy = rep(0.2, dat$ny), Bmsy = 1, MSY = 1)
        r <- run_mse(dat, set, verbose = FALSE)[[1]][[1]]
        rowSums(r$CW)[dat$ny + 1:set$nysim]
    }
    dat$recBeta <- b0
    pop <- init_pop(dat, set, verbose = FALSE)
    tac.val <- 0.5 * mean(tail(rowSums(pop$CW), 3))
    environment(tac)$tac.val <- tac.val
    expect_equal(run(dat, set), rep(tac.val, set$nysim), tolerance = 1e-3)
    ## noise on recBeta
    set$noise$time$Beta <- c(0.5, 0, 1)
    expect_equal(run(dat, set), rep(tac.val, set$nysim), tolerance = 1e-3)
    ## one value per year
    set$noise$time$Beta <- c(0, 0, 0)
    dat$recBeta <- b0 * seq(0.5, 2, length.out = dat$ny)
    expect_equal(run(dat, set), rep(tac.val, set$nysim), tolerance = 1e-3)
})
