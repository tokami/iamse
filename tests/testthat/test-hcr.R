test_that("def_hcr_*() return HCR objects and leave the global environment alone", {
    rm(list = intersect(c("noF", "refFmsy"), ls(globalenv())), envir = globalenv())
    h <- def_hcr_ref()
    expect_true(is_hcr(h))
    expect_equal(attr(h, "id"), "noF")
    expect_equal(attr(h, "type"), "f")
    expect_false(exists("noF", envir = globalenv()))
    expect_equal(hcr_ids(list(h, def_hcr_ref(consF = "fmsy"),
                              def_hcr_ref(fracFmsy = 0.8),
                              def_hcr_ref(consF = 0.3))),
                 c("noF", "refFmsy", "refFmsy_0.8", "consF_0.3"))
    ## legacy: assign into an environment on request
    e <- new.env()
    def_hcr_ref(env = e)
    expect_true(is_hcr(e$noF))
})

test_that("HCRs do not carry the settings list", {
    set <- check_set()
    set$errs <- list(big = rnorm(1e5))
    h <- def_hcr_ref(set. = set)
    expect_false(exists("set.", envir = environment(h), inherits = FALSE))
    ## the large set$errs does not travel with the rule (sent to every worker)
    size <- function(x) length(serialize(x, NULL))
    expect_lt(size(h) - size(def_hcr_ref(set. = check_set())), 1e4)
})

test_that("hcr() validates and as_hcr_list() normalises set$hcr", {
    f <- function(obs, tacs = NULL, pars = NULL) get_tacs(tacs, "a", 1, obs)
    expect_error(hcr(function(x) x, id = "a"), "obs, tacs and pars")
    expect_error(hcr(f), "'id'")
    a <- hcr(f, id = "a")
    expect_output(print(a), "<HCR> a")
    expect_named(iamse:::as_hcr_list(a), "a")
    expect_error(iamse:::as_hcr_list(list(a, a)), "duplicated")
    expect_error(iamse:::as_hcr_list("doesNotExist"), "not found")
    ## a plain function with an id attribute, as in earlier versions
    attr(f, "id") <- "b"
    expect_named(iamse:::as_hcr_list(list(f)), "b")
    ## names of functions in the global environment, as in earlier versions
    assign("legacyHCR", f, envir = globalenv())
    on.exit(rm("legacyHCR", envir = globalenv()))
    expect_message(l <- iamse:::as_hcr_list("legacyHCR"), "deprecated")
    expect_named(l, "b")
})

test_that("run_mse() takes HCR objects, custom F rules, and keeps a user's conscat", {
    s <- small.setup(nrep = 1, nysim = 2)
    halfF <- hcr(function(obs, tacs = NULL, pars = NULL)
        get_tacs(tacs. = tacs, id. = "halfF", F. = 0.5 * pars$fmsy, obs. = obs),
        id = "halfF", type = "f")
    s$set$hcr <- list(def_hcr_ref(fracFmsy = 0.5, set. = s$set), halfF)
    res <- run_mse(s$dat, s$set, verbose = FALSE)
    expect_named(res, c("refFmsy_0.5", "halfF"))
    expect_equal(res$halfF[[1]]$FM, res$refFmsy_0.5[[1]]$FM)
    ## the realised catch is recorded as the TAC of a rule that sets F
    ny <- s$dat$ny
    expect_equal(res$halfF[[1]]$tacs$TAC1,
                 rowSums(res$halfF[[1]]$CW)[ny + 1:2])

    ## run_mse() used to redefine "conscat" with the defaults in the global
    ## environment, overwriting a user's rule of that name
    assign("conscat", "user object", envir = globalenv())
    on.exit(rm("conscat", envir = globalenv()))
    run_mse(s$dat, s$set, verbose = FALSE)
    expect_identical(get("conscat", envir = globalenv()), "user object")
})

test_that("the fallback of an assessment rule is captured when it is defined", {
    skip_if_not_installed("spict")
    fb <- def_hcr_conscat(id = "myFallback", constantC = 123)
    h <- def_hcr_spict_ices(nonconvHCR = fb)
    expect_identical(get("nonconvHCR", envir = environment(h)), fb)
    h2 <- def_hcr_spict(nonconvHCR = fb)
    expect_identical(get("nonconvHCR", envir = environment(h2)), fb)
    ## default: constant catch with the defaults
    h3 <- def_hcr_spict_ices()
    expect_equal(hcr_ids(get("nonconvHCR", envir = environment(h3))), "conscat")
})

test_that("def_hcr_spict() gives its own advice with the released spict", {
    skip_if_not_installed("spict")
    skip_if_not_installed("mgcv")
    ## it fell back in every assessment: set.bref() is not in the released
    ## spict, and get.TAC() rejected the default breakpoint c(0, NA)
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh; d$ny <- 30; d$CVlen <- 0.1
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set(); set$seed <- 1
    set$noise$time$I <- c(0.2, 0, 1); set$noise$time$C <- c(0.05, 0, 1)
    set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    obs <- init_pop(dat, set, verbose = FALSE)$obs
    tc <- def_hcr_spict(id = "spict")(obs, NULL, list())
    expect_true(tc$conv)
    expect_equal(tc$id, "spict")
    expect_true(is.finite(tc$TAC1) && tc$TAC1 > 0)
    if(!exists("set.bref", envir = asNamespace("spict"), inherits = FALSE))
        expect_error(def_hcr_spict(brule = 1), "pubFF")
})

## escapement rules ---------------------------------------------------------

esc.setup <- function(ns = 1){
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- 20; d$ns <- ns
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set()
    set$refYears <- 100
    dat <- est_ref_levels(dat, set)
    dat$ref$Blim <- 0.5 * dat$ref$Bmsy
    set$nysim <- 8; set$nrep <- 1
    list(dat = dat, set = set)
}

test_that("def_hcr_escape() checks its arguments and names the rule", {
    set <- check_set()
    expect_equal(hcr_ids(list(def_hcr_escape(set. = set))), "escape_blim")
    expect_equal(hcr_ids(list(def_hcr_escape("bmsy", frac = 1.5, Fcap = "fmsy",
                                             set. = set))),
                 "escape_1.5bmsy_capFmsy")
    expect_equal(attr(def_hcr_escape(set. = set), "type"), "escapement")
    expect_output(print(def_hcr_escape(set. = set)), "escapement biomass")
    expect_error(def_hcr_escape("b0", set. = set), "target")
    expect_error(def_hcr_escape(frac = -1, set. = set), "frac")
    expect_error(def_hcr_escape(Fcap = "f0.1", set. = set), "Fcap")
})

test_that("an escapement rule leaves its target and records the catch", {
    s <- esc.setup()
    dat <- s$dat; set <- s$set
    set$hcr <- list(def_hcr_escape("bmsy", set. = set),
                    def_hcr_escape("bmsy", Fcap = 0.1, set. = set),
                    def_hcr_escape(3 * dat$ref$Bmsy[dat$ny], set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    ny <- dat$ny
    yrs <- ny + 1:set$nysim
    x <- res[["escape_bmsy"]][[1]]
    ## TSBfinal is the biomass at the start of a year: at the end of every
    ## projection year (start of the next) the stock is at Bmsy
    nx <- set$nysim - 1
    expect_equal(x$TSBfinal[yrs[-1]] / dat$ref$Bmsy[ny], rep(1, nx),
                 tolerance = 0.01)
    ## the realised catch is the TAC
    expect_equal(x$tacs$TAC1, rowSums(x$CW)[yrs], tolerance = 1e-8)
    ## the cap holds
    xc <- res[["escape_bmsy_capF0.1"]][[1]]
    expect_true(all(rowSums(xc$FM)[yrs] <= 0.1 + 1e-8))
    ## below the target: no fishing
    x0 <- res[[3]][[1]]
    expect_true(all(rowSums(x0$FM)[yrs] < 1e-8))
    expect_true(all(x0$tacs$TAC1 < 1e-6))
})

test_that("an escapement rule works with seasons and needs Blim for 'blim'", {
    s <- esc.setup(ns = 4)
    dat <- s$dat; set <- s$set
    set$hcr <- list(def_hcr_escape(set. = set))
    res <- run_mse(dat, set, verbose = FALSE)
    x <- res[[1]][[1]]
    yrs <- dat$ny + 1:set$nysim
    expect_equal(x$TSBfinal[yrs[-1]] / dat$ref$Blim[dat$ny],
                 rep(1, set$nysim - 1), tolerance = 0.01)
    dat$ref$Blim <- NULL
    expect_error(suppressWarnings(run_mse(dat, set, verbose = FALSE)), "Blim")
})
