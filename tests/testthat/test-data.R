test_that("the default historical F peaks at M of the exploited ages", {
    data("stocklist", package = "iamse", envir = environment())
    dat <- check.dat(stocklist$mlh, verbose = FALSE)
    Ma <- as.numeric(matrix(dat$Msel[[1]], ncol = dat$ns) %*% dat$M[dat$ny, ])
    sela <- rowMeans(matrix(dat$sel[[1]], ncol = dat$ns))
    ## the smoothed effort shape peaks at ~1.01
    expect_equal(max(rowSums(dat$FM)), sum(Ma * sela) / sum(sela),
                 tolerance = 0.02)

    ## the history no longer drives the stock extinct (it used to end at a
    ## total biomass of ~1)
    set <- zero.noise(check.set())
    set$errs <- list(time = get.errs(dat, set, 1:dat$ny),
                     rep = get.errs(dat, set, 1, rep = TRUE))
    pop <- initpop(dat, set, verbose = FALSE)
    expect_gt(sum(pop$TSB[dat$ny, ]), 0.1 * sum(pop$TSB[1, ]))
})

test_that("stocklist does not set the survey hyperstability", {
    data("stocklist", package = "iamse", envir = environment())
    for(st in stocklist){
        expect_false("beta" %in% names(st))
        expect_equal(check.dat(st, verbose = FALSE)$beta, 1)
    }
})

test_that("check.dat sets depletion defaults that est.depletion accepts", {
    data("stocklist", package = "iamse", envir = environment())
    dat <- check.dat(stocklist$mlh, verbose = FALSE)
    expect_equal(dat$depl.quant, "Bmsy")
    expect_equal(dat$depl.prob, 0.5)
})

test_that("gettacs is exported and appends rows", {
    tc <- gettacs(id. = "a", TAC. = 1, obs. = list(obsI = list(1:3, 1:3)))
    tc <- gettacs(tc, id. = "a", TAC. = 2, obs. = list(obsI = list(1:3, 1:3)))
    expect_equal(tc$TAC1, c(1, 2))
    expect_true(all(c("sdi.est2", "sdi.sd2") %in% names(tc)))
})

test_that("def.hcr.index rejects an unsupported assessment interval", {
    skip_if_not_installed("spict")
    expect_error(def.hcr.index(id = "r23x", assessmentInterval = 2),
                 "assessmentInterval")
})

test_that("a single M is the average natural mortality of the adults", {
    data("stocklist", package = "iamse", envir = environment())
    for(st in stocklist){
        dat <- check.dat(st, verbose = FALSE)
        Mg <- dat$M[1, 1] * dat$ns * as.age.season(dat$Msel[[1]])
        expect_equal(adult.mean(Mg, dat$mat), st$M, tolerance = 1e-10)
        ## younger fish have a higher M (Gislason)
        expect_gt(Mg[1], st$M)
    }
    ## seasons: the same adult average
    d <- stocklist$mlh; d$ns <- 4
    dat <- check.dat(d, verbose = FALSE)
    Mg <- dat$M[1, ][(seq_len(dat$asmax) - 1) %% 4 + 1] * 4 *
        as.age.season(dat$Msel[[1]])
    expect_equal(adult.mean(Mg, dat$mat), d$M, tolerance = 1e-10)
    ## without M: Gislason M at age as it is, M is its adult average
    d <- stocklist$mlh; d$M <- NULL
    dat <- check.dat(d, verbose = FALSE)
    Mg <- dat$M[1, 1] * as.age.season(dat$Msel[[1]])
    expect_equal(Mg, getMsel(dat$Linf, dat$K, dat$mids, dat$plba,
                             scale = FALSE)[[1]], tolerance = 1e-10)
})

test_that("pollack Fmsy agrees with a per-recruit calculation", {
    ## with M = 0.282 for the adults, Fmsy was 0.03 when M was applied to
    ## age 0 and scaled down for older fish
    data("stocklist", package = "iamse", envir = environment())
    dat <- check.dat(stocklist$mlh, verbose = FALSE)
    r <- est.ref.levels(dat, check.set())$ref[1, ]
    expect_gt(r$Fmsy, 0.2)
    expect_lt(r$Fmsy, 0.5)
})

test_that("the Fmsy search extends its bound and warns when Fmsy is undefined", {
    f <- function(x) -(x - log(30))^2            ## maximum at F = 30
    expect_equal(exp(search.fmsy(f, fmax = 10, fmax.limit = 100)$maximum), 30,
                 tolerance = 1e-3)
    g <- function(x) x                           ## increases throughout
    expect_gt(exp(search.fmsy(g, fmax = 10, fmax.limit = 100)$maximum), 95)
})

test_that("an annual F vector is spread over the seasons", {
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ns <- 2; d$ny <- 10
    d$FM <- seq(0.1, 1, length.out = 10)
    dat <- check.dat(d, verbose = FALSE)
    expect_equal(dim(dat$FM), c(10, 2))
    expect_equal(rowSums(dat$FM), d$FM)
})

test_that("weight at age follows lwb given per year with a single lwa", {
    data(stocklist, package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ny <- 4
    d$lwb <- c(3, 3, 3.1, 3.1)
    dat <- check.dat(d, verbose = FALSE)
    expect_false(anyNA(dat$weight))
    expect_equal(ncol(dat$weight), 4)
    expect_true(all(dat$weight[-1, 3] > dat$weight[-1, 1]))
})

test_that("check.par() extends with the last value and cuts longer vectors", {
    expect_equal(iamse:::check.par(c(1, 2), 4), c(1, 2, 2, 2))
    expect_equal(iamse:::check.par(5, 3), c(5, 5, 5))
    ## values for projection years (add.future()) are not historical
    expect_equal(iamse:::check.par(1:4, 3), 1:3)
})

test_that("the length-based check.dat() pads a short M matrix", {
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$ns <- 2
    d$M <- matrix(c(0.1, 0.2, 0.15, 0.25), 2, 2, byrow = TRUE)
    dat <- check.dat(d, verbose = FALSE)
    expect_equal(dim(dat$M), c(dat$ny, 2))
    expect_equal(dat$M[dat$ny, ], c(0.15, 0.25))
    d$M <- matrix(0.1, 2, 3)
    expect_error(check.dat(d, verbose = FALSE), "dimensions")
})

test_that("observation periods longer than the history give a warning", {
    data("stocklist", package = "iamse", envir = environment())
    d <- stocklist$mlh
    d$nyC <- d$ny + 5
    expect_warning(dat <- check.dat(d, verbose = FALSE), "nyC")
    expect_equal(dat$nyC, dat$ny)
})
