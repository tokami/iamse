## Processes given at age (without growth parameters) are stored like the
## length-derived ones: vectors in age-season order, lists for sel and Msel

atage.setup <- function(ns = 4){
    data("stocklist", package = "iamse", envir = environment())
    d0 <- stocklist$mlh
    d0$ns <- ns
    d0$ny <- 30
    dl <- check.dat(d0, verbose = FALSE)
    A <- dl$amax + 1
    asm <- function(v) matrix(v, A, ns, byrow = TRUE)  ## ages x seasons
    keep <- c("ny", "ns", "amax", "R0", "h", "SR", "spawning", "pzbm",
              "recGamma", "fecun", "surveyTimes", "q")
    da <- dl[intersect(keep, names(dl))]
    da$mat <- asm(dl$mat)
    da$sel <- list(asm(dl$sel[[1]]))
    da$Msel <- asm(dl$Msel[[1]])
    da$weight <- asm(dl$weight)
    da$weightF <- asm(dl$weightF)
    da$M <- dl$M
    da$FM <- dl$FM
    ## without growth parameters the spawning maturity is the proportion mature
    dl$matw <- dl$mat
    list(age = check.dat(da, verbose = FALSE), len = dl, asm = asm)
}

test_that("age x season matrices are stored in age-season order", {
    s <- atage.setup()
    for(nm in c("mat", "matw", "weight", "weightF", "M"))
        expect_equal(s$age[[nm]], s$len[[nm]], info = nm)
    expect_true(is.list(s$age$Msel))
    expect_equal(s$age$Msel, s$len$Msel)
    expect_equal(s$age$sel, s$len$sel)
    expect_true(all(sapply(s$age$selI, length) == s$age$asmax))
})

test_that("a stock given at age runs like the same stock given at length", {
    s <- atage.setup()
    set <- check.set()
    set$refYears <- 60
    set$refYearsMSY <- 20
    ia <- initpop(s$age, set, verbose = FALSE)
    il <- initpop(s$len, set, verbose = FALSE)
    expect_equal(ia$SSB, il$SSB)
    expect_equal(ia$CW, il$CW)
    expect_equal(ia$obs$propMature, il$obs$propMature)
    set$errs <- list(time = get.errs(s$age, set, 1:60),
                     rep = get.errs(s$age, set, 1, rep = TRUE))
    pa <- simpop(log(0.3), s$age, set, out = 0)
    pl <- simpop(log(0.3), s$len, set, out = 0)
    expect_equal(pa$ESB, pl$ESB)
    expect_equal(pa$CW, pl$CW)
})

test_that("at-age inputs accept one value per age and a scalar M", {
    d <- check.dat(list(ny = 10, ns = 2, amax = 4, M = 0.3,
                        mat = plogis(0:4 - 2), sel = plogis(0:4 - 1),
                        weight = (1:5)^2, R0 = 1e4, h = 0.8),
                   verbose = FALSE)
    expect_equal(d$mat, rep(plogis(0:4 - 2), each = 2))
    expect_equal(d$weight, rep((1:5)^2, each = 2))
    expect_equal(dim(d$M), c(10, 2))
    expect_equal(sum(d$M[1, ]), 0.3)
    ## without Msel, M is the same at all ages
    expect_equal(d$Msel, list(rep(1, 10)))
    ip <- initpop(d, check.set(), verbose = FALSE)
    expect_true(all(is.finite(ip$TSBfinal)))
    ## running check.dat() again changes nothing
    expect_equal(check.dat(d, verbose = FALSE)[names(d)], d)
})

test_that("at-age inputs with the wrong dimensions are refused", {
    expect_error(check.dat(list(ns = 2, amax = 4, mat = matrix(0.5, 4, 2)),
                           verbose = FALSE), "dat\\$mat")
    expect_error(check.dat(list(ns = 2, amax = 4, sel = 1:7),
                           verbose = FALSE), "dat\\$sel")
})

test_that("add.future() stores age x season matrices in age-season order", {
    s <- atage.setup(ns = 2)
    sel <- s$asm(s$len$sel[[1]])
    d <- add.future(s$age, nyears = 5, sel = sel)
    expect_equal(d$sel[[s$age$ny + 1]], s$len$sel[[1]])
})
