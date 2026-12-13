## Smoke tests of the plotting functions, and of the palette.

plot.setup <- local({
    cache <- NULL
    function(){
        if(is.null(cache)){
            s <- small.setup(nrep = 3, nysim = 4)
            s$dat$ref$Blim <- 0.5 * s$dat$ref$Bmsy
            s$set$hcr <- list(def.hcr.ref(consF = 0, set. = s$set),
                              def.hcr.ref(consF = "fmsy", set. = s$set),
                              def.hcr.ref(fracFmsy = 0.5, set. = s$set))
            s$res <- run.mse(s$dat, s$set, verbose = FALSE)
            cache <<- s
        }
        cache
    }
})

with.device <- function(expr){
    f <- tempfile(fileext = ".pdf")
    grDevices::pdf(f)
    on.exit({grDevices::dev.off(); unlink(f)})
    force(expr)
}

test_that("the palette has the documented order and alpha", {
    expect_equal(iamse.cols(3), c("#0769A2", "#DD7614", "#076E23"))
    expect_length(iamse.cols(), 8)
    expect_equal(substr(iamse.cols(1, alpha = 0.5), 8, 9), "80")
    expect_equal(iamse.cols(9)[9], iamse.cols(1))   ## recycled
    expect_equal(iamse.col("ink"), "#0B2545")
})

test_that("the colour of a rule does not depend on the rules shown", {
    all <- c("noF", "refFmsy", "refFmsy_0.5")
    full <- iamse:::hcr.cols(all, all, NULL)
    sub <- iamse:::hcr.cols(all, c("refFmsy_0.5"), NULL)
    expect_equal(unname(sub), unname(full[3]))
})

test_that("all plotting functions run", {
    s <- plot.setup()
    dat <- s$dat; set <- s$set; res <- s$res
    with.device({
        for(q in c("FM", "CW", "TSB", "SSB", "ESB", "TAC", "R"))
            expect_silent(plotiamse.ts(dat, set, res, quant = q))
        expect_silent(plotiamse.ts(dat, set, res, quant = "TSB", rel = TRUE,
                                   reps = 1:2, hcrs = "refFmsy"))
        expect_silent(plotiamse(dat, set, res))
        expect_silent(plotiamse(dat, set, res, rel = TRUE))
        expect_silent(plotiamse.kobe(dat, set, res))
        expect_silent(plotiamse.boxplot(dat, set, res))
        expect_silent(plotiamse.boxplot(dat, set, res, quant = "TSB", rel = TRUE))
        expect_silent(plotiamse.refs(dat))
        expect_silent(plotiamse.lh(dat))
        expect_silent(plotiamse.cw(dat, set, res))
        expect_silent(plotiamse.b(dat, set, res))
        expect_silent(plotiamse.f(dat, set, res))
        mets <- suppressWarnings(est.metrics(res, dat, set, mets = c("catch", "risk")))
        expect_null(plotiamse.tradeoff(mets, c("catch", "risk")))
    })
})

test_that("the time series values are relative to the replicate's references", {
    s <- plot.setup()
    x <- s$res[[2]]
    v <- iamse:::ts.values(x, "FM", rel = TRUE)
    v0 <- iamse:::ts.values(x, "FM", rel = FALSE)
    expect_equal(as.numeric(v[1, ]),
                 as.numeric(v0[1, ]) / x[[1]]$refs$Fmsy[seq_len(ncol(v0))])
})

test_that("plotiamse.conditioning() runs, with and without replicates", {
    ny <- 10
    mk <- function(nrep){
        m <- function(x) matrix(x * exp(rnorm(nrep * ny, 0, 0.1)), nrep, ny)
        structure(list(FM = m(0.3), esb = m(1000), cw = m(200), rec = m(1e5),
                       obs = list(years = 2001:2010, ffmsy = rep(1, ny),
                                  bbmsy = rep(1.2, ny),
                                  bbmsy.ci = cbind(lo = rep(0.8, ny), up = rep(1.6, ny)),
                                  cmsy = rep(0.9, ny)),
                       fmsy = 0.3, esbmsy = 900, msy = 220),
                  class = c("iamse.cond", "list"))
    }
    with.device({
        expect_null(plotiamse.conditioning(mk(1)))
        expect_null(plotiamse.conditioning(mk(4), reps = TRUE))
        x <- mk(3); x$obs$bbmsy.ci <- NULL   ## objects from before bbmsy.ci
        expect_null(plotiamse.conditioning(x))
    })
})
