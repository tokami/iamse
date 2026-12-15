## est_metrics(): quantities x periods, summaries over the replicates

met.setup <- function(){
    s <- small.setup(nrep = 6, nysim = 12)
    s$dat$ref$Blim <- 0.5 * s$dat$ref$Bmsy
    s$set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = s$set),
                      def_hcr_ref(consF = 0, id = "noF", set. = s$set),
                      def_hcr_ref(consF = "fmsy", fracFmsy = 2, id = "twoFmsy",
                                  set. = s$set))
    s$res <- run_mse(s$dat, s$set, verbose = FALSE)
    s
}

test_that("metric names are quantity and period", {
    expect_equal(parse_metric("risk3_first10"), list(quantity = "risk3", period = "first10"))
    expect_equal(parse_metric("catch"), list(quantity = "catch", period = "all"))
    expect_null(parse_metric("catch_first0"))
    expect_null(parse_metric("PBBlim"))
    ctx <- list(ny = 20, nysim = 12, amax = 8, gen.time = NULL)
    expect_equal(metric_years("first5", ctx), 21:25)
    expect_equal(metric_years("last3", ctx), 30:32)
    expect_equal(metric_years("y4", ctx), 24)
    expect_equal(metric_years("lt", ctx), 22:32)
    expect_equal(metric_years("amax", ctx), 21:28)
    ctx$gen.time <- 2
    expect_equal(metric_years("st", ctx), 21:24)
    expect_error(metric_years("last13", ctx), "outside")
})

test_that("est_metrics() computes the quantities of the replicates", {
    s <- met.setup()
    res <- s$res; dat <- s$dat
    m <- est_metrics(res, dat, mets = c("catch", "catch_last5", "relcatch", "aavc",
                                        "risk", "risk2", "risk3", "bbmsy_y3",
                                        "ffmsy", "trecov", "t2risk", "cmsy"))
    expect_s3_class(m, "met")
    expect_equal(names(m), names(res))
    expect_equal(rownames(m[[1]]), c("catch", "catch_last5", "relcatch", "aavc",
                                     "risk", "risk2", "risk3", "bbmsy_y3",
                                     "ffmsy", "trecov", "t2risk", "cmsy"))
    ny <- dat$ny; yrs <- ny + 1:12
    blim <- dat$ref$Blim[nrow(dat$ref)]
    x <- res$twoFmsy
    cw <- lapply(x, function(r) rowSums(r$CW)[yrs])
    ## catch: Hodges-Lehmann estimate of the replicates' mean catch
    v <- sapply(cw, mean)
    expect_equal(m$twoFmsy["catch", "mu"],
                 unname(wilcox.test(v, conf.int = TRUE)$estimate))
    expect_equal(m$twoFmsy["catch", "n"], 6)
    v5 <- sapply(x, function(r) mean(rowSums(r$CW)[ny + 8:12]))
    expect_equal(m$twoFmsy["catch_last5", "mu"],
                 unname(wilcox.test(v5, conf.int = TRUE)$estimate))
    ## relative to the same replicate of refFmsy
    vr <- sapply(1:6, function(i) sum(cw[[i]]) / sum(rowSums(res$refFmsy[[i]]$CW)[yrs]))
    expect_equal(m$twoFmsy["relcatch", "mu"],
                 unname(wilcox.test(vr, conf.int = TRUE)$estimate))
    expect_equal(unname(m$refFmsy["relcatch", 1:3]), c(1, 1, 1))
    ## no catch: 0, without special-casing the rule's id
    expect_equal(unname(m$noF[c("catch", "relcatch", "aavc"), "mu"]), c(0, 0, 0))
    ## risk: mean over replicates of the proportion of years below Blim
    below <- t(sapply(x, function(r) r$TSBfinal[yrs] < blim))
    expect_equal(m$twoFmsy["risk", "mu"], mean(below))
    expect_equal(m$twoFmsy["risk2", "mu"], mean(apply(below, 1, any)))
    expect_equal(m$twoFmsy["risk3", "mu"], max(colMeans(below)))
    expect_true(all(m$twoFmsy[c("risk", "risk2", "risk3"), "loCI"] <=
                    m$twoFmsy[c("risk", "risk2", "risk3"), "mu"]))
    ## status: quantiles of the replicates' medians
    bb <- sapply(x, function(r) r$TSBfinal[ny + 3] / dat$ref$Bmsy[nrow(dat$ref)])
    expect_equal(unname(m$twoFmsy["bbmsy_y3", 1:3]),
                 unname(quantile(bb, c(0.25, 0.5, 0.75))))
    expect_true(m$twoFmsy["ffmsy", "mu"] > 1.5)
})

test_that("est_metrics() reports the spread with interval = 'range', and as a data frame", {
    s <- met.setup()
    m <- est_metrics(s$res, s$dat, mets = c("catch", "risk"), interval = "range",
                     level = 0.9)
    v <- sapply(s$res$twoFmsy, function(r) mean(rowSums(r$CW)[s$dat$ny + 1:12]))
    expect_equal(unname(m$twoFmsy["catch", 1:3]),
                 unname(quantile(v, c(0.05, 0.5, 0.95))))
    d <- as.data.frame(m)
    expect_equal(nrow(d), 6)
    expect_equal(names(d), c("hcr", "metric", "loCI", "mu", "upCI", "se", "n"))
    expect_output(print(m), "twoFmsy")
    ## all quantities that the results and references allow
    ma <- est_metrics(s$res, s$dat)
    expect_true(all(c("catch", "relcatch", "risk", "risk3", "aavc", "bbmsy") %in%
                    rownames(ma[[1]])))
    expect_false("riskssb" %in% rownames(ma[[1]]))
})

test_that("est_metrics() explains missing references and drops unknown metrics", {
    s <- met.setup()
    d <- s$dat; d$ref$Blim <- NULL
    expect_error(est_metrics(s$res, d, mets = "risk"), "Blim")
    expect_error(est_metrics(s$res["twoFmsy"], s$dat, mets = "relcatch"), "refFmsy")
    expect_message(m <- est_metrics(s$res, s$dat, mets = c("catch", "PBBlim")),
                   "PBBlim")
    expect_equal(rownames(m[[1]]), "catch")
    ## est_cons_mets(): the same replicates for all rules
    cm <- est_cons_mets(s$res, s$dat, mets = c("catch", "relcatch"),
                        sampleSizes = c(0.5, 1))
    expect_length(cm, 2)
    expect_equal(unname(cm[[1]]$refFmsy["relcatch", "mu"]), 1)
    expect_equal(cm[[2]][[1]]["catch", "n"], 6)
})

test_that("metrics have readable labels", {
    expect_equal(metric_label("risk3_last10"), "Risk (max. annual), last 10 years")
    expect_equal(metric_label("catch"), "Catch")
    expect_equal(metric_label("bbmsy_y5"), "B / Bmsy, year 5")
    expect_equal(metric_label("unknown"), "unknown")
})
