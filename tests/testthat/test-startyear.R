## dat$startYear is a label: the observations and plots carry calendar years,
## everything else is unchanged

sy.setup <- function(startYear = 1, ny = 30){
    d <- test_stock(); d$ny <- ny; d$CVlen <- 0.1
    d$startYear <- startYear
    dat <- check_dat(d, verbose = FALSE)
    set <- check_set(); set$seed <- 1
    set$noise$time$R <- c(0.5, 0.3, 1)
    set$noise$time$I <- c(0.2, 0, 1); set$noise$time$C <- c(0.05, 0, 1)
    set$noise$time$CmvA <- c(0.1, 0, 1); set$noise$time$ImvA <- c(0.2, 0, 1)
    set.seed(1)
    set$errs <- list(time = get_errs(dat, set, 1:dat$ny),
                     rep = get_errs(dat, set, 1, rep = TRUE))
    list(dat = dat, set = set)
}
strip_years <- function(o) rapply(o, function(x){
    if(!is.null(dim(x))) rownames(x) <- NULL
    x
}, how = "replace")

test_that("check_dat() sets startYear and checks it", {
    expect_equal(check_dat(test_stock(), verbose = FALSE)$startYear, 1)
    d <- test_stock(); d$startYear <- 1980.5
    expect_error(check_dat(d, verbose = FALSE), "startYear")
})

test_that("the observations are labelled by calendar year, values unchanged", {
    a <- sy.setup(); b <- sy.setup(1980)
    a$set$sampling <- b$set$sampling <- list(CA = list(n = 100))
    a$set$errs$time$eS <- b$set$errs$time$eS <- seq_len(a$dat$ny) * 7
    oa <- init_pop(a$dat, a$set, verbose = FALSE)$obs
    ob <- init_pop(b$dat, b$set, verbose = FALSE)$obs
    ny <- a$dat$ny
    expect_equal(rownames(ob$obsCA), as.character(1980:(1979 + ny)))
    expect_equal(rownames(ob$obsIA[[1]]), as.character(as.numeric(rownames(oa$obsIA[[1]])) + 1979))
    expect_equal(ob$timeC, oa$timeC + 1979)
    expect_equal(ob$timeI[[1]], oa$timeI[[1]] + 1979)
    nt <- function(o) o[setdiff(names(o), c("timeC", "timeI", "timeE"))]
    expect_equal(strip_years(nt(ob)), strip_years(nt(oa)))
})

test_that("run_mse() gives the same results with any startYear", {
    a <- sy.setup(); b <- sy.setup(1980)
    set <- a$set; set$errs <- NULL
    set$nysim <- 4; set$nrep <- 2
    set$sampling <- list(CA = list(n = 100))
    dat <- est_ref_levels(a$dat, set, stochastic = FALSE)
    datb <- dat; datb$startYear <- 1980
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set), def_hcr_conscat(),
                    def_hcr_index())
    ra <- run_mse(dat, set, verbose = FALSE)
    rb <- run_mse(datb, set, verbose = FALSE)
    for(h in names(ra)) for(i in 1:2){
        expect_equal(rb[[h]][[i]]$TSB, ra[[h]][[i]]$TSB)
        expect_equal(rb[[h]][[i]]$tacs$TAC, ra[[h]][[i]]$tacs$TAC)
        expect_equal(unname(rb[[h]][[i]]$obs$obsCA), unname(ra[[h]][[i]]$obs$obsCA))
    }
    o <- rb[[1]][[1]]$obs
    yl <- as.character(1979 + dat$ny + set$nysim)
    expect_equal(utils::tail(rownames(o$obsCA), 1), yl)
    expect_equal(utils::tail(rownames(o$obsIA[[1]]), 1), yl)
    expect_equal(utils::tail(o$timeC, 1), 1979 + dat$ny + set$nysim)

    ## plots: calendar years on the x axis
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    plot_iamse_ts(datb, set, rb)
    expect_equal(graphics::par("usr")[1:2] > 1900, c(TRUE, TRUE))
    plot_iamse_refs(datb)
    expect_true(graphics::par("usr")[1] > 1900)
})

test_that("assessment rules see calendar years and give the same advice", {
    skip_on_cran()
    a <- sy.setup(); b <- sy.setup(1980)
    oa <- init_pop(a$dat, a$set, verbose = FALSE)$obs
    ob <- init_pop(b$dat, b$set, verbose = FALSE)$obs
    if(requireNamespace("spict", quietly = TRUE) &&
       requireNamespace("mgcv", quietly = TRUE)){
        h <- def_hcr_spict(id = "spict")
        expect_equal(h(ob, NULL, list())$TAC1, h(oa, NULL, list())$TAC1,
                     tolerance = 1e-4)
    }
    if(requireNamespace("smsR", quietly = TRUE)){
        da <- smsr_data(oa); db <- smsr_data(ob)
        expect_equal(as.numeric(db$years), as.numeric(da$years) + 1979)
        expect_equal(db$Catchobs, da$Catchobs, ignore_attr = TRUE)
        expect_equal(db$Surveyobs, da$Surveyobs, ignore_attr = TRUE)
        ## year-valued settings in calendar years
        db2 <- smsr_data(ob, conf = list(blocks = c(1980, 1995)))
        da2 <- smsr_data(oa, conf = list(blocks = c(1, 16)))
        expect_equal(db2$bidx, da2$bidx)
    }
})

test_that("conditioning sets startYear to the first matched assessment year", {
    d <- check_dat(test_stock(), verbose = FALSE)
    expect_equal(set_start_year(d, 1980)$startYear, 1980)
    d$startYear <- 1975
    expect_message(set_start_year(d, 1980), "1975")
    expect_silent(set_start_year(d, 1980, verbose = FALSE))
})
