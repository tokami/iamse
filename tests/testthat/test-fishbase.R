## fishbase_stock(): the computations are tested on small tables (offline);
## one test queries FishBase if rfishbase is installed

fb.tabs <- function(){
    list(
        popgrowth = data.frame(Loo = c(100, 120, NA, 90), K = c(0.2, 0.15, 0.3, NA),
                               to = c(-0.5, -0.1, NA, NA), Type = "TL",
                               Lm = c(55, NA, NA, NA), tmax = NA),
        length_weight = data.frame(a = c(0.006, 0.008), b = c(3.1, 3.0), Type = "TL"),
        maturity = data.frame(Lm = c(50, 60, 70, 200), Type1 = "TL",
                              Sex = c("female", "unsexed", "male", "female")),
        estimate = data.frame(a = 0.007, b = 3.05, K = 0.18, AgeMax = 20,
                              Winf = NA, MaxLengthTL = 150),
        species = data.frame(Length = 150, LongevityWild = 22),
        spawning = data.frame(Jan = c(0, 111), Feb = c(111, 111), Mar = c(111, 0),
                              Apr = 0, May = 0, Jun = 0, Jul = 0, Aug = 0,
                              Sep = 0, Oct = 0, Nov = 0, Dec = c(0, 111)))
}

test_that("fb_params() takes medians of the studies and the FishBase estimates", {
    d <- fb_params(fb.tabs(), "Gadus test", ns = 4)
    src <- attr(d, "sources")
    expect_equal(d$Linf, exp(mean(log(c(100, 120)))))   ## rows with Loo and K
    expect_equal(d$K, exp(mean(log(c(0.2, 0.15)))))
    expect_equal(d$t0, -0.3)
    expect_equal(c(d$lwa, d$lwb), c(0.007, 3.05))       ## estimate first
    expect_equal(d$Lm50, 55)                            ## female/unsexed, < Linf
    expect_equal(d$Lm95, 1.1 * 55)
    expect_equal(d$amax, 22)                            ## observed longevity first
    expect_equal(d$M, 4.899 * 22^(-0.916))
    ## Jan, Feb, Mar (season 1) and Dec (season 4) spawning months
    expect_equal(d$spawning, c(4, 0, 0, 1) / 5)
    expect_equal(c(d$Ls50, d$Ls95), c(d$Lm50, d$Lm95))
    expect_true(all(c("Linf", "K", "M", "Ls50") %in% src$parameter))
    expect_match(src$source[src$parameter == "Ls50"], "assumption")
    ## a valid stock
    dat <- check_dat(d, verbose = FALSE)
    expect_equal(dat$ns, 4)
    expect_true(all(is.finite(dat$weight)))
})

test_that("fb_params() prefers the observed maximum age and reports disagreement", {
    ## sprat: estimate 21 years, observed 6
    tabs <- fb.tabs()
    tabs$estimate$AgeMax <- 21
    tabs$species$LongevityWild <- 6
    expect_message(d <- fb_params(tabs, "Sprattus test"), "differ")
    expect_equal(d$amax, 6)
    expect_match(attr(d, "sources")$source[attr(d, "sources")$parameter == "amax"],
                 "in the wild")
    ## without the observed one: the growth studies, then the estimate
    tabs$species$LongevityWild <- NA
    tabs$popgrowth$tmax <- c(5, 7, NA, NA)
    expect_message(d <- fb_params(tabs, "Sprattus test"), "differ")
    expect_equal(d$amax, 6)
    tabs$popgrowth$tmax <- NA
    expect_silent(d <- fb_params(tabs, "Sprattus test"))
    expect_equal(d$amax, 21)
    ## no message if amax is given
    tabs$species$LongevityWild <- 6
    expect_silent(fb_params(tabs, "Sprattus test", extra = list(amax = 5)))
})

test_that("fb_params() falls back on empirical relationships", {
    tabs <- fb.tabs()
    tabs$popgrowth <- NULL
    tabs$maturity <- NULL
    tabs$estimate$AgeMax <- NA
    tabs$species$LongevityWild <- NA
    d <- fb_params(tabs, "Gadus test")
    expect_equal(d$Linf, 10^(0.044 + 0.9841 * log10(150)))
    expect_equal(d$K, 0.18)
    expect_equal(d$t0, -10^(-0.3922 - 0.2752 * log10(d$Linf) - 1.038 * log10(d$K)))
    expect_equal(d$Lm50, 10^(0.8979 * log10(d$Linf) - 0.0782))
    expect_equal(d$amax, ceiling(d$t0 + 3 / d$K))
    expect_equal(d$M, 4.118 * d$K^0.73 * d$Linf^(-0.33))
    expect_null(d$spawning)                             ## ns = 1
    ## no growth at all
    tabs$estimate$K <- NA
    expect_error(fb_params(tabs, "Gadus test"), "no growth parameters")
})

test_that("fb_params() uses given values, also for the derived ones", {
    d <- fb_params(fb.tabs(), "Gadus test", Ls50 = 30, Ls95 = 40,
                   extra = list(Linf = 80, amax = 10, h = 0.6))
    expect_equal(d$Linf, 80)
    expect_equal(d$amax, 10)
    expect_equal(d$M, 4.899 * 10^(-0.916))
    expect_equal(c(d$Ls50, d$Ls95), c(30, 40))
    expect_equal(d$h, 0.6)
    src <- attr(d, "sources")
    expect_equal(src$source[src$parameter == "Linf"], "given")
    expect_error(fb_params(fb.tabs(), "x", Ls50 = 40, Ls95 = 30), "Ls95")
})

test_that("fishbase_stock() asks for rfishbase when it is missing", {
    local_mocked_bindings(fb_available = function() FALSE)
    expect_error(fishbase_stock("Gadus morhua"), "install.packages")
})

test_that("fishbase_stock() parameterises a stock from FishBase", {
    skip_on_cran()
    skip_on_ci()
    skip_if_not_installed("rfishbase")
    d <- tryCatch(suppressMessages(fishbase_stock("Solea solea", ns = 2,
                                                  verbose = FALSE)),
                  error = function(e) skip(paste("FishBase not available:",
                                                 conditionMessage(e))))
    expect_equal(d$species, "Solea solea")
    expect_true(all(c("Linf", "K", "t0", "lwa", "lwb", "Lm50", "amax", "M") %in% names(d)))
    expect_length(d$spawning, 2)
    expect_true(all(is.finite(check_dat(d, verbose = FALSE)$weight)))
    expect_error(suppressMessages(fishbase_stock("Gadus notaspecies")), "not found")
})
