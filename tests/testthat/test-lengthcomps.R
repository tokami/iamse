## set$lengthComps = FALSE leaves out the compositions at length, and
## nothing else changes

test_that("set$lengthComps = FALSE drops obsCL/obsIL only", {
    s <- small.setup(nrep = 2, nysim = 4)
    dat <- s$dat; set <- s$set
    skip_if(is.null(dat$plba))
    set$noise$time$I <- c(0.2, 0, 1)
    set$noise$time$CmvL <- c(0.2, 0, 1)
    set$hcr <- list(def_hcr_ref(consF = "fmsy", set. = set), def_hcr_index(id = "r23"))
    expect_true(check_set()$lengthComps)
    a <- run_mse(dat, set, verbose = FALSE)
    set$lengthComps <- FALSE
    b <- run_mse(dat, set, verbose = FALSE)
    expect_false(is.null(a[[1]][[1]]$obs$obsCL))
    expect_false(is.null(a[[1]][[1]]$obs$obsIL))
    expect_null(b[[1]][[1]]$obs$obsCL)
    expect_null(b[[2]][[2]]$obs$obsIL)
    drop_len <- function(r) lapply(r, lapply, function(x){
        x$obs$obsCL <- NULL; x$obs$obsIL <- NULL; x })
    expect_equal(drop_len(unclass(a)), drop_len(unclass(b)), ignore_attr = TRUE)
    ## sampling of compositions at length that are not made
    set$sampling <- list(CL = list(n = 100), CA = list(n = 100))
    expect_no_error(run_mse(dat, set, verbose = FALSE))
})
