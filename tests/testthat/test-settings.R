test_that("check.set() keeps noise that is given", {
    set <- list(noise = list(time = list(I = c(0.3, 0, 1), R = c(0.6, 0.4, 1)),
                             rep = list(I = c(0.1, 0, 0), M = c(0.1, 0, 1))))
    set <- check.set(set)
    ## the index noise used to be reset unless the old set$noiseI was given
    expect_equal(set$noise$time$I, c(0.3, 0, 1))
    expect_equal(set$noise$rep$I, c(0.1, 0, 0))
    expect_equal(set$noise$time$R, c(0.6, 0.4, 1))
    expect_equal(set$noise$rep$M, c(0.1, 0, 1))
    ## check.set() is idempotent
    expect_identical(check.set(set), set)
})

test_that("check.set() fills missing noise and replaces malformed noise", {
    set <- check.set()
    slots <- c("R", "F", "M", "H", "R0", "Alpha", "Beta", "Mat", "Sel", "W",
               "Imp", "C", "I", "CmvA", "CmvL", "ImvA", "ImvL", "E")
    for(type in c("time", "rep")){
        expect_setequal(names(set$noise[[type]]), slots)
        for(slot in slots) expect_equal(set$noise[[type]][[slot]], c(0, 0, 0))
    }

    set <- list(noise = list(time = list(F = c(0.2, 0)), rep = list(C = "a")))
    expect_output(set <- check.set(set), "set\\$noise\\$time\\$F")
    expect_equal(set$noise$time$F, c(0, 0, 0))
    expect_equal(set$noise$rep$C, c(0, 0, 0))
})

test_that("check.set() validates refMethod", {
    expect_equal(check.set(list(refMethod = "median"))$refMethod, "median")
    expect_output(set <- check.set(list(refMethod = "mode")), "refMethod")
    expect_equal(set$refMethod, "mean")
    ## refYears < 100 no longer resets a valid refMethod
    expect_output(set <- check.set(list(refYears = 50, refMethod = "median")),
                  "refYears")
    expect_equal(set$refMethod, "median")
})
