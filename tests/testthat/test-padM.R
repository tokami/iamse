test_that("pad.M repeats the last year with its seasons in order", {
    M <- matrix(c(1, 2, 3,
                  4, 5, 6), nrow = 3, ncol = 2)  # last year: (3, 6)
    P <- pad.M(M, 7, 2)
    expect_equal(dim(P), c(7, 2))
    expect_equal(P[1:3, ], M)
    expect_equal(P[4:7, ], matrix(c(3, 6), 4, 2, byrow = TRUE))
})

test_that("pad.M works for more than two seasons and one row", {
    M <- matrix(c(0.1, 0.2, 0.3, 0.4), nrow = 1)
    P <- pad.M(M, 5, 4)
    expect_equal(P, matrix(c(0.1, 0.2, 0.3, 0.4), 5, 4, byrow = TRUE))
})

test_that("pad.M keeps rows beyond nyears and checks its input", {
    M <- matrix(1:10, 5, 2)
    expect_identical(pad.M(M, 3, 2), M)
    expect_error(pad.M(1:4, 3, 2), "not a matrix")
    expect_error(pad.M(M, 7, 3), "columns")
})

test_that("check.dat extends a short M matrix season by season", {
    ## age-based input (no growth parameters), where check.dat() pads M
    dat0 <- list(ny = 6, ns = 2, amax = 5,
                 M = matrix(c(0.1, 0.2, 0.3, 0.4), nrow = 2, ncol = 2))  # last year (0.2, 0.4)
    invisible(capture.output(d <- suppressWarnings(check.dat(dat0, verbose = FALSE))))
    expect_equal(dim(d$M), c(6, 2))
    expect_equal(unname(d$M[1:2, ]), dat0$M)
    expect_equal(unname(d$M[3:6, ]), matrix(c(0.2, 0.4), 4, 2, byrow = TRUE))
})
