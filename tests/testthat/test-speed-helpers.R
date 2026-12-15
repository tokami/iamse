## the fast replacements of by(), rbind.data.frame() and MASS::mvrnorm()
## give the same results as the originals

test_that("sum_at_age() and mean_at_age() equal by()", {
    set.seed(1)
    ## growth-type groups: as2a stacked over the groups, seasons within age
    as2a <- rep(rep(1:5, each = 2), 3)
    x <- runif(length(as2a))
    m <- matrix(runif(length(as2a) * 2), ncol = 2)
    expect_equal(sum_at_age(x, as2a), as.numeric(by(x, as2a, sum)))
    expect_equal(sum_at_age(m, as2a), as.numeric(by(m, as2a, sum)))
    expect_equal(mean_at_age(x, as2a), as.numeric(by(x, as2a, mean)))
})

test_that("get_tacs() appends rows as rbind() did", {
    obs <- list(obsI = list(1:5, 1:5))
    t1 <- get_tacs(NULL, "a", c(1, 2), obs, F. = c(0.1, 0.2))
    t2 <- get_tacs(t1, "b", c(3, 4), obs, F. = c(0.3, 0.4))
    expect_s3_class(t2, "data.frame")
    expect_equal(nrow(t2), 2)
    expect_equal(t2$TAC2, c(2, 4))
    expect_equal(t2$id, c("a", "b"))
    expect_identical(t2$conv, c(FALSE, FALSE))
    expect_equal(t2, rbind(t1, get_tacs(NULL, "b", c(3, 4), obs, F. = c(0.3, 0.4))))
    ## a rule that adds a column to its table: the rbind() error as before
    t1$extra <- 1
    expect_error(get_tacs(t1, "b", c(3, 4), obs, F. = c(0.3, 0.4)))
})

test_that("multivariate noise without sd keeps the random stream", {
    dat <- check_dat(test_stock(), verbose = FALSE)
    set.seed(3); a <- gen_noise(4, 0, 0.5, 1, mv = TRUE, dat = dat); ra <- runif(1)
    set.seed(3); MASS::mvrnorm(4, rep(0, dat$amax + 1),
                               matrix(0, dat$amax + 1, dat$amax + 1)); rb <- runif(1)
    expect_equal(a, matrix(1, 4, dat$amax + 1))
    expect_identical(ra, rb)
})
