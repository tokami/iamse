## Growth-type groups (GTG)
## ======================================================================
##
## With dat$ngtg > 1 the recruits are split into ngtg groups that differ in
## Linf (Hordyk et al. 2016, LB-SPR). Every process at length (weight,
## maturity, selectivity, fecundity, Gislason M) is evaluated at the
## group's own length at age, and the groups keep their identity over their
## life, so length-selective fishing removes the fast growers (Lee's
## phenomenon) and the survivors are smaller at age.
##
## Layout: every quantity at age is a vector in age-season order *stacked*
## over the groups, group 1 first: element (g - 1) * asmax + i is age-season
## group i of GTG g. dat$asmax stays the number of age-season groups of one
## GTG; the number of groups follows from the length of a vector
## (n_gtg()). The groups are equally likely (the quantiles of the normal
## distribution of Linf), so each receives 1 / ngtg of the recruits and no
## function needs the proportions. Processes that act per element (mortality,
## catch, biomass sums, observations sum_at_age(), catch at length
## N %*% plba) need no change; only ageing, recruitment and the equilibrium
## age distributions (the plus group) work group by group.


#' Growth-type groups of a stock
#'
#' @description `gtg_groups()` returns the Linf multipliers of `ngtg`
#'   equally likely growth-type groups of the normal distribution of Linf
#'   with coefficient of variation `cv`, and the coefficient of variation of
#'   length within each group that makes up the rest of the variance, so that
#'   the CV of length at age stays `cv`.
#'
#'   With `nodes = "midpoint"` (default) a group sits at the midpoint in
#'   probability of its slice, `qnorm((i - 0.5) / ngtg)`, and all groups have
#'   the same CV within. With `nodes = "slice"` it sits at the mean of the
#'   normal within its equal-probability slice and has that slice's own
#'   variance (larger in the outer slices), so that the mixture keeps the
#'   tails of the normal distribution (the construction of TropFishR2).
#'   [check_dat()] then uses the exact length distribution of each slice
#'   (`len_dist()`), not a normal with the slice's variance, whose tails
#'   would be too thin beyond about 2.5 standard deviations. With
#'   `nodes = "smooth"` a group is spread over its own and its neighbours'
#'   slices by a hat function of the probability (`len_dist()`), and sits
#'   at the mean and has the variance of that hat.
#'
#' @param ngtg Number of groups.
#' @param cv Coefficient of variation of length at age (`dat$CVlen`).
#' @param nodes `"midpoint"`, `"slice"` or `"smooth"`, see above
#'   (`dat$gtgNodes`).
#'
#' @return A list with `z` (standard normal nodes), `mult` (Linf of
#'   the group relative to Linf, `1 + cv * z`) and `cvw` (CV of length within
#'   a group: one value, or one per group with `nodes = "slice"` or
#'   `"smooth"`).
#'
#' @keywords internal
gtg_groups <- function(ngtg, cv, nodes = c("midpoint", "slice", "smooth")){
    nodes <- match.arg(nodes)
    if(ngtg == 1) return(list(z = 0, mult = 1, cvw = cv))
    if(nodes == "midpoint"){
        z <- stats::qnorm((seq_len(ngtg) - 0.5) / ngtg)
        ## variance of length within a group: the rest of cv^2
        cvw <- cv * sqrt(max(1 - mean(z^2), 0))
    }else if(nodes == "smooth"){
        ## mean and variance of z under each group's hat (midpoint rule in u)
        u <- (seq_len(2e4) - 0.5) / 2e4
        zu <- stats::qnorm(u)
        z <- v <- numeric(ngtg)
        for(g in seq_len(ngtg)){
            h <- hat_pdf(u, g, ngtg)
            z[g] <- sum(h * zu) / sum(h)
            v[g] <- sum(h * zu^2) / sum(h) - z[g]^2
        }
        cvw <- cv * sqrt(pmax(v, 0)) / (1 + cv * z)
    }else{
        ## conditional mean and variance of a standard normal in each slice
        q <- stats::qnorm(seq(0, 1, length.out = ngtg + 1))
        dq <- stats::dnorm(q)
        qd <- ifelse(is.finite(q), q * dq, 0)
        z <- ngtg * (dq[-(ngtg + 1)] - dq[-1])
        v <- 1 + ngtg * (qd[-(ngtg + 1)] - qd[-1]) - z^2
        ## the sd of length within group g relative to its mean length
        cvw <- cv * sqrt(pmax(v, 0)) / (1 + cv * z)
    }
    mult <- 1 + cv * z
    if(any(mult <= 0))
        stop("dat$CVlen is too large for growth-type groups: the smallest ",
             "group would have a negative Linf.", call. = FALSE)
    list(z = z, mult = mult, cvw = cvw)
}


## number of growth-type groups of a vector at age
n_gtg <- function(x, asmax){
    n <- length(x) %/% asmax
    if(n < 1 || n * asmax != length(x))
        stop("A vector at age has length ", length(x), ", which is not a ",
             "multiple of the number of age-season groups (", asmax, ").",
             call. = FALSE)
    n
}


## positions of the recruits (indage0) of every group
gtg_rec_idx <- function(ngtg, asmax, indage0) indage0 + (seq_len(ngtg) - 1) * asmax


#' Advance numbers-at-age by one season
#'
#' @description Continuous ageing step of the operating model: every
#'   age-season group moves up one group, the last two are pooled into the
#'   plus group and the recruitment group is emptied; with growth-type groups
#'   (a vector stacked over the groups, see [check_dat()]) group by group.
#'   `rec_naas()` adds the recruits, split equally over the growth-type
#'   groups. AD-safe (used by [sim_hist()]).
#'
#' @param NAAS Numbers per age-season group (stacked over the growth-type
#'   groups).
#' @param asmax Number of age-season groups of one growth-type group.
#' @param indage0 Index of the recruitment group.
#' @param rec Recruitment.
#'
#' @return The numbers after ageing (`age_naas()`) or with the recruits
#'   (`rec_naas()`).
#'
#' @name age_naas
#' @keywords internal
age_naas <- function(NAAS, asmax, indage0){
    age1 <- function(N){
        out <- c(N[1], N[1:(asmax-2)], N[asmax] + N[asmax-1])
        out[indage0] <- 0
        out
    }
    ng <- length(NAAS) %/% asmax
    if(ng <= 1) return(age1(NAAS))
    do.call("c", lapply(seq_len(ng), function(g)
        age1(NAAS[(g - 1) * asmax + seq_len(asmax)])))
}


#' @rdname age_naas
rec_naas <- function(NAAS, rec, asmax, indage0){
    ng <- length(NAAS) %/% asmax
    if(ng <= 1){
        NAAS[indage0] <- rec
    }else{
        NAAS[gtg_rec_idx(ng, asmax, indage0)] <- rec / ng
    }
    NAAS
}


## the mean over the groups of a vector at age (one value per age-season
## group)
gtg_mean <- function(x, asmax){
    ng <- length(x) %/% asmax
    if(ng <= 1) return(x)
    rowMeans(matrix(x, asmax, ng))
}


#' Sums and means at age
#'
#' @description `sum_at_age()` sums a quantity of the age-season groups
#'   (stacked over growth-type groups, see [age_naas()]) by age,
#'   `mean_at_age()` averages it; a matrix with one row per age-season group
#'   is summed over its columns too. They replace `by(x, as2a, sum)` and
#'   `by(x, as2a, mean)`, which were most of the time of [init_pop()] and
#'   [advance_pop()].
#'
#' @param x numeric vector or matrix, one element (row) per element of
#'   `as2a`.
#' @param as2a age of each age-season group (`dat$as2a`), `1:amax`.
#'
#' @return numeric vector, one value per age.
#'
#' @keywords internal
sum_at_age <- function(x, as2a){
    x <- matrix(as.numeric(x), nrow = length(as2a))
    unname(rowSums(rowsum(x, as2a, reorder = TRUE)))
}

#' @rdname sum_at_age
#' @keywords internal
season_at_age <- function(x, as2a){
    ## one column per season (column of x): ages x seasons
    x <- matrix(as.numeric(x), nrow = length(as2a))
    unname(rowsum(x, as2a, reorder = TRUE))
}

#' @rdname sum_at_age
#' @keywords internal
at_seasons <- function(x, ns, asmax, spawning){
    ## a quantity of the age-season groups by age (since birth) and calendar
    ## season: ages x seasons. The cohort born in the (main) spawning season
    ## ssp occupies group a * ns + ((s - ssp) mod ns) + 1 in season s; mean
    ## over the growth-type groups
    ssp <- which.max(spawning)
    x <- gtg_mean(as.numeric(x), asmax)
    vapply(seq_len(ns), function(s) x[seq(((s - ssp) %% ns) + 1, asmax, ns)],
           numeric(asmax %/% ns))
}

#' @rdname sum_at_age
#' @keywords internal
mean_at_age <- function(x, as2a){
    unname(as.numeric(rowsum(as.numeric(x), as2a, reorder = TRUE))) / tabulate(as2a)
}


## the calendar season of each age-season group (as2s: the season since
## birth) when the cohort is born in the main spawning season (the largest
## element of dat$spawning, as at_seasons()). dat$FM and dat$M are by
## calendar season. With spawning in several seasons the cohorts born in the
## other seasons are in another calendar season at the same age-season
## group; they get the F and M of the main one (an approximation).
cal_season <- function(as2s, ns, spawning){
    ssp <- if(is.numeric(spawning) && length(spawning) == ns && any(spawning > 0))
               which.max(spawning) else 1
    ((as2s - 1 + ssp - 1) %% ns) + 1
}

## dat$as2c, or the season since birth for data lists from before it
as2c_of <- function(dat) if(is.null(dat$as2c)) dat$as2s else dat$as2c
