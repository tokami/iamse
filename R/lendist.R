## Length distribution within the age-season groups
## ======================================================================
##
## Every process at length is averaged over the length distribution of each
## age-season group (of each growth-type group), and the compositions at
## length are the numbers at age times the probability of the length
## classes (dat$plba). This file builds that distribution once, from:
##
##   - growth: length at age L(a) = Linf (1 - exp(-K (a - t0)));
##   - the spread of Linf (dat$CVlen) and its split into growth-type groups
##     (gtg_groups()). With dat$gtgNodes = "slice" a group is the exact
##     slice of the normal distribution of Linf: since length at age is
##     linear in Linf, the lengths of a group at age a are L(a) (1 + cv z)
##     with z standard normal restricted to the group's slice, and the groups
##     together give exactly the normal distribution, tails included. With
##     "midpoint" (and with one group) the lengths of a group are normal with
##     the group's CV within (dat$CVlen with one group);
##   - the spread of the birth date within a cohort (dat$spawnSD, years): a
##     fish born d years earlier is d years older, so the distribution is the
##     mixture over the birth dates, by Gauss-Hermite quadrature. It matters
##     for the young fish, whose length changes fastest with age;
##   - an offset of age, for the lengths at another time than the middle of
##     the time step (the surveys, dat$surveyTimes; Mstep = "mean").
##
## dat$gtgNodes = "smooth": with exact slices the numbers of the groups are a
## step function of z, and since survival depends on length (Gislason M)
## neighbouring groups can differ by 50%, which makes the compositions lumpy
## at the slice bounds. With "smooth" group g is spread over its neighbours'
## slices by a hat function of the probability u = pnorm(z): linear between
## the slice midpoints c_g = (g - 0.5) / ngtg, flat beyond the outer ones.
## The hats sum to 1 and each has mass 1 / ngtg, so the numbers of every
## group are kept, equal numbers give exactly the normal distribution, and
## the composition is linear in the numbers of the groups, with the numbers
## at z interpolated linearly in u between the groups.

## the CDF of group g's hat (on the probability scale), times ngtg: 0 at
## u = 0, 1 at u = 1
hat_cdf <- function(u, g, n){
    c0 <- (seq_len(n) - 0.5) / n
    q <- function(x) pmax(x, 0)^2 / 2
    if(g == 1) return(n * (u - n * q(u - c0[1]) + n * q(u - c0[2])))
    if(g == n) return(n * (n * q(u - c0[n - 1]) - n * q(u - c0[n])))
    n * n * (q(u - c0[g - 1]) - 2 * q(u - c0[g]) + q(u - c0[g + 1]))
}
## the hat itself, times ngtg (density of group g in u)
hat_pdf <- function(u, g, n){
    c0 <- (seq_len(n) - 0.5) / n
    r <- function(x) pmax(x, 0)
    if(g == 1) return(n * (1 - n * r(u - c0[1]) + n * r(u - c0[2])))
    if(g == n) return(n * (n * r(u - c0[n - 1]) - n * r(u - c0[n])))
    n * n * (r(u - c0[g - 1]) - 2 * r(u - c0[g]) + r(u - c0[g + 1]))
}


#' Length distribution of the age-season groups
#'
#' @description `len_dist()` sets up the length distribution of every
#'   age-season group (stacked over the growth-type groups, see
#'   [check_dat()]); `len_dist_plba()` gives the probability of the length
#'   classes, optionally at an offset of age (e.g. the time of a survey
#'   within the time step), and `len_dist_moment()` the mean of \eqn{L^b}.
#'
#' @param age Age of the age-season groups of one growth-type group, in
#'   age-season order (the middle of each time step).
#' @param Linf,K,t0 Von Bertalanffy growth.
#' @param cv Coefficient of variation of length at age (`dat$CVlen`).
#' @param ngtg Number of growth-type groups.
#' @param nodes `"midpoint"`, `"slice"` or `"smooth"` (`dat$gtgNodes`).
#' @param spawnSD Standard deviation of the birth date within a cohort, in
#'   years (`dat$spawnSD`).
#' @param mids Midpoints of the length classes.
#' @param binwidth Width of the length classes.
#' @param nb Number of quadrature nodes of the birth date. Default 9.
#'
#' @return `len_dist()`: a list describing the distribution;
#'   `len_dist_plba()`: a matrix, one row per age-season group (stacked over
#'   the growth-type groups) and one column per length class, rows summing
#'   to 1; `len_dist_moment()`: the mean of \eqn{L^b} per age-season group.
#'
#' @keywords internal
len_dist <- function(age, Linf, K, t0, cv, ngtg = 1, nodes = "midpoint",
                     spawnSD = 0, mids = NULL, binwidth = 1, nb = 9){
    gg <- gtg_groups(ngtg, cv, nodes)
    exact <- ngtg > 1 && nodes %in% c("slice", "smooth")
    bn <- birth_nodes(spawnSD, nb)
    out <- list(age = age, Linf = Linf, K = K, t0 = t0, cv = cv, ngtg = ngtg,
                exact = exact, smooth = exact && nodes == "smooth", mult = gg$mult, cvw = rep_len(gg$cvw, ngtg),
                u = seq(0, 1, length.out = ngtg + 1), bd = bn$x, bw = bn$w,
                mids = mids, binwidth = binwidth)
    out
}

## nodes and weights of the normal distribution of the birth date
## (Gauss-Hermite, Golub-Welsch); one node without spread
birth_nodes <- function(sd, n = 9){
    if(is.null(sd) || sd <= 0) return(list(x = 0, w = 1))
    J <- matrix(0, n, n)
    off <- sqrt(seq_len(n - 1))
    J[cbind(seq_len(n - 1), seq_len(n - 1) + 1)] <- off
    J[cbind(seq_len(n - 1) + 1, seq_len(n - 1))] <- off
    e <- eigen(J, symmetric = TRUE)
    o <- order(e$values)
    list(x = sd * e$values[o], w = e$vectors[1, o]^2)
}

## length at age of the mean fish (Linf) at birth-date node k and age offset
la_node <- function(ld, off, k){
    a <- pmax(ld$age + off + ld$bd[k] - ld$t0, 0)
    pmax(ld$Linf * (1 - exp(-ld$K * a)), 1e-6)
}

#' @rdname len_dist
#' @param ld The result of `len_dist()`.
#' @param off Offset of age, in years (default 0: the middle of the time
#'   step).
len_dist_plba <- function(ld, off = 0){
    mids <- ld$mids
    edges <- c(mids - ld$binwidth / 2, max(mids) + ld$binwidth / 2)
    nas <- length(ld$age)
    ne <- length(edges)
    one_group <- function(g){
        acc <- 0
        for(k in seq_along(ld$bd)){
            la <- la_node(ld, off, k)
            if(ld$exact){
                ## z of each edge, clamped to the slice, on the probability scale
                z <- outer(1 / la, edges) - 1
                p <- stats::pnorm(z / ld$cv)
                p <- if(ld$smooth) hat_cdf(p, g, ld$ngtg) else
                         (pmin(pmax(p, ld$u[g]), ld$u[g + 1]) - ld$u[g]) * ld$ngtg
            }else{
                mu <- la * ld$mult[g]
                p <- stats::pnorm((matrix(edges, nas, ne, byrow = TRUE) - mu) /
                                  (mu * ld$cvw[g]))
            }
            acc <- acc + ld$bw[k] * (p[, -1, drop = FALSE] - p[, -ne, drop = FALSE])
        }
        acc
    }
    pl <- do.call(rbind, lapply(seq_len(ld$ngtg), one_group))
    pl / rowSums(pl)
}

#' @rdname len_dist
#' @param b Exponent.
#' @param lmin Lengths below `lmin` count as `lmin` (default 0).
len_dist_moment <- function(ld, b, off = 0, lmin = 0){
    unlist(lapply(seq_len(ld$ngtg), function(g){
        acc <- 0
        for(k in seq_along(ld$bd)){
            la <- la_node(ld, off, k)
            m <- if(ld$exact && lmin <= 0) la^b * slice_moment(ld, g, b) else
                 if(ld$exact) slice_moment(ld, g, b, la = la, lmin = lmin) else
                     len_moment(la * ld$mult[g], ld$cvw[g], b, lmin = lmin)
            acc <- acc + ld$bw[k] * m
        }
        acc
    }))
}

## E[(1 + cv z)^b] over slice g of the standard normal (trapezoid on z); with
## gtgNodes = "smooth" over group g's hat. With la (lengths at age of the mean
## fish) and lmin: E[max(la (1 + cv z), lmin)^b], one value per element of la
slice_moment <- function(ld, g, b, n = 401, la = NULL, lmin = 0){
    n0 <- ld$ngtg
    if(ld$smooth){
        lo <- if(g == 1) -8 else stats::qnorm((g - 1.5) / n0)
        hi <- if(g == n0) 8 else stats::qnorm((g + 0.5) / n0)
    }else{
        lo <- max(stats::qnorm(ld$u[g]), -8)
        hi <- min(stats::qnorm(ld$u[g + 1]), 8)
    }
    z <- seq(lo, hi, length.out = n)
    w <- stats::dnorm(z)
    if(ld$smooth) w <- w * hat_pdf(stats::pnorm(z), g, n0)
    w[c(1, n)] <- w[c(1, n)] / 2
    if(!is.null(la))
        return(as.vector(pmax(outer(la, pmax(1 + ld$cv * z, 0)), lmin)^b %*% w) / sum(w))
    sum(w * pmax(1 + ld$cv * z, 0)^b) / sum(w)
}


## the offset of age of a survey: its time within its time step, relative to
## the middle of the step (the age of the age-season groups)
survey_offset <- function(t, ns){
    start <- seq(0, 1 - 1 / ns, 1 / ns)
    s <- max(which(start <= t + 1e-12))
    t - start[s] - 1 / (2 * ns)
}

## the probability of the length classes at the time of survey i
## (dat$plbaI, see check_dat()), or at the middle of the time step
survey_plba <- function(dat, i){
    p <- dat$plbaI[[i]]
    if(is.null(p)) dat$plba else p
}
