## Sampling of the composition data (catch and survey at length and age)
## ======================================================================
##
## By default a composition is the expected numbers at length or age times
## log-normal noise (set$noise$time$CmvL & co.). With set$sampling, n fish
## are sampled per year from that composition: multinomial, or
## Dirichlet-multinomial with precision theta (overdispersed: an effective
## sample size below n). The observation is then the sampled numbers
## (counts), as in real length or age samples.
##
## The randomness comes from one seed per year, drawn with the other noise
## of the year (errs$time$eS, only when sampling is used, so that results
## without sampling stay the same), and the samples are drawn under that seed
## with the Mersenne-Twister generator, independent of the main stream:
## every rule of a replicate sees the same samples (common random numbers)
## and serial and parallel runs agree.


## the sampling specification of a composition ("CL", "CA", "IL", "IA") or
## NULL
sample_spec <- function(set, what){
    s <- set$sampling[[what]]
    if(is.null(s)) return(NULL)
    n <- s[["n"]]
    theta <- if(is.null(s[["theta"]])) Inf else s[["theta"]]
    if(!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 1)
        stop("set$sampling$", what, "$n has to be the number of fish sampled per year.",
             call. = FALSE)
    if(!is.numeric(theta) || length(theta) != 1 || is.na(theta) || theta <= 0)
        stop("set$sampling$", what, "$theta has to be positive (Inf: multinomial).",
             call. = FALSE)
    list(n = round(n), theta = theta)
}


## is any composition sampled?
use_sampling <- function(set){
    any(vapply(c("CL", "CA", "IL", "IA"), function(w) !is.null(set$sampling[[w]]),
               logical(1)))
}


## evaluate expr under a seed of the Mersenne-Twister generator, then restore
## the generator and the stream
with_seed <- function(seed, expr){
    kind <- RNGkind()
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old <- if(had) get(".Random.seed", envir = globalenv()) else NULL
    on.exit({
        RNGkind(kind[1], kind[2], kind[3])
        if(had) assign(".Random.seed", old, envir = globalenv())
        else if(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv())
    })
    suppressWarnings(set.seed(seed, kind = "Mersenne-Twister",
                              normal.kind = "Inversion", sample.kind = "Rejection"))
    expr
}


#' Sample a composition
#'
#' @description `sample_comp()` draws `n` fish from a composition (numbers
#'   at length or age): multinomial, or Dirichlet-multinomial with precision
#'   `theta` (the proportions are first drawn from a Dirichlet distribution
#'   with parameters `theta * p`). See `set$sampling` in [check_set()].
#'
#' @param x Expected composition (non-negative).
#' @param spec List with `n` (fish per sample) and `theta` (`Inf`:
#'   multinomial).
#' @param seed Seed of the sample.
#'
#' @return The sampled numbers per class (sum `n`), or zeros if `x` is
#'   empty.
#'
#' @keywords internal
sample_comp <- function(x, spec, seed){
    p <- pmax(as.numeric(x), 0)
    p[!is.finite(p)] <- 0
    if(sum(p) <= 0) return(p * 0)
    p <- p / sum(p)
    with_seed(seed, {
        if(is.finite(spec$theta)){
            g <- stats::rgamma(length(p), shape = spec$theta * p)
            if(sum(g) > 0) p <- g / sum(g)
        }
        as.numeric(stats::rmultinom(1, spec$n, p))
    })
}


## sample the rows of a composition matrix; years: the year of each row,
## k: a different stream for each kind of composition in the same year
sample_rows <- function(m, years, spec, eS, k){
    if(is.null(m) || is.null(spec) || is.null(eS)) return(m)
    for(j in seq_len(nrow(m))){
        sj <- eS[years[j]]
        if(is.finite(sj)) m[j, ] <- sample_comp(m[j, ], spec, (sj + k) %% 2147483647)
    }
    m
}


## sample the compositions of obs; the rows are named by year (or are the
## years 1..nrow); `year` restricts to the rows of one year (advance_pop())
sample_obs <- function(obs, set, eS, year = NULL,
                       what = c("CL", "CA", "IL", "IA"), surveys = NULL){
    if(!use_sampling(set) || is.null(eS)) return(obs)
    yrs <- function(m) if(!is.null(rownames(m)))
                           suppressWarnings(as.integer(rownames(m))) else seq_len(nrow(m))
    one <- function(m, what, k){
        spec <- sample_spec(set, what)
        if(is.null(m) || is.null(spec) || nrow(m) == 0) return(m)
        j <- if(is.null(year)) seq_len(nrow(m)) else which(yrs(m) == year)
        if(length(j) == 0) return(m)
        m[j, ] <- sample_rows(m[j, , drop = FALSE], yrs(m)[j], spec, eS, k)
        m
    }
    if("CL" %in% what) obs$obsCL <- one(obs$obsCL, "CL", 1)
    if("CA" %in% what){
        obs$obsCA <- one(obs$obsCA, "CA", 2)
        ## seasonal catch at age: n fish per season, a stream per season
        for(s in seq_along(obs$obsCAS)) obs$obsCAS[[s]] <- one(obs$obsCAS[[s]], "CA", 300 + s)
    }
    sv <- function(l) if(is.null(surveys)) seq_along(l) else intersect(surveys, seq_along(l))
    if("IL" %in% what)
        for(i in sv(obs$obsIL)) obs$obsIL[[i]] <- one(obs$obsIL[[i]], "IL", 100 + i)
    if("IA" %in% what)
        for(i in sv(obs$obsIA)) obs$obsIA[[i]] <- one(obs$obsIA[[i]], "IA", 200 + i)
    obs
}
