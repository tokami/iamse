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
## NULL; for the surveys (i: the survey) the element may be a list with one
## specification per survey (NULL: that survey is not sampled)
sample_spec <- function(set, what, i = NULL){
    s <- set$sampling[[what]]
    if(is.null(s)) return(NULL)
    if(per_survey(s)){
        if(!what %in% c("IL", "IA"))
            stop("set$sampling$", what, " has to be one specification (one per survey only for IL and IA).",
                 call. = FALSE)
        if(is.null(i)){
            for(j in seq_along(s)) if(!is.null(s[[j]])) one_spec(s[[j]], what)
            return(invisible(NULL))
        }
        s <- s[[min(i, length(s))]]
        if(is.null(s)) return(NULL)
    }
    one_spec(s, what)
}

## a list of specifications (one per survey) rather than one
per_survey <- function(s) is.list(s) && length(s) > 0 && is.null(names(s)) &&
                              all(vapply(s, function(x) is.null(x) || is.list(x), logical(1)))

one_spec <- function(s, what){
    type <- if(is.null(s[["type"]])) "multinomial" else s[["type"]]
    if(identical(type, "survey")){
        if(what != "IL")
            stop("set$sampling$", what, ": type = \"survey\" is only available for IL.", call. = FALSE)
        return(survey_spec(s))
    }
    if(!identical(type, "multinomial"))
        stop("set$sampling$", what, "$type has to be \"multinomial\" or \"survey\".", call. = FALSE)
    n <- s[["n"]]
    theta <- if(is.null(s[["theta"]])) Inf else s[["theta"]]
    if(!is.numeric(n) || length(n) != 1 || !is.finite(n) || n < 1)
        stop("set$sampling$", what, "$n has to be the number of fish sampled per year.",
             call. = FALSE)
    if(!is.numeric(theta) || length(theta) != 1 || is.na(theta) || theta <= 0)
        stop("set$sampling$", what, "$theta has to be positive (Inf: multinomial).",
             call. = FALSE)
    list(type = "multinomial", n = round(n), theta = theta)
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


## sample the compositions of obs; the rows are named by calendar year,
## year y + yoff (yoff = dat$startYear - 1; or are the years 1..nrow);
## `year` restricts to the rows of one year y (advance_pop()).
## The age compositions are first read with the ageing error
## (set$ageError, deterministic), then sampled.
sample_obs <- function(obs, set, eS, year = NULL,
                       what = c("CL", "CA", "IL", "IA"), surveys = NULL,
                       yoff = 0){
    yrs <- function(m) if(!is.null(rownames(m)))
                           suppressWarnings(as.integer(rownames(m))) - yoff else seq_len(nrow(m))
    rows_of <- function(m) if(is.null(year)) seq_len(nrow(m)) else which(yrs(m) == year)
    sv <- function(l) if(is.null(surveys)) seq_along(l) else intersect(surveys, seq_along(l))

    ## ageing error
    if(!is.null(set$ageError)){
        read <- function(m){
            if(is.null(m) || nrow(m) == 0) return(m)
            j <- rows_of(m)
            if(length(j)) m[j, ] <- m[j, , drop = FALSE] %*% age_error_matrix(set$ageError, ncol(m))
            m
        }
        if("CA" %in% what){
            obs$obsCA <- read(obs$obsCA)
            for(s in seq_along(obs$obsCAS)) obs$obsCAS[[s]] <- read(obs$obsCAS[[s]])
        }
        if("IA" %in% what) for(i in sv(obs$obsIA)) obs$obsIA[[i]] <- read(obs$obsIA[[i]])
    }

    if(!use_sampling(set) || is.null(eS)) return(obs)
    one <- function(m, what, k, i = NULL){
        spec <- sample_spec(set, what, i)
        if(is.null(m) || is.null(spec) || nrow(m) == 0) return(m)
        j <- rows_of(m)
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
    if("IL" %in% what)
        for(i in sv(obs$obsIL)){
            spec <- sample_spec(set, "IL", i)
            if(identical(spec$type, "survey")) obs <- survey_obs(obs, i, spec, eS, rows_of, yrs)
            else obs$obsIL[[i]] <- one(obs$obsIL[[i]], "IL", 100 + i, i)
        }
    if("IA" %in% what)
        for(i in sv(obs$obsIA)) obs$obsIA[[i]] <- one(obs$obsIA[[i]], "IA", 200 + i, i)
    obs
}


## ---------------------------------------------------------------------------
## Ageing error
## ---------------------------------------------------------------------------

#' Ageing error matrix
#'
#' @description The probability of reading age \eqn{j} (columns) for a fish
#'   of true age \eqn{i} (rows), ages 0 to `n - 1`, the last a plus group.
#'   `set$ageError` is either a number, the standard deviation (years) of a
#'   normal reading error, discretised to the ages (the youngest and oldest
#'   ages take the tails), or the matrix itself.
#'
#' @param x `set$ageError`.
#' @param n Number of ages.
#'
#' @return An `n x n` matrix whose rows sum to 1.
#'
#' @keywords internal
age_error_matrix <- function(x, n){
    if(is.matrix(x)){
        if(any(dim(x) != n))
            stop("set$ageError has to be a ", n, " x ", n, " matrix (true ages x read ages).",
                 call. = FALSE)
        return(x / rowSums(x))
    }
    if(x <= 0) return(diag(n))
    a <- seq_len(n) - 1
    up <- c(a[-n] + 0.5, Inf)
    lo <- c(-Inf, a[-1] - 0.5)
    t(vapply(a, function(i) stats::pnorm(up, i, x) - stats::pnorm(lo, i, x), numeric(n)))
}

## check set$ageError (check_set())
check_age_error <- function(x){
    ok <- (is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 0) ||
        (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x) && all(is.finite(x)) &&
         all(x >= 0) && all(rowSums(x) > 0))
    if(!ok) stop("set$ageError has to be the sd of the reading error (years) or a square ",
                 "matrix of the probabilities of the read ages (columns) given the true ages (rows).",
                 call. = FALSE)
    invisible(TRUE)
}


## ---------------------------------------------------------------------------
## A trawl survey: hauls, subsampling, raising
## ---------------------------------------------------------------------------

## defaults and checks of a survey specification (set$sampling$IL with
## type = "survey")
survey_spec <- function(s){
    def <- list(type = "survey", nhaul = 50, pPres = 1, sdHaul = 1, sdYear = 0,
                sdSeg = 0, Lseg = NA_real_, wseg = 20, Lall = Inf, nsub = Inf, qh = 1,
                L50 = NA_real_, L95 = NA_real_, Ldome = Inf, wdome = 50)
    bad <- setdiff(names(s), names(def))
    if(length(bad))
        stop("set$sampling$IL: unknown element(s) ", paste(bad, collapse = ", "),
             " of a survey (type = \"survey\").", call. = FALSE)
    s <- utils::modifyList(def, s)
    pos <- function(nm, zero = FALSE){
        v <- s[[nm]]
        if(!is.numeric(v) || length(v) != 1 || is.na(v) || (if(zero) v < 0 else v <= 0))
            stop("set$sampling$IL$", nm, " has to be ", if(zero) "non-negative" else "positive",
                 ".", call. = FALSE)
    }
    pos("nhaul"); pos("qh"); pos("wseg"); pos("wdome"); pos("nsub")
    pos("sdHaul", TRUE); pos("sdYear", TRUE); pos("sdSeg", TRUE)
    if(!is.numeric(s$pPres) || length(s$pPres) != 1 || !(s$pPres > 0 && s$pPres <= 1))
        stop("set$sampling$IL$pPres has to be in (0, 1].", call. = FALSE)
    if(xor(is.na(s$L50), is.na(s$L95)) || (!is.na(s$L50) && s$L95 <= s$L50))
        stop("set$sampling$IL: give both L50 and L95 (L95 > L50) of the gear selectivity, or none.",
             call. = FALSE)
    s$nhaul <- round(s$nhaul)
    s
}

## gear selectivity at length: logistic retention and a dome above Ldome
survey_gear_sel <- function(L, s){
    sel <- if(is.na(s$L50)) rep(1, length(L)) else logistic_len(L, s$L50, s$L95)
    sel * ifelse(L > s$Ldome, exp(-((L - s$Ldome) / s$wdome)^2), 1)
}

## multivariate hypergeometric draw of k[h] fish from the counts x[h, ]
## (vectorised over hauls h)
rmvhyper_rows <- function(x, k){
    out <- matrix(0, nrow(x), ncol(x))
    left <- rowSums(x)
    need <- pmin(k, left)
    for(j in which(colSums(x) > 0)){
        ok <- need > 0 & x[, j] > 0
        if(any(ok)){
            draw <- stats::rhyper(sum(ok), x[ok, j], left[ok] - x[ok, j], need[ok])
            out[ok, j] <- draw
            need[ok] <- need[ok] - draw
        }
        left <- left - x[, j]
    }
    out
}

#' Simulate a trawl survey
#'
#' @description `sample_survey()` simulates the hauls of a survey in one
#'   year from the expected numbers at length (`obsIL`): the gear's
#'   selectivity at length, a year effect of catchability (log-normal,
#'   `sdYear`), a patchy local density (log-normal between hauls, `sdHaul`,
#'   and hauls outside the distribution, `1 - pPres`), size segregation
#'   (every haul tilts the length composition, `sdSeg`, around `Lseg` over
#'   `wseg` cm, unbiased at every length) and Poisson catches. Fish of
#'   `Lall` cm and more are all measured, of the smaller ones at most `nsub`
#'   per haul (a random subsample), raised to the haul's catch. All effects
#'   have mean 1, so the expected catch per haul at length is `qh` times the
#'   expected numbers times the gear selectivity.
#'
#' @param x Expected numbers at length (one row of `obsIL`).
#' @param mids Length classes.
#' @param spec Survey specification, see [check_set()].
#' @param seed Seed.
#'
#' @return A list with `cpue` (raised mean catch per haul at length, divided
#'   by `qh`, i.e. an index on the scale of `x`) and `measured` (the number
#'   of fish measured per length class).
#'
#' @keywords internal
sample_survey <- function(x, mids, spec, seed){
    x <- pmax(as.numeric(x), 0)
    x[!is.finite(x)] <- 0
    H <- spec$nhaul
    nl <- length(x)
    with_seed(seed, {
        pL <- x * survey_gear_sel(mids, spec)
        yeff <- exp(stats::rnorm(1, -spec$sdYear^2 / 2, spec$sdYear))
        pres <- stats::rbinom(H, 1, spec$pPres)
        dens <- exp(stats::rnorm(H, -spec$sdHaul^2 / 2, spec$sdHaul)) * pres / spec$pPres
        Lseg <- if(is.na(spec$Lseg)) sum(pL * mids) / max(sum(pL), 1e-300) else spec$Lseg
        z <- (mids - Lseg) / spec$wseg
        g <- stats::rnorm(H, 0, spec$sdSeg)
        w <- exp(outer(g, z) - 0.5 * spec$sdSeg^2 * matrix(z^2, H, nl, byrow = TRUE))
        lam <- spec$qh * yeff * dens * w * matrix(pL, H, nl, byrow = TRUE)
        catch <- matrix(stats::rpois(length(lam), lam), H)
        small <- mids < spec$Lall
        meas <- catch
        raised <- catch
        if(any(small) && is.finite(spec$nsub)){
            cs <- catch[, small, drop = FALSE]
            nsm <- rowSums(cs)
            meas[, small] <- rmvhyper_rows(cs, rep(spec$nsub, H))
            raise <- ifelse(nsm > spec$nsub, nsm / spec$nsub, 1)
            raised[, small] <- meas[, small] * raise
        }
        list(cpue = colMeans(raised) / spec$qh, measured = colSums(meas))
    })
}

## the survey of obsIL[[i]] in the rows of the year(s): the CPUE at length
## replaces the expected numbers, the numbers measured go to obs$obsILn[[i]]
survey_obs <- function(obs, i, spec, eS, rows_of, yrs){
    m <- obs$obsIL[[i]]
    if(is.null(m) || nrow(m) == 0) return(obs)
    if(is.null(obs$obsILn)) obs$obsILn <- vector("list", length(obs$obsIL))
    n <- if(length(obs$obsILn) >= i) obs$obsILn[[i]] else NULL
    if(is.null(n)) n <- m * 0
    if(nrow(n) < nrow(m)) n <- rbind(n, m[(nrow(n) + 1):nrow(m), , drop = FALSE] * 0)
    mids <- suppressWarnings(as.numeric(colnames(m)))
    if(anyNA(mids)) stop("survey_obs(): obsIL needs the length classes as column names.")
    for(j in rows_of(m)){
        sj <- eS[yrs(m)[j]]
        if(!is.finite(sj)) next
        r <- sample_survey(m[j, ], mids, spec, (sj + 100 + i) %% 2147483647)
        m[j, ] <- r$cpue
        n[j, ] <- r$measured
    }
    obs$obsIL[[i]] <- m
    obs$obsILn[i] <- list(n)
    obs
}
