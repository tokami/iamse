## -------------------------------------------------------------------------
## Conditioning an iamse operating model on a fitted assessment model
## -------------------------------------------------------------------------


#' @name init_dist_ad
#'
#' @title AD-safe initial age distribution
#'
#' @description Vectorised, automatic-differentiation-safe equivalent of
#'   [init_dist_r()]. `init_dist_r()` assigns into a plain numeric matrix, which
#'   drops the `advector` class and therefore cannot be taped by `RTMB`. This
#'   version returns the identical result from a closed-form expression.
#'
#' @details `init_dist_r()` builds `NAA[a, s] = R0 * spawning[s] *
#'   exp(-sum(ZAA[indage0:(a-1)]))`, keeps only the age-season combinations
#'   present at the end of the year, applies a plus-group correction to the
#'   last age and sums over seasons. Only the exponentiated cumulative
#'   mortality depends on `FM`, so the season mask can be precomputed with
#'   [init_dist_weights()] and the remainder is a simple product.
#'
#' @param M natural mortality at age-season (length `asmax`)
#' @param FM fishing mortality at age-season (length `asmax`)
#' @param idw precomputed weights from [init_dist_weights()]
#' @param asmax number of age-season groups
#' @param indage0 index of the recruitment age-season group
#' @param ns number of seasons
#' @param R0 unfished recruitment
#'
#' @return Numeric (or `advector`) vector of length `asmax`.
#'
#' @keywords internal
init_dist_ad <- function(M, FM, idw, asmax, indage0, ns, R0 = 1){
    ZAA <- M + FM
    ## growth-type groups: each with 1 / ngtg of the recruits; c() with an
    ## advector first (AD-safe)
    ng <- length(ZAA) %/% asmax
    if(ng > 1){
        Ms <- rep_len(M, length(ZAA)); Fs <- FM + 0 * ZAA
        return(do.call("c", lapply(seq_len(ng), function(g){
            i <- (g - 1) * asmax + seq_len(asmax)
            init_dist_ad(Ms[i], Fs[i], idw, asmax, indage0, ns, R0 / ng)
        })))
    }
    ## mortality below the recruitment age-season group is masked out so that
    ## the cumulative sum starts at indage0
    pad <- as.numeric(seq_len(asmax) >= indage0)
    Zp <- ZAA * pad
    ## survival from indage0 up to the start of each age-season group
    cum <- exp(-(cumsum(Zp) - Zp))
    ## younger age-season groups (idw$w is zero at the plus group)
    NAAS <- cum * (idw$w * R0)
    ## plus group: each season's contribution discounted by the seasons it has
    ## already spent there, accumulated over past years (see init_dist_r)
    ZA <- ZAA[asmax]
    plus <- sum(idw$sp * exp(-idw$d * ZA)) / (1 - exp(-ns * ZA))
    lastm <- as.numeric(seq_len(asmax) == asmax)
    NAAS + lastm * (cum[asmax] * R0 * plus)
}


#' @name init_dist_weights
#'
#' @title Season weights for the initial age distribution
#'
#' @description Parameter-independent part of [init_dist_ad()]: for every
#'   age-season group, the sum of the spawning proportions of the seasons in
#'   which that group is present at the start of season 1, plus the per-season
#'   plus-group discounts `d(s)` described in [init_dist_r()].
#'
#' @param ns number of seasons
#' @param asmax number of age-season groups
#' @param indage0 index of the recruitment age-season group
#' @param spawning spawning proportion per season
#'
#' @return A list with `w` (length `asmax`, zero at the recruitment group and
#'   at the plus group, which [init_dist_ad()] handles separately), `sp` (the
#'   spawning proportions) and `d` (plus-group discount in seasons, per season).
#'
#' @keywords internal
init_dist_weights <- function(ns, asmax, indage0, spawning){
    w <- rep(0, asmax)
    sstar <- NA
    for(s in 1:ns){
        indi <- seq(ns + 2 - s + indage0 - 1, asmax, ns)
        w[indi] <- w[indi] + spawning[s]
        if(asmax %in% indi) sstar <- s
    }
    ## the plus group is handled separately by init_dist_ad()
    w[asmax] <- 0
    ## recruits are removed from the initial distribution (see init_dist_r)
    w[indage0] <- 0
    list(w = w, sp = spawning, d = (sstar - (1:ns)) %% ns)
}


#' @name prep_hist
#'
#' @title Precompute the parameter-independent parts of the historic OM
#'
#' @description Collects everything [sim_hist()] needs that does not depend on
#'   fishing mortality, so that it can be computed once outside the automatic
#'   differentiation tape. This includes all noise-scaled life-history
#'   quantities per year and, crucially, the unfished spawning biomass per
#'   recruit (`SSBPR0`) per year and season: [get_ssb0()] is always evaluated
#'   at `FM = 0`, so it is independent of the quantity being estimated.
#'
#' @details The layout mirrors [init_pop()] (`R/opmod.R`) exactly, including
#'   its use of `mean(errs$time$eX * errs$rep$eX)` during the burn-in, so
#'   that [sim_hist()] and [init_pop()] agree exactly.
#'
#' @param dat stock data list, as returned by [check_dat()]
#' @param set settings list, as returned by [check_set()]
#' @param errs list with `time` and `rep` components, as returned by
#'   [get_errs()]
#'
#' @return A list of precomputed quantities consumed by [sim_hist()].
#'
#' @keywords internal
prep_hist <- function(dat, set, errs){

    ny <- dat$ny
    ns <- dat$ns
    asmax <- dat$asmax
    amax <- dat$amax + 1
    indage0 <- dat$indage0
    as2c <- as2c_of(dat)

    weight <- dat$weight
    if(!inherits(weight, "matrix")) weight <- matrix(weight, length(weight), ny)
    weightF <- dat$weightF
    if(!inherits(weightF, "matrix")) weightF <- matrix(weightF, length(weightF), ny)

    R0 <- check_par(dat$R0, ny)
    h <- check_par(dat$h, ny)
    alpha <- check_par(dat$recAlpha, ny)
    beta <- check_par(dat$recBeta, ny)

    mselFlag <- inherits(dat$Msel, "list") && length(dat$Msel) > 1
    selFlag <- inherits(dat$sel, "list") && length(dat$sel) > 1

    et <- errs$time
    er <- errs$rep

    ## ---- per-year quantities ------------------------------------------
    MAA <- sely <- maty <- matfy <- weighty <- weightFy <- vector("list", ny)
    ## spawning output per unit biomass: maturity x fecundity
    fecv <- fecun_of(dat)
    hy <- R0y <- alphay <- betay <- eRy <- rep(NA_real_, ny)
    for(y in 1:ny){
        selInd <- ifelse(selFlag, y, 1)
        mselInd <- ifelse(mselFlag, y, 1)
        sely[[y]] <- as.numeric(t(dat$sel[[selInd]])) * et$eSel[y] * er$eSel
        MAA[[y]] <- dat$M[y, as2c] * as.numeric(t(dat$Msel[[mselInd]])) *
            et$eM[y] * er$eM
        maty[[y]] <- as.numeric(t(spawn_mat(dat))) * et$eMat[y] * er$eMat
        matfy[[y]] <- maty[[y]] * fecv
        weighty[[y]] <- as.numeric(t(weight[, y])) * et$eW[y] * er$eW
        weightFy[[y]] <- as.numeric(t(weightF[, y])) * et$eW[y] * er$eW
        hy[y] <- h[y] * et$eH[y] * er$eH
        R0y[y] <- R0[y] * et$eR0[y] * er$eR0
        alphay[y] <- ifelse(length(alpha) == 0, NA_real_,
                            alpha[y] * et$eAlpha[y] * er$eAlpha)
        betay[y] <- ifelse(length(beta) == 0, NA_real_,
                           beta[min(y, length(beta))] * et$eBeta[y] * er$eBeta)
        eRy[y] <- et$eR[y] * er$eR
    }

    ## ---- unfished spawning biomass per recruit, per year and season ----
    ## get_ssb0() is called with FM = 0 in init_pop(), so this does not depend
    ## on the fishing mortality being estimated.
    ssbpr0 <- matrix(NA_real_, ny, ns)
    for(y in 1:ny){
        for(s in 1:ns){
            if(dat$spawning[s] > 0){
                r0i <- R0y[y] * eRy[y]
                ssbpr0[y, s] <- get_ssb0(MAA[[y]], matfy[[y]], weighty[[y]],
                                         fecun = 1, asmax, ns, dat$spawning,
                                         indage0 = indage0, R0 = r0i,
                                         season = s, FM = 0,
                                         pzbm = dat$pzbm) / r0i
            }
        }
    }

    ## ---- burn-in quantities -------------------------------------------
    eFbi <- mean(et$eF * er$eF)
    eMbi <- mean(et$eM * er$eM)
    eRbi <- mean(et$eR * er$eR)
    eR0bi <- mean(et$eR0 * er$eR0)
    bi <- list(
        eF = eFbi,
        sel = as.numeric(t(dat$sel[[1]])) * et$eSel[1] * er$eSel,
        ## spawning output per unit biomass (maturity x fecundity)
        mat = as.numeric(t(spawn_mat(dat))) * et$eMat[1] * er$eMat * fecv,
        weight = as.numeric(t(weight[, 1])) * et$eW[1] * er$eW,
        h = h[1] * et$eH[1] * er$eH,
        R0 = R0[1] * eR0bi,
        eR = eRbi,
        alpha = if(length(alpha) == 0) NA_real_ else alpha[1] * et$eAlpha[1] * er$eAlpha,
        beta = if(length(beta) == 0) NA_real_ else beta[1] * et$eBeta[1] * er$eBeta)
    bi$M <- dat$M[1, as2c] * as.numeric(t(dat$Msel[[1]])) * eMbi
    bi$ssbpr0 <- rep(NA_real_, ns)
    for(s in 1:ns){
        if(dat$spawning[s] > 0){
            r0i <- bi$R0 * bi$eR
            bi$ssbpr0[s] <- get_ssb0(bi$M, bi$mat, bi$weight, fecun = 1,
                                     asmax, ns, dat$spawning,
                                     indage0 = indage0, R0 = r0i,
                                     season = s, FM = 0,
                                     pzbm = dat$pzbm) / r0i
        }
    }

    ## recruitment floor, the same rule as init_pop() (see rec_clamp())
    clamp <- rec_clamp(dat$SR, c(hy, bi$h))

    list(ny = ny, ns = ns, asmax = asmax, indage0 = indage0,
         spawning = dat$spawning, pzbm = dat$pzbm, SR = dat$SR,
         bp = dat$bp, recGamma = dat$recGamma,
         burnin = if(is.null(set$burnin)) NA else set$burnin,
         MAA = MAA, sely = sely, maty = maty, matfy = matfy,
         weighty = weighty, weightFy = weightFy,
         hy = hy, R0y = R0y, alphay = alphay, betay = betay, eRy = eRy,
         ssbpr0 = ssbpr0, bi = bi, clamp = clamp,
         eF = et$eF * er$eF,
         ## process noise on the numbers at age (NULL: none), per
         ## age-season group
         eN = if(!is.null(et$eN))
                  lapply(seq_len(ny), function(y) et$eN[y, dat$as2a]),
         idw = init_dist_weights(ns, asmax, indage0, dat$spawning))
}


#' @name sim_hist
#'
#' @title Simulate the historic period of the operating model
#'
#' @description Automatic-differentiation-safe forward run of the
#'   age/season-structured operating model over the historic period, given an
#'   annual fishing mortality vector. Reproduces [init_pop()] (`R/opmod.R`)
#'   exactly for `set$recordLast == 1`, but returns only the aggregated
#'   quantities needed for conditioning and can be taped by `RTMB`.
#'
#' @param pre precomputed quantities from [prep_hist()]
#' @param FM numeric (or `advector`) vector of length `pre$ny` with **annual**
#'   fishing mortality. Seasonal fishing mortality is `FM[y] / pre$ns`, the
#'   same convention [run_mse()] uses for its `fest` argument.
#' @param eR optional numeric (or `advector`) vector of length `pre$ny`: the
#'   recruitment deviations (`errs$time$eR * errs$rep$eR`) to use instead of
#'   those of `pre`. As in [init_pop()], the burn-in uses their mean.
#'
#' @return A list with `esb` (exploitable stock biomass at the end of each
#'   year), `cw` (annual catch in weight), `ssb` (spawning stock biomass at
#'   the end of each year), `ssbs` (spawning stock biomass at the start of
#'   each year, before recruitment, discounted by `pzbm` as the spawning
#'   biomass of season 1) and `rec` (annual recruitment).
#'
#' @keywords internal
sim_hist <- function(pre, FM, eR = NULL){

    ny <- pre$ny
    ns <- pre$ns
    asmax <- pre$asmax
    indage0 <- pre$indage0
    spawning <- pre$spawning
    pzbm <- pre$pzbm
    bi <- pre$bi

    ## results are accumulated in lists rather than numeric vectors: assigning
    ## an advector into a numeric vector strips the AD class once the package
    ## is byte compiled (see init_dist_ad)
    esb <- ssb <- ssbs <- cw <- rec <- vector("list", ny)

    ## recruitment deviations: those of pre, or given (fitted)
    eRy <- pre$eRy
    if(!is.null(eR)){
        eRy <- eR
        bi$eR <- sum(eR) / ny
    }

    ## ---- initial age distribution and burn-in --------------------------
    Fbi <- FM[1] / ns * bi$sel * bi$eF
    Zbi <- bi$M + Fbi
    ## start at the equilibrium for the initial F, as init_pop() does
    Req <- eq_rec(init_dist_ad(bi$M, Fbi, pre$idw, asmax, indage0, ns, 1), Zbi,
                  bi$weight, bi$mat, pzbm, spawning, asmax, indage0, ns,
                  pre$SR, bi$h, bi$ssbpr0, bi$R0, pre$bp, bi$beta, bi$alpha,
                  bi$eR)
    nburnin <- burnin_years(pre$burnin, is.null(Req))
    if(is.null(Req)) Req <- bi$R0 * bi$eR
    NAAS <- init_dist_ad(bi$M, Fbi, pre$idw, asmax, indage0, ns, Req)
    if(nburnin > 0){
        for(y in 1:nburnin){
            for(s in 1:ns){
                if(spawning[s] > 0){
                    ssbi <- sum(NAAS * bi$weight * bi$mat * exp(-pzbm * Zbi))
                    recbi <- spawning[s] *
                        rec_func(h = bi$h, SSBPR0 = bi$ssbpr0[s], SSB = ssbi,
                                R0 = bi$R0, method = pre$SR, bp = pre$bp,
                                beta = bi$beta, gamma = pre$recGamma,
                                alpha = bi$alpha) * bi$eR
                    ## init_pop() clamps negative recruitment (can occur when
                    ## noise pushes steepness above 1)
                    if(pre$clamp) recbi <- max(recbi, 1e-10)
                    NAAS <- rec_naas(NAAS, recbi, asmax, indage0)
                }
                NAAS <- NAAS * exp(-Zbi)
                NAAS <- age_naas(NAAS, asmax, indage0)
            }
        }
    }

    ## ---- historic period -----------------------------------------------
    for(y in 1:ny){
        sely <- pre$sely[[y]]
        maty <- pre$maty[[y]]
        matfy <- pre$matfy[[y]]
        weighty <- pre$weighty[[y]]
        weightFy <- pre$weightFy[[y]]
        MAA <- pre$MAA[[y]]
        FAA <- FM[y] / ns * pre$eF[y] * sely
        ZAA <- MAA + FAA
        R0y <- pre$R0y[y]
        cwy <- 0
        recy <- 0
        esby <- 0
        ssby <- 0
        if(!is.null(pre$eN)) NAAS <- NAAS * pre$eN[[y]]
        ssbsy <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
        for(s in 1:ns){
            if(spawning[s] > 0){
                ssbi <- sum(NAAS * weighty * matfy * exp(-pzbm * ZAA))
                reci <- spawning[s] *
                    rec_func(h = pre$hy[y], SSBPR0 = pre$ssbpr0[y, s],
                            SSB = ssbi, R0 = R0y, method = pre$SR,
                            bp = pre$bp, beta = pre$betay[y],
                            gamma = pre$recGamma,
                            alpha = pre$alphay[y]) * eRy[y]
                if(pre$clamp) reci <- max(reci, 1e-10)
                recy <- recy + reci
                NAAS <- rec_naas(NAAS, reci, asmax, indage0)
            }
            cwy <- cwy + sum(baranov(FAA, MAA, NAAS) * weightFy)
            NAAS <- NAAS * exp(-ZAA)
            if(s == ns){
                esby <- sum(NAAS * weighty * sely)
                ssby <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
            }
            NAAS <- age_naas(NAAS, asmax, indage0)
        }
        cw[[y]] <- cwy
        rec[[y]] <- recy
        esb[[y]] <- esby
        ssb[[y]] <- ssby
        ssbs[[y]] <- ssbsy
    }

    list(esb = do.call("c", esb), cw = do.call("c", cw),
         ssb = do.call("c", ssb), ssbs = do.call("c", ssbs),
         rec = do.call("c", rec))
}




#' @name annual_mean
#'
#' @title Aggregate a sub-annual time series to annual values
#'
#' @description Local replacement for `spict::annual()`, without the
#'   dependency on spict. For
#'   every calendar year covered by `time`, returns the mean (or another
#'   summary) of the values falling within that year.
#'
#' @param time numeric vector of times
#' @param value numeric vector of values, same length as `time`
#' @param fun summary function, default [mean()]
#'
#' @return A list with `time` (integer years) and `value`.
#'
#' @keywords internal
annual_mean <- function(time, value, fun = mean){
    keep <- !is.na(value) & !is.na(time)
    yr <- floor(time[keep])
    agg <- tapply(value[keep], yr, fun)
    list(time = as.numeric(names(agg)), value = as.numeric(agg))
}


#' @name check_spict_dat
#'
#' @title Check that a stock list and a SPiCT fit can be aligned
#'
#' @description Verifies that an `iamse` stock list (`dat`) and settings list
#'   (`set`) are compatible with a fitted `spict` object, and returns the
#'   assessment years the operating model's historic period maps onto.
#'
#' @details The operating model's historic period is aligned with the **last**
#'   `dat$ny` years of the assessment. This is the only alignment the
#'   conditioning supports, and it is checked rather than assumed: the
#'   prototype this replaces cut the assessment series with
#'   `x[(length(x) - dat$ny + 1):length(x)]`, which silently *drops* elements
#'   through negative indexing when `dat$ny` is larger than the assessment.
#'
#' @param dat stock data list, as returned by [check_dat()]
#' @param set settings list, as returned by [check_set()]
#' @param fit a fitted `spict` object
#' @param verbose print messages about the alignment
#'
#' @return Invisibly, a list with `years` (the assessment years used),
#'   `ind` (their positions in the assessment's annual series) and `nya` (the
#'   number of assessment years available).
#'
#' @export
check_spict_dat <- function(dat, set = NULL, fit, verbose = TRUE){

    if(!inherits(fit, "spictcls")) stop("'fit' is not a fitted spict object.")
    if(is.null(fit$opt)) stop("'fit' does not contain an optimisation result. Did fit.spict() fail?")
    if(is.null(set)) set <- check_set()

    ny <- dat$ny
    ns <- dat$ns

    ## ---- catch observations must be annual -----------------------------
    dtc <- unique(fit$inp$dtc)
    if(length(dtc) != 1 || !isTRUE(all.equal(dtc, 1)))
        stop(paste0("The spict fit uses catch observations over intervals of ",
                    paste(signif(dtc, 3), collapse = ", "),
                    " year(s). Conditioning compares annual catches and ",
                    "requires annual catch observations (inp$dtc == 1)."))

    yrsA <- unique(floor(fit$inp$timeC))
    if(length(yrsA) != length(fit$inp$timeC))
        stop("The spict fit has more than one catch observation per year.")
    nya <- length(yrsA)

    ## ---- historic period must fit into the assessment ------------------
    if(ny > nya)
        stop(paste0("dat$ny (", ny, ") is larger than the number of years in ",
                    "the spict fit (", nya, "). Shorten the historic period ",
                    "of the operating model or extend the assessment."))
    ind <- (nya - ny + 1):nya
    if(verbose && ny < nya)
        message("Aligning the ", ny, " historic years of the operating model ",
                "with the last ", ny, " of the ", nya,
                " assessment years (", yrsA[ind[1]], "-", yrsA[nya], ").")

    ## ---- annual dimensions of the stock list ---------------------------
    check_cond_dims(dat)

    ## ---- reference points ----------------------------------------------
    if(!"ref" %in% names(dat))
        stop("Reference levels have to be part of dat. Use est_ref_levels().")
    for(r in c("ESBmsy", "MSY", "Fmsy"))
        if(!r %in% names(dat$ref) || !is.finite(dat$ref[[r]][1]))
            stop(paste0("dat$ref$", r, " is missing or not finite."))

    ## ---- the OM's ESB has to be an end-of-year quantity ------------------
    if(!identical(as.numeric(set$recordLast), 1))
        stop("set$recordLast has to be 1: the operating model's exploitable biomass must be recorded at the end of the year to be comparable with the biomass of a spict fit.")

    invisible(list(years = yrsA[ind], ind = ind, nya = nya))
}


#' @name get_spict_targets
#'
#' @title Extract annual conditioning targets from a SPiCT fit
#'
#' @description Pulls the quantities the operating model is conditioned on out
#'   of a fitted `spict` object, on an annual time step aligned with the
#'   operating model's historic period.
#'
#' @details Relative biomass is taken at the **last sub-annual time step of
#'   each year**, which is the point a `spict` fit is directly comparable with
#'   the operating model's `ESBfinal` (recorded after the decay of the last
#'   season, see [init_pop()]). Relative fishing mortality is a within-year
#'   mean and is used only to start the optimiser and for diagnostics.
#'
#' @param fit a fitted `spict` object
#' @param dat stock data list
#' @param set settings list
#' @param verbose print messages about the alignment
#'
#' @return A list with `bbmsy`, `ffmsy`, `cmsy` (all of length `dat$ny`),
#'   the assessment `years`, and the `spict` quantities `sdf`, `MSY`, `Fmsy`
#'   and `Bmsy`.
#'
#' @export
get_spict_targets <- function(fit, dat, set = NULL, verbose = TRUE){
    if(!requireNamespace("spict", quietly = TRUE))
        stop("get_spict_targets() needs the package 'spict'. Install it from ",
             "GitHub: DTUAqua/spict/spict.", call. = FALSE)

    ali <- check_spict_dat(dat, set, fit, verbose = verbose)

    gp <- function(nm, exp. = TRUE){
        v <- try(spict::get.par(nm, fit, exp = exp.), silent = TRUE)
        if(inherits(v, "try-error")) return(NA_real_)
        as.numeric(v[, 2])
    }

    ind <- fit$inp$indest
    tt <- fit$inp$time[ind]

    ## relative biomass at the end of each year
    bbp <- spict::get.par("logBBmsy", fit, exp = TRUE)[ind, , drop = FALSE]
    bb <- bbp[, 2]
    ieoy <- sapply(ali$years, function(y){
        w <- which(tt < y + 1 - 1e-8)
        if(length(w) == 0) NA_integer_ else max(w)
    })
    if(any(is.na(ieoy)))
        stop("Could not locate end-of-year biomass estimates for all assessment years.")
    bbmsy <- as.numeric(bb[ieoy])
    ## its 95% confidence interval
    bbmsy.ci <- cbind(lo = as.numeric(bbp[ieoy, 1]), up = as.numeric(bbp[ieoy, 3]))

    ## relative fishing mortality as a within-year mean
    ff <- spict::get.par("logFFmsy", fit, exp = TRUE)[ind, 2]
    fa <- annual_mean(tt, as.numeric(ff))
    ffmsy <- fa$value[match(ali$years, fa$time)]

    ## predicted catch relative to MSY
    msy <- gp("logMSY")
    if(!is.finite(msy)) msy <- gp("logMSYd")
    cp <- spict::get.par("logCpred", fit, exp = TRUE)[, 2]
    cp <- as.numeric(cp[fit$inp$timeCpred %in% fit$inp$timeC])
    cmsy <- cp[ali$ind] / msy

    list(bbmsy = bbmsy, bbmsy.ci = bbmsy.ci, ffmsy = ffmsy, cmsy = cmsy,
         years = ali$years, nya = ali$nya,
         sdf = gp("logsdf"), MSY = msy,
         Fmsy = { x <- gp("logFmsy"); if(is.finite(x)) x else gp("logFmsyd") },
         Bmsy = { x <- gp("logBmsy"); if(is.finite(x)) x else gp("logBmsyd") })
}


#' @name cond_fit
#'
#' @title Fit the historic fishing mortality to an assessment
#'
#' @description The shared core of [condition_on_spict()] and
#'   [condition_on_sam()]: per replicate, finds the annual fishing mortality
#'   (and optionally the recruitment deviations) with which the operating
#'   model's biomass follows a target series, using [sim_hist()] taped by
#'   `RTMB`.
#'
#' @param dat,set stock and settings lists
#' @param nrep number of replicates; `1` uses noise-free deviations
#' @param logObs log of the target series, one value per historic year
#' @param what the biomass of [sim_hist()] that is fitted: `"esb"`
#'   (exploitable, end of year) or `"ssbs"` (spawning, start of year)
#' @param scale the operating model's biomass is divided by it before the
#'   comparison (e.g. `ESBmsy`)
#' @param shape logical; compare only the shapes (both series minus their
#'   mean on the log scale)
#' @param logF0 log fishing mortality: the starting values, the anchor of
#'   the first year (`"rw"`) and the pattern (`"scale"`)
#' @param method,sdB,sdF,sdF1,est.sdB,maxtries,gr.tol see
#'   [condition_on_spict()]
#' @param logRobs optional log recruitment of the assessment, one value per
#'   historic year of the operating model (`NA` where missing). If given,
#'   the recruitment deviations are estimated as well; their shape is fitted
#'   to `logRobs`.
#' @param sdRobs standard deviation of the fit of the log recruitment
#' @param sdR standard deviation of the prior of the log recruitment
#'   deviations, centred at 0
#' @param logFobs optional log fishing mortality of the assessment, one value
#'   per historic year; if given, it is fitted as well (`method = "rw"`)
#' @param sdFobs standard deviation of the fit of `logFobs`
#' @param eN optional process noise on the numbers at age (`dat$ny` x ages,
#'   as `errs$time$eN`, see [n_errs()]) of all replicates, instead of random
#'   noise
#' @param verbose print progress
#'
#' @return A list with `FM`, `esb`, `cw`, `ssb`, `ssbs`, `rec` (`nrep x
#'   dat$ny` matrices), `errs` (per-replicate deviations, with the fitted
#'   recruitment deviations if estimated), `conv` and `seed`.
#'
#' @keywords internal
cond_fit <- function(dat, set, nrep, logObs, what = c("esb", "ssbs"),
                     scale = 1, shape = FALSE, logF0,
                     method = c("rw", "scale"), sdB = 0.1, sdF, sdF1 = 0.5,
                     est.sdB = FALSE, maxtries = 3, gr.tol = 1e-3,
                     logRobs = NULL, sdRobs = 0.2, sdR = 0.6,
                     logFobs = NULL, sdFobs = 0.1, eN = NULL,
                     verbose = TRUE){

    what <- match.arg(what)
    method <- match.arg(method)
    ny <- dat$ny
    fitR <- !is.null(logRobs)
    if(fitR){
        if(length(logRobs) != ny) stop("logRobs has to have one value per historic year.")
        iR <- which(is.finite(logRobs))
        if(length(iR) < 2) stop("Fewer than two recruitments to fit.")
        logRo <- logRobs[iR] - mean(logRobs[iR])
    }

    ## ---- deviations per replicate ---------------------------------------
    seti <- if(nrep == 1) zero_noise(set) else set
    errs <- list(time = vector("list", nrep), rep = vector("list", nrep))
    ## same seeding as run_mse(): without set$seed one is drawn, and returned
    seed <- resolve_seed(set$seed, nrep)
    for(i in 1:nrep){
        set.seed(seed + i)
        seti$errs <- list()
        errs$time[[i]] <- get_errs(dat, seti, 1:ny)
        if(!is.null(eN)) errs$time[[i]]$eN <- eN
        errs$rep[[i]] <- get_errs(dat, seti, 1, rep = TRUE)
    }

    if(shape) logObs <- logObs - mean(logObs)
    logFpat <- logF0 - mean(logF0)

    FM <- esb <- cw <- ssb <- ssbs <- rec <- matrix(NA_real_, nrep, ny)
    conv <- data.frame(rep = 1:nrep, converged = FALSE,
                       objective = NA_real_, maxgrad = NA_real_,
                       tries = NA_integer_, sdB = NA_real_)

    for(i in 1:nrep){

        pre <- prep_hist(dat, set, list(time = errs$time[[i]], rep = errs$rep[[i]]))
        ## the deviations of the replicate: centre of the fitted ones
        logeR0 <- log(pre$eRy)

        jnll <- function(p){
            ret <- 0
            if(method == "rw"){
                logF <- p$logF
                ret <- ret - sum(RTMB::dnorm(logF[-1], logF[-ny], sdF, log = TRUE))
                ret <- ret - RTMB::dnorm(logF[1], logF0[1], sdF1, log = TRUE)
                if(!is.null(logFobs))
                    ret <- ret - sum(RTMB::dnorm(logFobs, logF, sdFobs, log = TRUE))
            }else{
                logF <- logFpat + p$logScaleF
            }
            fm <- exp(logF)
            if(fitR){
                ret <- ret - sum(RTMB::dnorm(p$logdevR, 0, sdR, log = TRUE))
                sim <- sim_hist(pre, fm, eR = exp(logeR0 + p$logdevR))
                logRp <- log(sim$rec)[iR]
                logRp <- logRp - mean(logRp)
                ret <- ret - sum(RTMB::dnorm(logRo, logRp, sdRobs, log = TRUE))
            }else{
                sim <- sim_hist(pre, fm)
            }
            logPred <- log(sim[[what]] / scale)
            if(shape) logPred <- logPred - mean(logPred)
            ret <- ret - sum(RTMB::dnorm(logObs, logPred, exp(p$logSdB), log = TRUE))
            ret
        }

        ok <- FALSE
        for(k in 1:maxtries){
            jit <- if(k == 1) 0 else stats::rnorm(ny, 0, 0.2 * (k - 1))
            pars <- if(method == "rw")
                        list(logF = logF0 + jit, logSdB = log(sdB))
                    else
                        list(logScaleF = mean(logF0) + jit[1], logSdB = log(sdB))
            if(fitR) pars$logdevR <- rep(0, ny)
            map <- list()
            if(!est.sdB) map$logSdB <- factor(NA)
            rnd <- if(est.sdB && method == "rw") "logF" else NULL

            obj <- try(RTMB::MakeADFun(jnll, pars, map = map, random = rnd,
                                       silent = TRUE), silent = TRUE)
            if(inherits(obj, "try-error")) next
            opt <- try(stats::nlminb(obj$par, obj$fn, obj$gr,
                                     control = list(iter.max = 1e3, eval.max = 1e3)),
                       silent = TRUE)
            if(inherits(opt, "try-error")) next
            mg <- max(abs(obj$gr(opt$par)))
            ok <- opt$convergence == 0 && is.finite(mg) && mg < gr.tol
            if(ok && !is.null(rnd)){
                sdr <- try(RTMB::sdreport(obj), silent = TRUE)
                ok <- !inherits(sdr, "try-error") && isTRUE(sdr$pdHess)
            }
            if(ok) break
        }

        conv$tries[i] <- k
        conv$converged[i] <- ok
        if(!ok) next
        conv$objective[i] <- opt$objective
        conv$maxgrad[i] <- mg
        conv$sdB[i] <- exp(if(est.sdB) opt$par[["logSdB"]] else log(sdB))

        pb <- obj$env$last.par.best
        FM[i, ] <- if(method == "rw") exp(pb[names(pb) == "logF"])
                   else exp(logFpat + pb[["logScaleF"]])
        if(fitR){
            eRfit <- exp(logeR0 + pb[names(pb) == "logdevR"])
            ## store them so that init_pop() reproduces the fit
            errs$time[[i]]$eR <- eRfit / errs$rep[[i]]$eR
            sim <- sim_hist(pre, FM[i, ], eR = eRfit)
        }else{
            sim <- sim_hist(pre, FM[i, ])
        }
        esb[i, ] <- sim$esb
        cw[i, ] <- sim$cw
        ssb[i, ] <- sim$ssb
        ssbs[i, ] <- sim$ssbs
        rec[i, ] <- sim$rec

        if(verbose) cat("\r  conditioned replicate ", i, " / ", nrep, "   ", sep = "")
    }
    if(verbose && nrep > 0) cat("\n")

    nok <- sum(conv$converged)
    if(nok < nrep){
        ## the usual cause: the stock cannot sustain the assessment's F
        i <- which(!conv$converged)[1]
        ncr <- sum(crash_years(prep_hist(dat, set, list(time = errs$time[[i]],
                                                        rep = errs$rep[[i]])),
                               exp(logF0)))
        if(ncr > 0)
            stop("Only ", nok, " of ", nrep, " replicates converged. At the ",
                 "fishing mortality of the assessment, the stock of the ",
                 "operating model cannot replace itself in ", ncr, " of ", ny,
                 " years (F above Fcrash), so it collapses where the ",
                 "assessment's does not. The operating model is less ",
                 "productive than the assessment: check ",
                 if(dat$SR == "bevholt") paste0("the steepness (dat$h = ",
                     paste(unique(signif(range(dat$h), 3)), collapse = " to "), "), ")
                 else paste0("the stock-recruitment parameters (dat$SR = \"", dat$SR, "\"), "),
                 "natural mortality, maturity and selectivity, or use ",
                 "dat$SR = \"average\" for recruitment around a constant mean.",
                 call. = FALSE)
        stop(paste0("Only ", nok, " of ", nrep, " replicates converged. ",
                    "Try method = \"scale\", a larger 'sdB', more 'maxtries', ",
                    "or check that the operating model can reach the biomass ",
                    "levels of the assessment."))
    }

    list(FM = FM, errs = errs, esb = esb, cw = cw, ssb = ssb, ssbs = ssbs,
         rec = rec, conv = conv, seed = seed)
}


#' Years in which the stock cannot replace itself
#'
#' @description For each historic year, whether the annual fishing mortality
#'   is above Fcrash under the conditions of the year: whether the recruits
#'   per spawning output at low stock size (the slope of the stock-recruitment
#'   function at the origin) times the spawning output per recruit is below 1.
#'   Without recruitment deviations.
#'
#' @param pre precomputed quantities from [prep_hist()]
#' @param FM annual fishing mortality per year
#'
#' @return Logical vector of length `pre$ny`.
#'
#' @keywords internal
crash_years <- function(pre, FM){
    sp <- pre$spawning
    vapply(seq_len(pre$ny), function(y){
        FAA <- FM[y] / pre$ns * pre$eF[y] * pre$sely[[y]]
        ZAA <- pre$MAA[[y]] + FAA
        w <- pre$weighty[[y]] * pre$matfy[[y]] * exp(-pre$pzbm * ZAA)
        N <- init_dist_r(pre$MAA[[y]], FAA, pre$ns, pre$asmax, pre$indage0, sp, 1)
        r <- 0                      ## recruits per recruit
        for(s in seq_len(pre$ns)){
            if(sp[s] > 0){
                phi <- sum(N * w)
                S <- phi * pre$R0y[y] * 1e-8        ## a very small stock
                r <- r + sp[s] * phi / S *
                    rec_func(h = pre$hy[y], SSBPR0 = pre$ssbpr0[y, s], SSB = S,
                             R0 = pre$R0y[y], method = pre$SR, bp = pre$bp,
                             beta = pre$betay[y], gamma = pre$recGamma,
                             alpha = pre$alphay[y])
            }
            N <- age_naas(rec_naas(N, sp[s], pre$asmax, pre$indage0) * exp(-ZAA),
                          pre$asmax, pre$indage0)
        }
        is.finite(r) && r < 1
    }, logical(1))
}


#' @name condition_on_spict
#'
#' @title Condition an operating model on a SPiCT assessment
#'
#' @description Finds the historic fishing mortality that makes the
#'   exploitable stock biomass of the `iamse` operating model track the
#'   biomass of a fitted `spict` assessment as closely as possible.
#'   Selectivity and all life-history parameters are taken as given; fishing
#'   mortality is the only quantity estimated.
#'
#' @details The operating model's exploitable biomass at the end of each year
#'   (`ESBfinal`, see [init_pop()]) relative to `dat$ref$ESBmsy` is fitted to
#'   the assessment's relative biomass. Catch is simulated and returned, but
#'   is **not** part of the objective: for a given operating model, fishing
#'   mortality determines biomass and catch jointly, and the age-structured
#'   production is not the assessment's surplus-production curve, so the two
#'   cannot in general both be matched. The returned catch trajectory is the
#'   honest diagnostic of how far apart the two models are.
#'
#'   Two parameterisations of fishing mortality are available. `method = "rw"`
#'   estimates one fishing mortality per year, penalised by a random walk
#'   whose standard deviation is taken from the assessment (`logsdf`).
#'   `method = "scale"` keeps the shape of the assessment's fishing mortality
#'   and estimates a single level parameter; it is the robust fallback when
#'   the free fit is unstable.
#'
#'   With `nrep > 1` a separate fishing mortality trajectory is estimated for
#'   each replicate, conditional on that replicate's process noise (mainly
#'   recruitment deviations). Feed the result straight into [run_mse()]:
#'
#'   \preformatted{
#'   res <- condition_on_spict(dat, set, fit, nrep = set$nrep)
#'   set$noise$time$F <- c(0, 0, 1)   ## F is already conditioned
#'   set$errs <- res$errs
#'   mse <- run_mse(dat, set, fest = res$FM)
#'   }
#'
#' @param dat stock data list, as returned by [check_dat()], including
#'   reference levels from [est_ref_levels()]
#' @param set settings list, as returned by [check_set()]
#' @param fit a fitted `spict` object
#' @param nrep number of replicates. `nrep = 1` (default) uses noise-free
#'   deviations and gives a single deterministic fit. `nrep > 1` draws one set
#'   of deviations per replicate and returns them in `errs`.
#' @param method `"rw"` (default) or `"scale"`, see Details
#' @param target `"bbmsy"` (default) matches relative biomass as it is;
#'   `"shape"` matches only the shape of the biomass trajectory by dividing
#'   both series by their geometric mean. Use `"shape"` when the operating
#'   model and the assessment disagree strongly about `Bmsy / B0`, which
#'   `condition_on_spict()` reports.
#' @param sdB observation standard deviation of log relative biomass
#' @param sdF standard deviation of the random walk on log fishing mortality.
#'   Defaults to the assessment's `logsdf`.
#' @param sdF1 standard deviation of the log-scale prior anchoring the first
#'   year's fishing mortality at the assessment's `F/Fmsy * dat$ref$Fmsy`
#' @param est.sdB estimate `sdB`? If `TRUE`, fishing mortality becomes a
#'   random effect and `sdB` is estimated by maximum marginal likelihood.
#' @param rescale.R0 scale `dat$R0` so that the operating model's `MSY`
#'   matches the assessment's. Exact for a Beverton-Holt operating model, and
#'   it changes neither fishing mortality nor any relative quantity, but
#'   reference levels have to be re-estimated afterwards.
#' @param maxtries number of restarts from jittered starting values for
#'   replicates that do not converge
#' @param gr.tol convergence tolerance on the maximum absolute gradient
#' @param verbose print progress
#'
#' @return An object of class `iamse.cond`: a list with
#'   \describe{
#'     \item{FM}{`nrep x dat$ny` matrix of annual fishing mortality, ready for
#'       the `fest` argument of [run_mse()]}
#'     \item{errs}{list of per-replicate deviations, for `set$errs`}
#'     \item{esb, cw, ssb, rec}{`nrep x dat$ny` matrices of the conditioned
#'       operating model}
#'     \item{obs}{the assessment targets, see [get_spict_targets()]}
#'     \item{conv}{per-replicate convergence information}
#'     \item{dat}{`dat`, with `R0` rescaled if `rescale.R0 = TRUE`}
#'     \item{bmsy.frac}{`Bmsy` relative to the unfished level in the
#'       operating model (`ESBmsy/ESB0`) and in the assessment (`Bmsy/K`).
#'       A large difference means the two models disagree about where `Bmsy`
#'       sits, and matching `B/Bmsy` then transfers the assessment's perceived
#'       status rather than its biomass}
#'     \item{seed}{the seed of the deviations: replicate `i` uses
#'       `seed + i`. `set$seed` if given, otherwise drawn from the random
#'       number stream (as in [run_mse()])}
#'   }
#'
#' @seealso [get_spict_targets()], [check_spict_dat()], [run_mse()]
#'
#' @export
condition_on_spict <- function(dat, set = NULL, fit, nrep = 1,
                               method = c("rw", "scale"),
                               target = c("bbmsy", "shape"),
                               sdB = 0.1, sdF = NULL, sdF1 = 0.5,
                               est.sdB = FALSE, rescale.R0 = FALSE,
                               maxtries = 3, gr.tol = 1e-3,
                               verbose = TRUE){

    if(!requireNamespace("RTMB", quietly = TRUE))
        stop("Package 'RTMB' is required for condition_on_spict(). Please install it.")
    if(!requireNamespace("spict", quietly = TRUE))
        stop("Package 'spict' is required for condition_on_spict(). Please install it.")

    method <- match.arg(method)
    target <- match.arg(target)
    if(is.null(set)) set <- check_set()

    obs <- get_spict_targets(fit, dat, set, verbose = verbose)
    ny <- dat$ny
    esbmsy <- dat$ref$ESBmsy[1]
    fmsy <- dat$ref$Fmsy[1]

    if(is.null(sdF)) sdF <- obs$sdf
    if(!is.finite(sdF) || sdF <= 0)
        stop("Could not take a random walk standard deviation from the spict fit (logsdf). Please supply 'sdF'.")

    ## warn about F noise being layered on top of a conditioned trajectory
    if(isTRUE(set$noise$time$F[1] > 0))
        warning("set$noise$time$F[1] is ", signif(set$noise$time$F[1], 3),
                ". The historic fishing mortality returned here is already ",
                "conditioned on the assessment; set set$noise$time$F <- c(0, 0, 1) ",
                "before run_mse() to avoid adding further noise on top of it.")

    ## ---- targets ---------------------------------------------------------
    ## starting values: the assessment's F/Fmsy on the operating model's scale
    logF0 <- log(pmax(obs$ffmsy * fmsy, 1e-6))

    fitc <- cond_fit(dat, set, nrep = nrep, logObs = log(obs$bbmsy),
                     what = "esb", scale = esbmsy, shape = target == "shape",
                     logF0 = logF0, method = method, sdB = sdB, sdF = sdF,
                     sdF1 = sdF1, est.sdB = est.sdB, maxtries = maxtries,
                     gr.tol = gr.tol, verbose = verbose)
    FM <- fitc$FM; errs <- fitc$errs; esb <- fitc$esb; cw <- fitc$cw
    ssb <- fitc$ssb; rec <- fitc$rec; conv <- fitc$conv; seed <- fitc$seed

    ## ---- how far apart are the two models about where Bmsy sits? --------
    ## The two models normalise by their own Bmsy, so a large difference in
    ## Bmsy/B0 means matching B/Bmsy transfers the assessment's perception of
    ## stock status into the operating model rather than its biomass as such.
    omBmsy <- if(all(c("ESBmsy", "ESB0") %in% names(dat$ref)) &&
                 is.finite(dat$ref$ESB0[1]) && dat$ref$ESB0[1] > 0)
                  dat$ref$ESBmsy[1] / dat$ref$ESB0[1] else NA_real_
    spBmsy <- {
        k <- try(as.numeric(spict::get.par("logK", fit, exp = TRUE)[, 2]), silent = TRUE)
        if(inherits(k, "try-error") || !is.finite(k) || !is.finite(obs$Bmsy))
            NA_real_ else obs$Bmsy / k
    }
    lvl <- c(om = omBmsy, spict = spBmsy)
    if(verbose && all(is.finite(lvl))){
        message("Bmsy relative to the unfished level: ", signif(omBmsy, 3),
                " in the operating model (ESBmsy/ESB0) vs ", signif(spBmsy, 3),
                " in the assessment (Bmsy/K).",
                if(abs(log(omBmsy / spBmsy)) > log(1.5))
                    " These differ substantially, so B/Bmsy is not a common currency: the conditioned operating model reproduces the assessment's perceived status, not its absolute biomass. Compare the catch diagnostic, and consider target = \"shape\"." else "")
    }

    ## ---- optional rescaling of R0 ----------------------------------------
    if(rescale.R0){
        if(!is.finite(obs$MSY)) stop("The spict fit does not provide a finite MSY, cannot rescale R0.")
        fac <- obs$MSY / dat$ref$MSY[1]
        dat$R0 <- dat$R0 * fac
        message("dat$R0 scaled by ", signif(fac, 4),
                " so that the operating model's MSY matches the assessment's. ",
                "Reference levels have to be re-estimated (est_ref_levels()); ",
                "fishing mortality and all relative quantities are unchanged.")
    }

    dat <- set_start_year(dat, obs$years[1], verbose)
    res <- list(FM = FM, errs = errs, esb = esb, cw = cw, ssb = ssb, rec = rec,
                obs = obs, conv = conv, dat = dat,
                method = method, target = target,
                sdF = sdF, bmsy.frac = lvl,
                esbmsy = esbmsy, fmsy = fmsy, msy = dat$ref$MSY[1],
                seed = seed)
    class(res) <- c("iamse.cond", "list")
    res
}


#' @name plot_iamse_conditioning
#'
#' @title Diagnostic plots for a conditioned operating model
#'
#' @description Six panels comparing the conditioned operating model with the
#'   assessment it was conditioned on: fishing mortality (absolute and
#'   relative to `Fmsy`), exploitable biomass (absolute and relative to
#'   `ESBmsy`), catch relative to `MSY`, and recruitment.
#'
#'   The operating model is shown by the median over its replicates and the
#'   range of the replicates (band), the assessment by a dashed line, with
#'   its 95% confidence interval for the fitted relative biomass.
#'
#'   The catch panel is the one to look at: catch is **not** part of the
#'   objective, so it shows how far the age-structured production of the
#'   operating model is from the assessment's surplus-production curve.
#'
#' @param res an object of class `iamse.cond` from [condition_on_spict()]
#' @param years optional vector of years for the x axis
#' @param col colour of the operating model
#' @param col.assess colour of the assessment
#' @param reps logical; draw the single replicates as thin lines as well
#'
#' @return Invisibly `NULL`, called for its side effect.
#'
#' @export
plot_iamse_conditioning <- function(res, years = NULL,
                                   col = iamse_cols(1),
                                   col.assess = iamse_cols(2)[2],
                                   reps = FALSE){

    stopifnot(inherits(res, "iamse.cond"))
    ny <- ncol(res$FM)
    if(is.null(years)) years <- res$obs$years
    nrep <- nrow(res$FM)
    ink <- iamse_col("ink")
    muted <- iamse_col("muted")
    na <- rep(NA_real_, ny)

    panel <- function(om, ass, ylab, note = NULL, hline = NA, ci = NULL){
        med <- apply(om, 2, stats::median)
        lo <- apply(om, 2, min)
        up <- apply(om, 2, max)
        top <- max(c(up, ass, ci[, "up"], hline), na.rm = TRUE)
        empty_panel(range(years), c(0, 1.08 * top), xlab = "Year", ylab = ylab)
        if(is.finite(hline)){
            graphics::segments(min(years), hline, max(years), hline,
                               col = iamse_col("ref"), lty = 2)
        }
        if(!is.null(ci))
            band(years, ci[, "lo"], ci[, "up"],
                 grDevices::adjustcolor(col.assess, 0.18))
        if(nrep > 1)
            band(years, lo, up, grDevices::adjustcolor(col, 0.18))
        if(reps)
            for(i in seq_len(nrep))
                graphics::lines(years, om[i, ], lwd = 0.6,
                                col = grDevices::adjustcolor(col, 0.45))
        graphics::lines(years, med, col = col, lwd = 2)
        if(!all(is.na(ass)))
            graphics::lines(years, ass, col = col.assess, lwd = 2, lty = 2)
        if(!is.null(note))
            graphics::mtext(note, side = 3, line = 0.1, adj = 0.02, cex = 0.7,
                            col = muted, font = 3)
    }

    sam <- inherits(res, "iamse.cond.age")
    op <- iamse_par(mfrow = if(sam) c(2, 2) else c(3, 2),
                    mar = c(3.4, 4.4, 1.4, 1), oma = c(0, 0, 2, 0))
    on.exit(graphics::par(op))

    if(sam){
        ## relative to the geometric mean where the levels are not comparable
        gm <- function(x) exp(mean(log(x[is.finite(x) & x > 0])))
        o <- res$obs
        rel <- !isTRUE(res$rescale.R0)
        ssbo <- apply(res$ssbs, 2, stats::median)
        div.om <- if(rel) gm(ssbo) else 1
        div.as <- if(rel) gm(o$ssb) else 1
        panel(res$FM, o$fmax, "Fishing mortality (fully selected)")
        panel(res$ssbs / div.om, o$ssb / div.as,
              if(rel) "SSB / mean" else "Spawning stock biomass",
              note = "fitted", ci = o$ssb.ci / div.as)
        cdiv.om <- if(rel) gm(apply(res$cw, 2, stats::median)) else 1
        cdiv.as <- if(rel) gm(o$catch) else 1
        panel(res$cw / cdiv.om, o$catch / cdiv.as,
              if(rel) "Catch / mean" else "Catch", note = "not fitted")
        R <- exp(o$logR)
        iR <- is.finite(R)
        panel(res$rec / gm(apply(res$rec, 2, stats::median)[iR]), R / gm(R),
              "Recruitment / mean",
              note = if(isTRUE(res$rec.fitted)) "fitted (shape)" else "not fitted")
    }else{
        ci <- res$obs$bbmsy.ci
        panel(res$FM, res$obs$ffmsy * res$fmsy, "Fishing mortality")
        panel(res$FM / res$fmsy, res$obs$ffmsy, "F / Fmsy", hline = 1)
        panel(res$esb, na, "Exploitable biomass")
        panel(res$esb / res$esbmsy, res$obs$bbmsy, "ESB / ESBmsy",
              note = "fitted", hline = 1, ci = ci)
        panel(res$cw / res$msy, res$obs$cmsy, "Catch / MSY",
              note = "not fitted", hline = 1)
        panel(res$rec, na, "Recruitment")
    }

    ## common legend above the panels
    graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0),
                  new = TRUE)
    graphics::plot.new()
    labs <- c(if(nrep > 1) paste0("operating model (median, ", nrep,
                                  " replicates)") else "operating model",
              "assessment")
    graphics::legend("top", legend = labs, col = c(col, col.assess),
                     lwd = 2, lty = c(1, 2), horiz = TRUE, bty = "n",
                     cex = 0.85, text.col = ink, seg.len = 2.2, inset = 0.005)
    invisible(NULL)
}


#' @name print.iamse.cond
#'
#' @title Print a conditioned operating model
#'
#' @param x an object of class `iamse.cond`
#' @param ... ignored
#'
#' @return Invisibly `x`.
#'
#' @export
print.iamse.cond <- function(x, ...){
    ny <- ncol(x$FM)
    cat("Operating model conditioned on a spict assessment\n")
    cat("  replicates      : ", nrow(x$FM), " (all converged)\n", sep = "")
    cat("  historic years  : ", ny, " (", x$obs$years[1], "-",
        x$obs$years[ny], " of ", x$obs$nya, " assessment years)\n", sep = "")
    cat("  method / target : ", x$method, " / ", x$target, "\n", sep = "")
    cat("  F random walk sd: ", signif(x$sdF, 3), "\n", sep = "")
    ## Residuals of the quantity that was actually fitted.  With
    ## target = "shape" the objective compares the two series after removing
    ## their geometric means, so the level offset it deliberately ignores must
    ## be removed here too - otherwise the number looks far worse than the fit.
    logObs <- log(x$obs$bbmsy)
    logPred <- log(apply(x$esb, 2, stats::median) / x$esbmsy)
    if(identical(x$target, "shape")){
        logObs <- logObs - mean(logObs)
        logPred <- logPred - mean(logPred)
    }
    fit.rmse <- sqrt(mean((logObs - logPred)^2))
    cat("  fitted   log rmse : ",
        if(identical(x$target, "shape")) "ESB/ESBmsy, shape only " else "ESB/ESBmsy             ",
        signif(fit.rmse, 3), "\n", sep = "")
    if(identical(x$target, "shape"))
        cat("  level offset      : ",
            signif(exp(mean(log(apply(x$esb, 2, stats::median) / x$esbmsy)) -
                       mean(log(x$obs$bbmsy))), 3),
            " (operating model / assessment, not fitted)\n", sep = "")
    cw.rmse <- sqrt(mean((log(x$obs$cmsy) -
                          log(apply(x$cw, 2, stats::median) / x$msy))^2))
    cat("  unfitted log rmse : C/MSY                  ",
        signif(cw.rmse, 3), "\n", sep = "")
    cat("  Bmsy / unfished : ", signif(x$bmsy.frac[["om"]], 3),
        " (operating model) vs ", signif(x$bmsy.frac[["spict"]], 3),
        " (assessment)\n", sep = "")
    cat("  F/Fmsy last year: ", signif(stats::median(x$FM[, ny]) / x$fmsy, 3),
        " (operating model) vs ", signif(x$obs$ffmsy[ny], 3),
        " (assessment)\n", sep = "")
    invisible(x)
}
