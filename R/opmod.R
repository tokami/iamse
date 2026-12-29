#' Initialise the operating model over the historical period
#'
#' @description `init_pop()` simulates the stock over the `dat$ny` historical
#'   years, season by season: it draws the noise of the replicate (or uses
#'   `set$errs`), starts from the equilibrium of the first year, runs the
#'   burn-in period (`set$burnin`), and records the population, the catches
#'   and the catch, index and effort observations. [run_mse()] calls it once
#'   per replicate and projects the result with [advance_pop()].
#'
#' @param dat Data list, see [check_dat()].
#' @param set Settings list, see [check_set()]; `NULL` (default) uses
#'   `check_set()` (no noise).
#' @param out.opt What to return: `1` (default) the full history (see
#'   Value); `2`, `3` the total or spawning biomass at the start of the last
#'   historical year relative to the reference point `dat$depl.quant` of
#'   `dat$ref`; `6` the same as `2` for the first year; `4` the total
#'   biomass and `5` the catch of the last historical year. Options 2 to 6
#'   are used by [est_depletion()].
#' @param verbose Logical; print messages. Default `TRUE`.
#' @param plot Logical; plot the numbers at length per season in every year
#'   (needs the length-based processes, `dat$plba`). Default `FALSE`.
#' @param dbg Debugging level; `> 0` prints the initial age distribution of
#'   [init_dist_r()], the C++ implementation and the burn-in for comparison.
#'   Default `0`.
#'
#' @return With `out.opt = 1`, a list with the numbers (`lastNAA`) and
#'   fishing mortality (`lastFAA`) at age-season of the last season; the
#'   annual biomasses `TSBfinal`, `SSBfinal`, `ESBfinal` (at the start or end
#'   of the year, see `set$recordLast`); the years x seasons matrices of the
#'   total (`TSB`, `TSB1plus`), exploitable (`ESB`) and spawning (`SSB`)
#'   biomass, the catch (`CW`) and the fishing mortality (`FM`, including
#'   its noise); the recruitment (`rec`), the spawning potential ratio
#'   (`SPR`) and the unfished spawning biomass (`SSB0`) per year; `TACs`;
#'   the noise (`errs`); and the observations (`obs`). Otherwise a single
#'   number, see `out.opt`.
#'
#'   The catch at age `obs$obsCA` is annual (years x ages). With catches
#'   observed per season (`dat$catchSeasons == dat$ns`, `ns > 1`),
#'   `obs$obsCAS` holds it per season: a list of `ns` matrices (years x
#'   ages), each with noise of its own (`errs$time$eCmvAS`, see
#'   `caas_errs()`), and `obsCA` is their sum (without `set$sampling`). The
#'   weights, maturity and natural mortality at age per season are in
#'   `WAAsS`, `WAAcS`, `propMatureS` and `obsMAAS` (same layout). Otherwise
#'   these are `NULL`.
#'
#' @seealso [advance_pop()], [run_mse()]
#'
#' @examples
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' pop <- init_pop(dat, check_set(), verbose = FALSE)
#' rowSums(pop$CW)
#'
#' @export
init_pop <- function(dat, set = NULL, out.opt = 1, verbose = TRUE,
                    plot = FALSE, dbg = 0) {

    ## input data:
    ## Number of years (ny)
    ## Maximum age of species (amax)
    ## Natural mortality (M)
    ## weight-at-age start (weightS)
    ## weight-at-age mid (weightH)
    ## maturity-at-age (mat)
    ## proportion of Z before maturation (pzbm)


    if(is.null(set)) set <- check_set()
    ## the observations only for the full history (out.opt = 1); their noise
    ## is drawn anyway (get_errs()), so the random stream is the same
    full <- out.opt == 1
    ## compositions at length (set$lengthComps, needs dat$plba)
    lenobs <- length_comps(dat, set)
    ny <- dat$ny
    ns <- dat$ns
    nt <- ny * ns
    yvec <- dat$yvec
    svec <- dat$svec
    s1vec <- dat$s1vec
    s1avec <- dat$s1avec
    as2a <- dat$as2a
    indage0 <- dat$indage0
    nsC <- dat$catchSeasons
    nyC <- dat$nyC
    if(is.numeric(nyC)){
        if(nyC > ny){
            nyC <- ny
            if(verbose) writeLines("Period for catch observations ('dat$nyC') is larger than historical period ('dat$ny'). Setting nyC == ny. ")
        }
        idxC <- (ny - nyC + 1):ny
    }
    nyI <- dat$nyI
    for(i in 1:length(nyI)){
        if(is.numeric(nyI) && any(nyI > ny) && verbose) writeLines("Period for index observations ('dat$nyI') is larger than historical period ('dat$ny'). Setting nyI == ny. ")
        if(is.numeric(nyI) && nyI[i] > ny){
            nyI[i] <- ny
        }
    }
    surveyTimes <- dat$surveyTimes
    nsurv <- length(surveyTimes)
    ## closest season
    seasonStart <- seq(0,1-1/ns,1/ns)
    if(is.numeric(nyI)){
        idxS <- rep(0, nsurv)
        for(i in 1:nsurv){
            tmp <- seasonStart[seasonStart <= surveyTimes[i]]
            idxS[i] <- which.min((tmp - surveyTimes[i])^2)
        }
    }
    ## effort
    nyE <- dat$nyE
    nsE <- dat$effortSeasons
    if(is.numeric(nyE)){
        if(nyE > ny){
            nyE <- ny
            if(verbose) writeLines("Period for effort observations ('dat$nyE') is larger than historical period ('dat$ny'). Setting nyE == ny. ")
        }
        idxE <- (ny - nyE + 1):ny
    }

    ## species data
    amax <- dat$amax + 1  ## age 0
    asmax <- amax * ns ## continuous max age
    ## age-season groups of all growth-type groups (see check_dat())
    nasg <- length(dat$as2a)
    M <- dat$M
    ## calendar season of each age-season group (columns of M and FM)
    as2c <- as2c_of(dat)
    FM <- dat$FM
    weight <- dat$weight
    if(!inherits(weight,"matrix")){
        weight <- matrix(weight, nasg, ny)
    }
    weightF <- dat$weightF
    if(!inherits(weightF,"matrix")){
        weightF <- matrix(weightF, nasg, ny)
    }
    ## maturity in the spawning biomass (biomass-weighted, see check_dat())
    mat <- spawn_mat(dat)
    sel <- dat$sel
    Msel <- dat$Msel
    pzbm <- dat$pzbm
    R0 <- check_par(dat$R0, ny)
    h <- check_par(dat$h, ny)
    alpha <- check_par(dat$recAlpha, ny)
    beta <- check_par(dat$recBeta, ny)
    initN <- dat$initN
    q <- dat$q
    if(length(q) < nsurv) q <- rep(q, nsurv)
    ## survey hyperstability (beta above is the recruitment parameter)
    betaI <- dat$beta
    if(length(betaI) < nsurv) betaI <- rep(betaI, nsurv)
    qE <- dat$qE
    spawning <- dat$spawning

    ## errors
    errs <- list()
    errs$time <- get_errs(dat, set, 1:dat$ny)
    errs$rep <- get_errs(dat, set, 1, rep = TRUE)
    ## seasonal catch at age: drawn last, only with seasonal catches
    errs$time$eCmvAS <- caas_errs(dat, set, 1:dat$ny)

    ## Flags
    mselFlag <- inherits(Msel, "list") && length(Msel) > 1
    selFlag <- inherits(sel, "list") && length(sel) > 1

    ## containers
    TSB <- TSB1plus <- ESB <- SSB <- CW <- rec <- matrix(0, nrow=ny, ncol=ns)
    TACs <- TSBfinal <- SSBfinal <- ESBfinal <- rep(NA, ny)
    CAA <- vector("list", ny)
    for(i in 1:ny) CAA[[i]] <- matrix(NA, nrow = nasg, ncol = ns)
    ## observations
    if(all(!is.na(dat$surveyTimes)) && is.numeric(nyI)){
        obsI <- timeI <- vector("list", nsurv)
    }else{
        obsI <- timeI <- NULL
    }
    ## observations at age
    obsMAA <- matrix(0, nrow = ny, ncol = amax)
    if(lenobs){
        obsCL <- matrix(0, nrow = length(idxC), ncol = dim(dat$plba)[2])
    } else {
        obsCL <- NULL
    }
    obsCA <- matrix(0, nrow = length(idxC), ncol = amax)
    ## seasonal catch at age (one matrix per season), with seasonal catches
    seasCA <- ns > 1 && nsC == ns
    obsCAS <- if(seasCA) replicate(ns, obsCA, simplify = FALSE) else NULL
    ## natural mortality at age per season (with seasonal catches)
    obsMAAS <- if(seasCA) replicate(ns, matrix(0, nrow = ny, ncol = amax),
                                    simplify = FALSE) else NULL
    obsIA <- vector("list", nsurv)
    for(i in 1:nsurv) obsIA[[i]] <- matrix(0, nrow = ny, ncol = amax)
    if(lenobs){
        obsIL <- vector("list", nsurv)
        for(i in 1:nsurv) obsIL[[i]] <- matrix(0, nrow = ny, ncol = length(dat$mids))
    } else {
        obsIL <- NULL
    }

    ## Initialise NAA
    ## TODO: use mean for all!
    hy <- h[1] * errs$time$eH[1] * errs$rep$eH
    R0y <- R0[1] * mean(errs$time$eR0 * errs$rep$eR0) ## * errs$time$eR0[1] * errs$rep$eR0
    maty <- as.numeric(t(mat)) * errs$time$eMat[1] * errs$rep$eMat
    ## spawning output per unit biomass (maturity x fecundity), drives recruitment
    fecv <- fecun_of(dat)
    weighty <- as.numeric(t(weight[,1])) * errs$time$eW[1] * errs$rep$eW
    weightFy <- as.numeric(t(weightF[,1])) * errs$time$eW[1] * errs$rep$eW
    sely <- as.numeric(t(sel[[1]])) * errs$time$eSel[1] * errs$rep$eSel
    msely <- as.numeric(t(Msel[[1]]))
    Mbi <- M[1,as2c] * msely * mean(errs$time$eM * errs$rep$eM) ## BEFORE: * errs$time$eM[1] * errs$rep$eM
    Fbi <- FM[1,as2c] * sely  * mean(errs$time$eF * errs$rep$eF) ## TODO: F,M different in various seasons?
    ZAA <-  Mbi + Fbi
    alphay <- alpha[1] * errs$time$eAlpha[1] * errs$rep$eAlpha
    betay <- beta[1] * errs$time$eBeta[1] * errs$rep$eBeta

    ## Floor recruitment at 1e-10 where it can become negative; the same rule
    ## as sim_hist() (R/conditioning.R), which cannot clamp only negatives
    clamp <- rec_clamp(dat$SR, h * errs$time$eH * errs$rep$eH)

    ## Start at the equilibrium for the initial F (not at the unfished
    ## recruitment, from which a stock-recruitment relationship takes
    ## centuries to settle). sim_hist() (R/conditioning.R) mirrors this.
    eRbi <- mean(errs$time$eR * errs$rep$eR)
    ssbpr0bi <- rep(NA_real_, ns)
    for(s in 1:ns){
        if(spawning[s] > 0)
            ssbpr0bi[s] <- get_ssb0(Mbi, maty * fecv, weighty, fecun = 1, asmax, ns,
                                    spawning, R0 = R0y * eRbi,
                                    indage0 = indage0, season = s, FM = 0,
                                    pzbm = pzbm) /
                (R0y * eRbi)
    }
    Req <- eq_rec(init_dist_r(Mbi, Fbi, ns, asmax, indage0, spawning, 1), ZAA,
                  weighty, maty * fecv, pzbm, spawning, asmax, indage0, ns, dat$SR,
                  hy, ssbpr0bi, R0y, dat$bp, betay, alphay, eRbi)
    burnin <- burnin_years(if(is.null(set)) NA else set$burnin, is.null(Req))
    if(is.null(Req)) Req <- R0y * eRbi
    NAASbi <- init_dist_r(Mbi, Fbi, ns, asmax, indage0, spawning, Req)

    ## Burn-in period
    if(is.numeric(burnin) && burnin > 0){
        for(y in 1:burnin){
            Fbi <- FM[1,as2c] * sely * mean(errs$time$eF * errs$rep$eF)
            Mbi <- M[1,as2c] * msely * mean(errs$time$eM * errs$rep$eM)
            Zbi <- Mbi + Fbi
            for(s in 1:ns){
                if(spawning[s] > 0){
                    SSBtmp <- sum(NAASbi * weighty * maty * fecv * exp(-pzbm * Zbi))
                    recbi <- spawning[s] * rec_func(h = hy, SSBPR0 = ssbpr0bi[s],
                                                   SSB = SSBtmp,
                                                   R0 = R0y, method = dat$SR,
                                                   bp = dat$bp,
                                                   beta = betay,
                                                   gamma = dat$recGamma,
                                                   alpha = alphay) * mean(errs$time$eR * errs$rep$eR)
                    if(clamp) recbi <- max(recbi, 1e-10)
                    NAASbi <- rec_naas(NAASbi, recbi, asmax, indage0)
                }
                ## decay and ageing
                NAASbi <- age_naas(NAASbi * exp(-Zbi), asmax, indage0)
            }
        }
    }
    NAAS <- NAASbi

    if(dbg > 0){
        Mbi <- M[1,as2c] * msely * mean(errs$time$eM * errs$rep$eM) ## BEFORE: * errs$time$eM[1] * errs$rep$eM
        Fbi <- FM[1,as2c] * sely  * mean(errs$time$eF * errs$rep$eF) ## TODO: F,M different in various seasons?
        ## init_dist  only correct if F=0, so okay for get_ssb0
        print(data.frame(initR = init_dist_r(Mbi, Fbi, dat$ns, dat$asmax,
                                           dat$indage0, dat$spawning,
                                           dat$R0 * mean(errs$time$eR * errs$rep$eR)),
                         initC = init_dist(Mbi, Fbi,
                                          dat$R0 * mean(errs$time$eR * errs$rep$eR),
                                          dat$spawning,  dat$indage0, dat$asmax),
                         burnIn = NAASbi))
    }

    SSB0vec <- rep(NA,ny)
    SPRvec <- rep(NA,ny)

    ## main loop
    for(y in 1:ny){

        ## Adding noise
        selInd <- ifelse(selFlag, y, 1)
        sely <- as.numeric(t(sel[[selInd]])) * errs$time$eSel[y] * errs$rep$eSel
        FAA <- FM[y,as2c] * errs$time$eF[y] * errs$rep$eF * sely
        mselInd <- ifelse(mselFlag, y, 1)
        MAA <- M[y,as2c] * as.numeric(t(Msel[[mselInd]])) * errs$time$eM[y] * errs$rep$eM
        ZAA <- MAA + FAA
        if(full && seasCA){
            ms <- at_seasons(MAA, ns, dat$asmax, spawning)
            for(s in 1:ns) obsMAAS[[s]][y,] <- ms[,s]
        }
        maty <- as.numeric(t(mat)) * errs$time$eMat[y] * errs$rep$eMat
        weighty <- as.numeric(t(weight[,y])) * errs$time$eW[y] * errs$rep$eW
        weightFy <- as.numeric(t(weightF[,y])) * errs$time$eW[y] * errs$rep$eW
        hy <- h[y] * errs$time$eH[y] * errs$rep$eH
        R0y <- R0[y] * errs$time$eR0[y] * errs$rep$eR0
        alphay <- alpha[y] * errs$time$eAlpha[y] * errs$rep$eAlpha
        betay <- beta[y] * errs$time$eBeta[y] * errs$rep$eBeta

        if(plot){
            par(mfrow = n2mfrow(ns),
                mar = c(2,2,1,1), oma = c(4,4,3,1))
        }


        ## process noise on the numbers at age (survival, as in SAM), at the
        ## start of the year; the recruits get their own noise (eR)
        if(!is.null(errs$time$eN)) NAAS <- NAAS * errs$time$eN[y, as2a]

        ## seasons
        for(s in 1:ns){

            if(s == 1 && set$recordLast == 0){
                ## beginning of year biomasses
                TSBfinal[y] <- sum(NAAS * weighty)
                ESBfinal[y] <- sum(NAAS * weighty * sely)
                SSBfinal[y] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
            }

            if(plot) plot(as.vector(NAAS %*% dat$plba), ty= 'b',
                          xlab = "", ylab = "")

            ## index observations
            if(full && is.numeric(nyI) && set$surveyBeforeRec){
                if(s %in% idxS){
                    idxi <- which(idxS == s)
                    for(i in 1:length(idxi)){
                        ## time since the start of the season, in years; ZAA is per season
                        surveyTime <- surveyTimes[idxi[i]] - seasonStart[idxS[idxi[i]]]
                        NAAsurv <- exp(log(NAAS) - ZAA * surveyTime * ns)
                        ESBsurv <- NAAsurv * survey_weight(dat$selI[[idxi[i]]], sel[[selInd]], weighty, weightFy) * as.numeric(t(dat$selI[[idxi[i]]]))
                        ## Total index (for spict)
                        obsI[[idxi[i]]] <- c(obsI[[idxi[i]]], q[idxi[i]] * sum(ESBsurv)^betaI[idxi[i]] * errs$time$eI[[idxi[i]]][y] * errs$rep$eI[[idxi[i]]])
                        if(is.null(timeI[[idxi[i]]]))
                            timeIi <- 0 else timeIi <- floor(tail(timeI[[idxi[i]]],1))
                        timeI[[idxi[i]]] <- c(timeI[[idxi[i]]], timeIi + 1 + surveyTimes[idxi[i]])
                        ## Index by age (sam, sms)
                        obsIA[[idxi[i]]][y,] <- q[idxi[i]] * sum_at_age(NAAsurv *
                                                                           as.numeric(t(dat$selI[[idxi[i]]])), as2a) * errs$time$eImvA[[idxi[[i]]]][y,] * as.numeric(errs$rep$eImvA[[idxi[[i]]]])
                        ## Index by length
                        if(lenobs){
                            obsIL[[idxi[i]]][y,] <- q[idxi[i]] * (NAAsurv * as.numeric(t(dat$selI[[idxi[i]]])) * errs$time$eImvL[[idxi[[i]]]][y,] * as.numeric(errs$rep$eImvL[[idxi[[i]]]])) %*% survey_plba(dat, idxi[i])
                        }
                    }
                }
            }
            ## observing annual M
            if(full) obsMAA[y,] <- obsMAA[y,] + gtg_mean(MAA, asmax)[seq(s,asmax,ns)]

            ## recruitment
            if(spawning[s] > 0){
                ## Survivors from previous season/year
                ## spawning output (pre-recruitment mortality)
                SPO <- sum(NAAS * weighty * maty * fecv * exp(-pzbm * ZAA))
                SSB0 <- get_ssb0(MAA, maty * fecv, weighty, fecun=1, asmax,
                                 ns, spawning, indage0 = indage0,
                                 R0 = R0y * errs$time$eR[y] * errs$rep$eR,
                                 season = s, FM = 0, pzbm = pzbm)

                SSB0vec[y] <- SSB0
                SPRvec[y] <- SSB0/(R0y * errs$time$eR[y] * errs$rep$eR)

                rec[y,s] <-  spawning[s] * rec_func(h = hy,
                                                   SSBPR0 = SSB0/(R0y * errs$time$eR[y] * errs$rep$eR),
                                                   SSB = SPO,
                                                   R0 = R0y, method = dat$SR,
                                                   bp = dat$bp,
                                                   beta = betay,
                                                   gamma = dat$recGamma,
                                                   alpha = alphay) * errs$time$eR[y] * errs$rep$eR
                if(clamp) rec[y,s] <- max(rec[y,s], 1e-10)
                NAAS <- rec_naas(NAAS, rec[y,s], asmax, indage0)
            }

            ## catch
            CAA[[y]][,s] <- baranov(FAA, MAA, NAAS)
            CW[y,s] <- sum(CAA[[y]][,s] * weightFy)

            ## TSB
            TSB[y,s] <- sum(NAAS * weighty)
            TSB1plus[y,s] <- sum(NAAS[-1] * weighty[-1])
            ## ESB
            ESB[y,s] <- sum(NAAS * weighty * sely)
            ## SSB
            SSB[y,s] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))

            ##
            if(full && is.numeric(nyI) && !set$surveyBeforeRec){
                if(s %in% idxS){
                    idxi <- which(idxS == s)
                    for(i in 1:length(idxi)){
                        ## time since the start of the season, in years; ZAA is per season
                        surveyTime <- surveyTimes[idxi[i]] - seasonStart[idxS[idxi[i]]]
                        NAAsurv <- exp(log(NAAS) - ZAA * surveyTime * ns)
                        ESBsurv <- NAAsurv * survey_weight(dat$selI[[idxi[i]]], sel[[selInd]], weighty, weightFy) * as.numeric(t(dat$selI[[idxi[i]]]))
                        ## Total index (for spict)
                        obsI[[idxi[i]]] <- c(obsI[[idxi[i]]], q[idxi[i]] * sum(ESBsurv)^betaI[idxi[i]] * errs$time$eI[[idxi[i]]][y] * errs$rep$eI[[idxi[i]]])
                        if(is.null(timeI[[idxi[i]]]))
                            timeIi <- 0 else timeIi <- floor(tail(timeI[[idxi[i]]],1))
                        timeI[[idxi[i]]] <- c(timeI[[idxi[i]]], timeIi + 1 + surveyTimes[idxi[i]])
                        ## Index by age (sam, sms)
                        obsIA[[idxi[i]]][y,] <- q[idxi[i]] * sum_at_age(NAAsurv *
                                                                           as.numeric(t(dat$selI[[idxi[i]]])), as2a) * errs$time$eImvA[[idxi[[i]]]][y,] * as.numeric(errs$rep$eImvA[[idxi[[i]]]])
                        ## Index by length
                        if(lenobs){
                            obsIL[[idxi[i]]][y,] <- q[idxi[i]] * (NAAsurv * as.numeric(t(dat$selI[[idxi[i]]])) * errs$time$eImvL[[idxi[[i]]]][y,] * as.numeric(errs$rep$eImvL[[idxi[[i]]]])) %*% survey_plba(dat, idxi[i])
                        }
                    }
                }
            }

            ## Exponential decay
            NAAS <- NAAS * exp(-ZAA)
            if(s == ns && set$recordLast == 1){
                ## end of year biomasses
                TSBfinal[y] <- sum(NAAS * weighty)
                ESBfinal[y] <- sum(NAAS * weighty * sely)
                SSBfinal[y] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
            }
            ## Continuous ageing
            NAAS <- age_naas(NAAS, asmax, indage0)
        }
    }

    ## a single number (est_depletion()): no observations needed
    if(!full){
        out <- NULL
        if(out.opt %in% c(2,3,6)){
            refs <- dat$ref
            if(is.null(refs)){
                warning("The reference points are not part of dat! Use est_ref_levels to estimate them")
            }else if(out.opt == 2){
                out <- TSBfinal[ny]/refs[[dat$depl.quant]][ny]
            }else if(out.opt == 3){
                out <- SSBfinal[ny]/refs[[dat$depl.quant]][ny]
            }else if(out.opt == 6){
                out <- TSBfinal[1]/refs[[dat$depl.quant]][1]
            }
        }else if(out.opt == 4){
            out <- TSBfinal[ny]
        }else if(out.opt == 5){
            out <- CW[ny]
        }
        return(out)
    }

    ## account for nyhist (nyC, nyI)
    if(is.numeric(nyI) && all(!is.na(dat$surveyTimes))){
        for(i in 1:nsurv){
            timeI[[i]] <- timeI[[i]][(ny-nyI[i]+1):ny]
            obsI[[i]] <- obsI[[i]][(ny-nyI[i]+1):ny]
            obsIA[[i]] <- obsIA[[i]][(ny-nyI[i]+1):ny,]
            if(lenobs){
                obsIL[[i]] <- obsIL[[i]][(ny-nyI[i]+1):ny,]
            }
            rownames(obsIA[[i]]) <- as.character((ny-nyI[i]+1):ny)
            colnames(obsIA[[i]]) <- as.character(0:dat$amax)
            attributes(obsIA[[i]]) <- c(attributes(obsIA[[i]]), list(time = dat$surveyTimes))
            if(lenobs){
                rownames(obsIL[[i]]) <- as.character((ny-nyI[i]+1):ny)
                colnames(obsIL[[i]]) <- as.character(dat$mids)
                attributes(obsIL[[i]]) <- c(attributes(obsIL[[i]]), list(time = dat$surveyTimes))
            }
        }
    }
    obsMAA <- obsMAA[(ny-nyC+1):ny,]
    rownames(obsMAA) <- as.character((ny-nyC+1):ny)
    colnames(obsMAA) <- as.character(0:dat$amax)


    ## catch & effort observations
    ## ----------------
    if(ns > 1){
        ## Catch - seasonal OM
        ## ----------------
        if(nsC == 1){
            ## annual catches
            ## ----------------
            ## total catches (spict)
            obsC <- apply(CW[idxC,], 1, sum) *
                errs$time$eC[idxC] * errs$rep$eC
            timeC <- idxC
            ## catch observations at age (SAM, SMS) and length
            for(y in 1:length(idxC)){
                obsCA[y,] <- sum_at_age(apply(CAA[[idxC[y]]],
                                                 1, sum), as2a) *
                    errs$time$eCmvA[idxC[y],] * as.numeric(errs$rep$eCmvA)
                if(lenobs){
                    obsCL[y,] <- as.numeric(apply(CAA[[idxC[y]]], 1, sum) %*% dat$plba) *
                        errs$time$eCmvL[idxC[y],] * as.numeric(errs$rep$eCmvL)
                }
            }

        }else if(nsC == ns){
            ## seasonal catches (for each season in OM)
            ## ----------------
            obsC <- as.numeric(t(CW[idxC,] *
                                 errs$time$eC[idxC] * errs$rep$eC))
            timeC <- rep(idxC, each = ns) + rep(seasonStart, nyC)
            ## catch observations at age per season (noise of its own),
            ## the annual ones are their sum
            for(y in 1:length(idxC)){
                caas <- season_at_age(CAA[[idxC[y]]], as2a)
                for(s in 1:ns)
                    obsCAS[[s]][y,] <- caas[,s] * errs$time$eCmvAS[[s]][idxC[y],] *
                        as.numeric(errs$rep$eCmvA)
                obsCA[y,] <- Reduce(`+`, lapply(obsCAS, function(m) m[y,]))
                if(lenobs){
                    obsCL[y,] <- as.numeric(apply(CAA[[idxC[y]]], 1, sum) %*% dat$plba) *
                        errs$time$eCmvL[idxC[y],] * as.numeric(errs$rep$eCmvL)
                }
            }
        }else{
            ## seasonal catches not aligning with seasones in OM (not implemented)
            stop("Catch observation seasons and operating model seasons do not match. Not yet implemented!")
        }
        ## Effort - seasonal OM
        ## ----------------
        if(is.numeric(nyE)){
            if(nsE == 1){
                ## annual effort
                ## ----------------
                obsE <- apply(FM[idxE,], 1, sum) * errs$time$eF[idxE] * errs$rep$eF * qE * errs$time$eE[idxE] * errs$rep$eE
                timeE <- idxE
            }else if(nsE == ns){
                ## seasonal effort (for each season in OM)
                ## ----------------
                obsE <- as.numeric(t(FM[idxE,] * errs$time$eF[idxE] * errs$rep$eF * qE * errs$time$eE[idxE] * errs$rep$eE))
                timeE <- rep(idxE, each = ns) + rep(seasonStart, nyE)
            }else{
                ## seasonal effort not aligning with seasones in OM (not implemented)
                stop("Effort observation seasons and operating model seasons do not match. Not yet implemented!")
            }
        }else{
            obsE <- NULL
            timeE <- NULL
        }
    }else{
        ## annual OM
        ## Catch
        if(nsC > 1) writeLines("Set dat$ns to > 1 for seasonal catches. Generating annual catches!")
        obsC <- CW[idxC,] * errs$time$eC[idxC] * errs$rep$eC
        timeC <- idxC
        ## catch observations at age
        for(y in 1:length(idxC)){
            obsCA[y,] <- sum_at_age(CAA[[idxC[y]]], as2a) * errs$time$eCmvA[idxC[y],] * as.numeric(errs$rep$eCmvA)
            if(lenobs){
                obsCL[y,] <- as.numeric(as.vector(CAA[[idxC[y]]]) %*% dat$plba) * errs$time$eCmvL[idxC[y],] * as.numeric(errs$rep$eCmvL)
            }
        }

        ## Effort
        if(is.numeric(nyE)){
            if(nsE > 1) writeLines("Set dat$ns to > 1 for seasonal effort. Generating annual catches!")
            obsE <- FM[idxE,] * errs$time$eF[idxE] * errs$rep$eF * qE * errs$time$eE[idxE] * errs$rep$eE
            timeE <- idxE
        }else{
            obsE <- NULL
            timeE <- NULL
        }
    }
    rownames(obsCA) <- as.character((ny-nyC+1):ny)
    colnames(obsCA) <- as.character(0:dat$amax)
    if(lenobs){
        rownames(obsCL) <- as.character((ny-nyC+1):ny)
        colnames(obsCL) <- as.character(dat$mids)
    }


    ## other observations (required by SAM)
    ## ----------------
    ## natural mortality


    ## proportion mature
    propMature <- matrix(mean_at_age(dat$mat, dat$as2a),
                         length(idxC), amax, byrow = TRUE) ## matrix(rowSums(dat$mat), length(idxC), amax, byrow = TRUE)
    rownames(propMature) = as.character((ny-nyC+1):ny)
    colnames(propMature) = as.character(0:dat$amax)

    ## mean stock weight
    tmp <- sapply(1:ny, function(x) mean_at_age(weight[,x], dat$as2a))
    WAAs <- t(tmp)[idxC,]
    rownames(WAAs) = as.character((ny-nyC+1):ny)
    colnames(WAAs) = as.character(0:dat$amax)

    ## mean catch weight
    tmp <- sapply(1:ny, function(x) mean_at_age(weightF[,x], dat$as2a))
    WAAc <- t(tmp)[idxC,]
    rownames(WAAc) = as.character((ny-nyC+1):ny)
    colnames(WAAc) = as.character(0:dat$amax)

    ## per season (with seasonal catches): lists of years x ages matrices
    WAAsS <- WAAcS <- propMatureS <- NULL
    if(seasCA){
        seas <- function(f) lapply(1:ns, function(s){
            m <- t(vapply(idxC, function(x) f(x)[,s], numeric(amax)))
            dimnames(m) <- list(as.character(idxC), as.character(0:dat$amax))
            m
        })
        obsMAAS <- lapply(obsMAAS, function(m){
            m <- m[idxC, , drop = FALSE]
            dimnames(m) <- list(as.character(idxC), as.character(0:dat$amax))
            m
        })
        WAAsS <- seas(function(x) at_seasons(weight[,x], ns, dat$asmax, spawning))
        WAAcS <- seas(function(x) at_seasons(weightF[,x], ns, dat$asmax, spawning))
        propMatureS <- seas(function(x) at_seasons(dat$mat, ns, dat$asmax, spawning))
    }

    ## proportion females
    propFemale <- matrix(0.0, length(idxC), amax)
    rownames(propFemale) <- as.character((ny-nyC+1):ny)
    colnames(propFemale) <- as.character(0:dat$amax)

    ## landing fraction
    landFrac = matrix(1.0, length(idxC), amax)
    rownames(landFrac) <- as.character((ny-nyC+1):ny)
    colnames(landFrac) <- as.character(0:dat$amax)


    obs <- list(obsC = obsC,
                timeC = timeC,
                obsI = obsI,
                timeI = timeI,
                obsE = obsE,
                timeE = timeE,
                obsCA = obsCA,
                obsCAS = obsCAS,
                obsMAAS = obsMAAS,
                WAAsS = WAAsS,
                WAAcS = WAAcS,
                propMatureS = propMatureS,
                obsCL = obsCL,
                obsIA = obsIA,
                obsIL = obsIL,
                obsMAA = obsMAA,
                propMature = propMature,
                WAAs = WAAs,
                WAAc = WAAc,
                propFemale = propFemale,
                landFrac = landFrac)

    ## year labels and times: calendar years (dat$startYear)
    yoff <- year_off(dat)
    obs <- label_years(obs, yoff)

    atti <- attributes(obs$obsCA)
    for(j in 1:length(atti$dimnames)){
        maxi <- max(nchar(atti$dimnames[[j]]))
        attributes(obs$obsCA)$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi] <- paste0(sapply(maxi - nchar(atti$dimnames[[j]])[nchar(atti$dimnames[[j]]) < maxi], function(x)
            rep("0",x)),
            atti$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi])
    }
    if(seasCA){
        for(s in 1:ns) dimnames(obs$obsCAS[[s]]) <- dimnames(obs$obsCA)
        attr(obs$obsCAS, "spawning") <- spawning
    }
    if(lenobs){
        atti <- attributes(obs$obsCL)
        for(j in 1:length(atti$dimnames)){
            maxi <- max(nchar(atti$dimnames[[j]]))
            attributes(obs$obsCL)$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi] <- paste0(sapply(maxi - nchar(atti$dimnames[[j]])[nchar(atti$dimnames[[j]]) < maxi], function(x)
                rep("0",x)),
                atti$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi])
        }
    }
    for(i in 1:length(obs$obsIA)){
        atti <- attributes(obs$obsIA[[i]])
        for(j in 1:length(atti$dimnames)){
            maxi <- max(nchar(atti$dimnames[[j]]))
            attributes(obs$obsIA[[i]])$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi] <- paste0(sapply(maxi - nchar(atti$dimnames[[j]])[nchar(atti$dimnames[[j]]) < maxi], function(x)
                rep("0",x)),
                atti$dimnames[[j]][ nchar(atti$dimnames[[j]]) < maxi])
        }
    }


    ## samples of n fish of the compositions (set$sampling)
    obs <- sample_obs(obs, set, errs$time[["eS"]], yoff = yoff)

    ## return
    out <- NULL
    out$lastNAA <- NAAS
    out$lastFAA <- FAA
    out$TSBfinal <- TSBfinal
    out$SSBfinal <- SSBfinal
    out$ESBfinal <- ESBfinal
    out$rec <- rec
    out$SPR <- SPRvec
    out$SSB0 <- SSB0vec
    out$TSB <- TSB
    out$TSB1plus <- TSB1plus
    out$ESB <- ESB
    out$SSB <- SSB
    out$FM <- FM * errs$time$eF * errs$rep$eF
    out$CW <- CW
    out$TACs <- TACs
    out$errs <- errs
    out$obs <- obs
    return(out)
}


#' Advance the operating model by one year
#'
#' @description `advance_pop()` projects the stock by one year, season by
#'   season. In the assessment years (every `set$assessmentInterval` years)
#'   the harvest control rule is applied in season `set$assessmentTiming` to
#'   the observations available then; its advice (a catch, an F or an
#'   escapement biomass, see [hcr()]) is converted to the fishing mortality
#'   of the advice period with implementation noise. The noise of the year
#'   is drawn and appended to `hist$errs`, and the year's states and
#'   observations are appended to those of `hist`. [run_mse()] calls it
#'   `set$nysim` times per replicate and rule.
#'
#' @param dat Data list, see [check_dat()].
#' @param hist The state of the stock: the output of [init_pop()] or of the
#'   previous call of `advance_pop()`, with the reference points of every
#'   year in `hist$refs` (see `extend_refs()`).
#' @param set Settings list, see [check_set()].
#' @param hcr The harvest control rule, see [hcr()].
#' @param year Projection year, `1` to `set$nysim`; the assessment years are
#'   counted from the start of the projection.
#' @param verbose Logical; print messages. Default `TRUE`.
#'
#' @return `hist` extended by one year: the same elements as the output of
#'   [init_pop()] (without `TSB1plus`, `SPR`, `SSB0`), the advice of all
#'   years so far (`tacs`, see [get_tacs()]), the realised catch of the last
#'   advice (`TACprev`) and the reference points (`refs`).
#'
#' @seealso [init_pop()], [run_mse()]
#'
#' @export
advance_pop <- function(dat, hist, set, hcr, year, verbose = TRUE) {

    ## indices
    ny <- nrow(hist$TSB)
    y <- ny + 1
    ysim <- y - dat$ny
    yoff <- year_off(dat)   ## year labels of obs: calendar years
    ns <- dat$ns
    s1vec <- dat$s1vec
    as2a <- dat$as2a
    indage0 <- dat$indage0
    nt <- ny * ns
    nyC <- dat$nyC
    nsC <- dat$catchSeasons
    nyI <- dat$nyI
    nysim <- set$nysim
    assessYears <- seq(1, nysim, set$assessmentInterval)
    nyE <- dat$nyE
    nsE <- dat$effortSeasons

    ## survey
    nsurv <- length(dat$surveyTimes)
    seasonStart <- seq(0,1-1/ns,1/ns)
    ## compositions at length (set$lengthComps, needs dat$plba), only if
    ## the history has them
    lenobs <- length_comps(dat, set) && !is.null(hist$obs$obsCL)
    ## the compositions of survey i of the year (at age and length, as in
    ## init_pop()), named by year and sampled (set$sampling) before an
    ## assessment can use them
    survey_comps <- function(obs, i, NAAsurv){
        selIi <- as.numeric(t(dat$selI[[i]]))
        obs$obsIA[[i]] <- rbind(obs$obsIA[[i]],
                                q[i] * sum_at_age(NAAsurv * selIi, as2a) *
                                errs$time$eImvA[[i]][y,] * errs$rep$eImvA[[i]])
        rownames(obs$obsIA[[i]])[nrow(obs$obsIA[[i]])] <- as.character(y + yoff)
        if(lenobs && !is.null(obs$obsIL) && !is.null(errs$time$eImvL[[i]])){
            obs$obsIL[[i]] <- rbind(obs$obsIL[[i]],
                                    as.numeric(q[i] * (NAAsurv * selIi * errs$time$eImvL[[i]][y,] *
                                                       as.numeric(errs$rep$eImvL[[i]])) %*% survey_plba(dat, i)))
            rownames(obs$obsIL[[i]])[nrow(obs$obsIL[[i]])] <- as.character(y + yoff)
        }
        sample_obs(obs, set, errs$time[["eS"]], year = y, yoff = yoff, what = c("IL", "IA"), surveys = i)
    }
    idxS <- rep(0, nsurv)
    if(all(!is.na(dat$surveyTimes))){
        for(i in 1:nsurv){
            ## the season in which the survey takes place, as in init_pop()
            ## (min() here mapped every survey to season 1)
            idxS[i] <- max(which(seasonStart <= dat$surveyTimes[i]))
        }
    }

    ## parameters
    tacs <- hist$tacs
    obs <- hist$obs
    refs <- hist$ref
    amax <- dat$amax + 1  ## age 0
    asmax <- amax * ns
    pzbm <- dat$pzbm
    q <- dat$q
    if(length(q) < nsurv) q <- rep(q, nsurv)
    beta <- dat$beta
    if(length(beta) < nsurv) beta <- rep(beta, nsurv)
    qE <- dat$qE
    ## the rule itself (an "hcr" object, see hcr()); a name is looked up for
    ## code written for earlier versions
    if(is.character(hcr)) hcr <- as_hcr_list(hcr)[[1]]
    tacID <- attr(hcr, "id")
    hcrType <- attr(hcr, "type")
    if(is.null(hcrType)) hcrType <- "tac"
    M <- dat$M
    ## calendar season of each age-season group (columns of M and FM)
    as2c <- as2c_of(dat)
    ## relative F per calendar season in the projection (mean 1)
    fseason <- fseason_of(dat)
    spawning <- dat$spawning
    assessmentTiming <- set$assessmentTiming
    if(length(assessmentTiming) != 1 || !assessmentTiming %in% seq_len(ns))
        stop("set$assessmentTiming has to be a single season between 1 and dat$ns (", ns, ").")
    ## The advice of season s covers one year: seasons s, ..., ns of this year
    ## and 1, ..., s-1 of the next
    assessSeasons <- (seq_len(ns) + assessmentTiming - 2) %% ns + 1

    bbmsySD <- set$bbmsySD
    if(is.null(bbmsySD) || !is.numeric(bbmsySD)) bbmsySD <- 0
    bbmsyBias <- set$bbmsyBias
    if(is.null(bbmsyBias) || !is.numeric(bbmsyBias)) bbmsyBias <- 0
    ffmsySD <- set$ffmsySD
    if(is.null(ffmsySD) || !is.numeric(ffmsySD)) ffmsySD <- 0
    ffmsyBias <- set$ffmsyBias
    if(is.null(ffmsyBias) || !is.numeric(ffmsyBias)) ffmsyBias <- 0
    fmsyBias <- set$fmsyBias
    if(is.null(fmsyBias) || !is.numeric(fmsyBias)) fmsyBias <- 0
    tacSD <- set$tacSD
    if(is.null(tacSD) || !is.numeric(tacSD)) tacSD <- 0

    ## parameters per age
    weight <- dat$weight
    weightF <- dat$weightF
    ## maturity in the spawning biomass (biomass-weighted, see check_dat())
    mat <- spawn_mat(dat)
    sel <- dat$sel
    Msel <- dat$Msel

    ## errors
    errs <- list()
    errs$time <- get_errs(dat, set, ysim, hist)
    ## between-replicate noise is a property of the replicate: keep the one
    ## of the history (drawing it every year made it a yearly noise)
    errs$rep <- if(!is.null(hist$errs$rep)) hist$errs$rep else
                    get_errs(dat, set, 1, hist, rep = TRUE)
    errs$time$eCmvAS <- caas_errs(dat, set, ysim, hist)

    ## Flags
    mselFlag <- inherits(Msel, "list") && length(Msel) > 1
    selFlag <- inherits(sel, "list") && length(sel) > 1

    ## Containers
    tmp <- matrix(0, 1, ns)
    TSB <- rbind(hist$TSB,tmp)
    SSB <- rbind(hist$SSB,tmp)
    ESB <- rbind(hist$ESB,tmp)
    CW  <- rbind(hist$CW,tmp)
    FM  <- rbind(hist$FM,tmp)
    ## Until the advice of this year sets F (in season set$assessmentTiming),
    ## the F of the previous advice applies; before the first advice, the
    ## seasonal pattern of the last historical year
    if(y - 1 > dat$ny){
        ## the F of the last season fished, in the seasonal pattern
        kf <- max(which(fseason > 0))
        FM[y,] <- FM[y-1,kf] / fseason[kf] * fseason
    }else{
        FM[y,] <- FM[y-1,]
    }
    NAA <- obsMAAtmp <- rep(0, amax)
    FAA <- ZAA <- MAA <- CAA <- matrix(NA, length(dat$as2a), ns)
    TACs <- c(hist$TACs, NA)
    rec <- rbind(hist$rec, tmp)
    TSBfinal <- c(hist$TSBfinal, NA)
    SSBfinal <- c(hist$SSBfinal, NA)
    ESBfinal <- c(hist$ESBfinal, NA)

    ## project forward
    ## year-specific inputs (one value or column per historical year): the
    ## projection keeps those of the last historical year
    last <- function(x) if(length(x) > 1) x[min(y, length(x))] else x
    last_col <- function(x) if(is.matrix(x)) x[, min(y, ncol(x))] else x
    R0y <- last(dat$R0) * errs$time$eR0[y] * errs$rep$eR0
    mselInd <- ifelse(mselFlag, y, 1)
    MAA <- M[y,as2c] * as.numeric(t(Msel[[mselInd]])) * errs$time$eM[y] * errs$rep$eM
    hy <- last(dat$h) * errs$time$eH[y] * errs$rep$eH
    maty <- as.numeric(t(mat)) * errs$time$eMat[y] * errs$rep$eMat
    fecv <- fecun_of(dat)
    selInd <- ifelse(selFlag, y, 1)
    sely <- as.numeric(t(sel[[selInd]])) * errs$time$eSel[y] * errs$rep$eSel
    weighty <- as.numeric(last_col(weight)) * errs$time$eW[y] * errs$rep$eW
    weightFy <- as.numeric(last_col(weightF)) * errs$time$eW[y] * errs$rep$eW
    alphay <- last(dat$recAlpha) * errs$time$eAlpha[y] * errs$rep$eAlpha
    betay <- last(dat$recBeta) * errs$time$eBeta[y] * errs$rep$eBeta
    ## Until this year's TAC sets F (in the assessment season), the fishing
    ## mortality of the end of the previous year applies, as for recruitment
    ## in season 1 below. Without this, everything computed before the
    ## assessment (surveys before the assessment, SSB at the start of the year,
    ## pre-recruitment mortality) used ZAA = NA.
    ZAA <- MAA + hist$lastFAA

    ## TAC from previous year (if e.g. interim advice)
    ntac <- ns
    TACprev <- hist$TACprev ## TAC for full interval
    if(is.null(TACprev)){
        TACprev <- utils::tail(as.numeric(t(hist$CW)),ntac)
    }
    ## Use only part before assessment from previous TAC in assessment year
    if(year %in% assessYears){ ## TODO: here also account for intY?
        TACreal <- rep(NA, ntac)
        if(min(set$assessmentTiming) > 1){
            ind <- 1:(min(set$assessmentTiming)-1)
            TACreal[ind] <- utils::tail(TACprev, length(ind))
        }
    }else{
        ## Use full previous TAC if no assessment
        TACreal <- TACprev
    }

    NAAS <- hist$lastNAA
    ## process noise on the numbers at age, as in init_pop()
    if(!is.null(errs$time$eN)) NAAS <- NAAS * errs$time$eN[y, as2a]


    ## seasons
    for(s in 1:ns){

        ## numbers at the start of the season, before the recruits: seen by
        ## the surveys with set$surveyBeforeRec (as in init_pop())
        NAASstart <- NAAS

        if(s == 1 && set$recordLast == 0){
            ## beginning of year biomasses
            TSBfinal[y] <- sum(NAAS * weighty)
            ESBfinal[y] <- sum(NAAS * weighty * sely)
            SSBfinal[y] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
        }

        ## Indices
        indtac <- (year - assessYears[max(which(assessYears <= year))]) * ns + s

        ## Recruitment
        if(spawning[s] > 0){
            ## Survivors from previous season/year
            if(s == 1){
                Ztmp <- hist$lastFAA + MAA  ## i.e. FAA in s=1 is equal to last FAA (pot s=4)
            }else{
                Ztmp <- ZAA
            }
            SSBtmp <- sum(NAAS * weighty * maty * fecv * exp(-pzbm * Ztmp)) ## pre-recruitment mort
            SSB0 <- get_ssb0(MAA, maty * fecv, weighty, fecun=1, asmax, ns,
                             spawning, indage0 = indage0,
                             R0 = R0y * errs$time$eR[y] * errs$rep$eR, season = s,
                             pzbm = pzbm)
            rec[y,s] <- spawning[s] * rec_func(h = hy, SSBPR0 = SSB0/(R0y * errs$time$eR[y] * errs$rep$eR),
                                              SSB = SSBtmp, R0 = R0y,
                                              method = dat$SR, bp = dat$bp,
                                              beta = betay,
                                              gamma = dat$recGamma,
                                              alpha = alphay) * errs$time$eR[y] * errs$rep$eR
            rec[rec<0] <- 1e-10
            NAAS <- rec_naas(NAAS, rec[y,s], asmax, indage0)
        }


        ## index observations before assessment
        if(all(!is.na(dat$surveyTimes))){
            if(s %in% idxS){
                idxi <- which(idxS == s)
                for(i in 1:length(idxi)){
                    if(dat$surveyBeforeAssessment[idxi[i]]){
                        ## survey observation: total catch in weight (spict)
                        ## time since the start of the season, in years; ZAA is per season
                        surveyTime <- dat$surveyTimes[idxi[i]] - seasonStart[idxS[idxi[i]]]
                        NAAsurv <- exp(log(if(isTRUE(set$surveyBeforeRec)) NAASstart else NAAS) - ZAA * surveyTime * ns)
                        ESBsurv <- NAAsurv * survey_weight(dat$selI[[idxi[i]]], sel[[selInd]], weighty, weightFy) * as.numeric(t(dat$selI[[idxi[i]]]))
                        obs$obsI[[idxi[i]]] <-
                            c(obs$obsI[[idxi[i]]], q[idxi[i]] * sum(ESBsurv)^beta[idxi[i]] * errs$time$eI[[idxi[i]]][y] * errs$rep$eI[[idxi[i]]])
                        if(is.null(obs$timeI[[idxi[i]]])){
                            timeIi <- ny-nyI[idxi[i]]+1 + yoff
                        }else timeIi <- floor(utils::tail(obs$timeI[[idxi[i]]],1))
                        obs$timeI[[idxi[i]]] <-
                            c(obs$timeI[[idxi[i]]], timeIi + 1 + dat$surveyTimes[idxi[i]])
                        obs <- survey_comps(obs, idxi[i], NAAsurv)
                    }
                }
            }
        }


        ## Assessment
        if(any(year > assessYears)){
            yearsAfterAssessment <- year - max(assessYears[assessYears < year])
        }else{
            yearsAfterAssessment <- 1
        }
        if(year %in% assessYears && s %in% assessmentTiming){

            ## Advice
            {
                ## True stock status
                TSBtmp <- sum(NAAS * weighty)
                ESBtmp <- sum(NAAS * weighty * sely)
                bbmsy <- TSBtmp / refs$Bmsy[y]
                FMtmp <- as.numeric(t(FM))
                ## F of the last ns seasons before this one
                ffmsy <- sum(utils::tail(FMtmp[1:((y-1)*ns + s - 1)],ns)) / refs$Fmsy[y]
                ## TAC
                tacs <- est_tac(obs. = obs,
                                hcr.fun = hcr,
                                tacs. = tacs,
                                pars. = list("ffmsy" = ffmsy,
                                             "bbmsy" = bbmsy,
                                             "f" = FMtmp,
                                             "b" = TSBtmp,
                                             "fmsy" = refs$Fmsy[y],
                                             "bmsy" = refs$Bmsy[y],
                                             "blim" = if(is.null(refs$Blim)) NA_real_ else refs$Blim[y],
                                             "sel" = sely,
                                             "weight" = weightFy,
                                             "m" = MAA,
                                             "n" = NAAS,
                                             "bbmsySD" = bbmsySD,
                                             "bbmsyBias" = bbmsyBias,
                                             "ffmsySD" = ffmsySD,
                                             "ffmsyBias" = ffmsyBias,
                                             "fmsyBias" = fmsyBias,
                                             "tacSD" = tacSD,
                                             "ns" = ns
                                             ))


                if(hcrType == "tac"){
                    tmp <- tacs[nrow(tacs), "TAC1"]
                    TACs[y] <- as.numeric(as.character(tmp)) * errs$time$eImp[y] * errs$rep$eImp
                    TACreal <- rep(TACs[y] / ntac, ntac)
                }

            }

            ## CHECK: do not equally split tac among time steps! (only used for TACprev)

        }else{

            if(s %in% assessmentTiming && hcrType == "tac"){

                tmp <- tacs[nrow(tacs), paste0("TAC", yearsAfterAssessment+1)]
                TACs[y] <- as.numeric(as.character(tmp)) * errs$time$eImp[y] * errs$rep$eImp
                TACreal <- rep(TACs[y] / ntac, ntac)

            }
        }
        ## TODO: not tested for ns > 1 & assessmentIntYear > 1

        if(s %in% assessmentTiming){
            ## Find F given the advice
            acol <- if(year %in% assessYears) 1 else yearsAfterAssessment + 1
            if(hcrType == "f"){
                ## advice as annual fishing mortality, applied directly
                ## (with implementation error, as a TAC)
                FMtac <- as.numeric(tacs[nrow(tacs), paste0("F", acol)]) / ns *
                    errs$time$eImp[y] * errs$rep$eImp
            }else if(hcrType == "escapement"){
                ## advice as the total biomass to leave at the end of the
                ## advice period (implementation error on the target)
                Btar <- as.numeric(tacs[nrow(tacs), paste0("B", acol)]) *
                    errs$time$eImp[y] * errs$rep$eImp
                Fcap <- suppressWarnings(
                    as.numeric(tacs[nrow(tacs), paste0("F", acol)]))
                if(length(Fcap) == 0 || !is.finite(Fcap)) Fcap <- Inf
                FMtac <- min(set$maxF/ns, Fcap/ns,
                             get_f(Btar,
                                   NAA = NAAS, MAA = MAA,
                                   sel = sely, weight = weighty,
                                   weightF = weightFy,
                                   seasons = assessSeasons, ns = ns, y = y,
                                   h = hy, asmax = asmax, mat = maty * fecv,
                                   pzbm = pzbm, spawning = spawning,
                                   R0 = R0y, SR = dat$SR, bp = dat$bp,
                                   recBeta = betay, recAlpha = alphay,
                                   recGamma = dat$recGamma,
                                   eR = errs$time$eR[y] * errs$rep$eR,
                                   indage0 = indage0,
                                   lastFM = 0.01,
                                   upper = log(set$maxF/ns),
                                   what = "TSB", fseason = fseason[as2c]))
            }else{
                ## any other HCR

                ## CHECK: shouldn't this give a vector FM of length ns?
                ## what if F cannot be assumed to be constant throughout the year? seasonal fishing effort?
                ## but which pattern to use? from last year? or in sel?

                ## TODO: this does not consider assessmentInterval!! (e.g. if TAC corresponds to 2 years!)

                FMtac <- min(set$maxF/ns,
                             get_f(TACs[y],
                                   NAA = NAAS, MAA = MAA,
                                   sel = sely, weight = weighty,
                                   weightF = weightFy,
                                   seasons = assessSeasons, ns = ns, y = y,
                                   h = hy, asmax = asmax, mat = maty * fecv,
                                   pzbm = pzbm, spawning = spawning,
                                   R0 = R0y, SR = dat$SR, bp = dat$bp,
                                   recBeta = betay, recAlpha = alphay,
                                   recGamma = dat$recGamma,
                                   eR = errs$time$eR[y] * errs$rep$eR,
                                   indage0 = indage0,
                                   lastFM = 0.01, ## FM[y-1,s],  ## CHECK: had some issues with too high FM
                                   upper = log(set$maxF/ns),
                                   fseason = fseason[as2c]
                                   )
                             )
            }
            ## from this season on; earlier seasons were fished under the
            ## previous advice. In the seasonal pattern dat$Fseason (FMtac is
            ## the F of a season with relative F 1)
            FM[y,s:ns] <- FMtac * fseason[s:ns]
        }


        ## Population dynamics
        FAA <- FM[y,as2c] * sely
        ZAA <- MAA + FAA
        CAA[,s] <- baranov(FAA, MAA, NAAS)
        CW[y,s] <- sum(CAA[,s] * weightFy)
        if(hcrType %in% c("f", "escapement")){
            ## the realised catch is the TAC of a rule that sets F
            TACreal[indtac] <- CW[y,s]
            if(indtac == ntac) TACs[y] <- tacs$TAC1[nrow(tacs)] <- sum(TACreal)
        }
        ## TSB
        TSB[y,s] <- sum(NAAS * weighty)
        ## ESB
        ESB[y,s] <- sum(NAAS * weighty * sely)
        ## SSB
        SSB[y,s] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))

        ## index observations
        if(all(!is.na(dat$surveyTimes))){
            if(s %in% idxS){
                idxi <- which(idxS == s)
                for(i in 1:length(idxi)){
                    if(!dat$surveyBeforeAssessment[idxi[i]]){
                        ## survey observation: total catch in weight (spict)
                        ## time since the start of the season, in years; ZAA is per season
                        surveyTime <- dat$surveyTimes[idxi[i]] - seasonStart[idxS[idxi[i]]]
                        NAAsurv <- exp(log(if(isTRUE(set$surveyBeforeRec)) NAASstart else NAAS) - ZAA * surveyTime * ns)
                        ESBsurv <- NAAsurv * survey_weight(dat$selI[[idxi[i]]], sel[[selInd]], weighty, weightFy) * as.numeric(t(dat$selI[[idxi[i]]]))
                        obs$obsI[[idxi[i]]] <-
                            c(obs$obsI[[idxi[i]]], q[idxi[i]] * sum(ESBsurv)^beta[idxi[i]] * errs$time$eI[[idxi[i]]][y] * errs$rep$eI[[idxi[i]]])
                        if(is.null(obs$timeI[[idxi[i]]])){
                            timeIi <- ny-nyI[idxi[i]]+1 + yoff
                        }else timeIi <- floor(utils::tail(obs$timeI[[idxi[i]]],1))
                        obs$timeI[[idxi[i]]] <-
                            c(obs$timeI[[idxi[i]]], timeIi + 1 + dat$surveyTimes[idxi[i]])
                        obs <- survey_comps(obs, idxi[i], NAAsurv)
                    }
                }
            }
            for(i in 1:length(idxS)) attributes(obs$obsIA[[i]]) <-
                                         c(attributes(obs$obsIA[[i]]),
                                           list(time = dat$surveyTimes))
        }
        ## observing annual M
        obsMAAtmp <- obsMAAtmp + gtg_mean(MAA, asmax)[seq(s,asmax,ns)]


        ## Eponential decay
        NAAS <- NAAS * exp(-ZAA)
        if(s == ns && set$recordLast == 1){
            ## end of year biomasses
            TSBfinal[y] <- sum(NAAS * weighty)
            ESBfinal[y] <- sum(NAAS * weighty * sely)
            SSBfinal[y] <- sum(NAAS * weighty * maty * exp(-pzbm * ZAA))
        }
        ## Continuous ageing
        NAAS <- age_naas(NAAS, asmax, indage0)
    }

    ## catch & effort observations
    if(ns > 1){
        ## Catch
        if(nsC == 1){
            obs$obsC <- c(obs$obsC, sum(CW[y,]) *
                                    errs$time$eC[y] * errs$rep$eC)
            if(!is.null(obs$timeC))
                timeCi <- utils::tail(obs$timeC,1) else timeCi <- ny-nyC+1 + yoff
            obs$timeC <- c(obs$timeC, timeCi + 1)
            ## catch observations at age (SAM, SMS)
            obs$obsCA <- rbind(obs$obsCA, sum_at_age(apply(CAA, 1, sum), as2a) * errs$time$eCmvA[y,] * as.numeric(errs$rep$eCmvA))
            if(lenobs){
                obs$obsCL <- rbind(obs$obsCL, as.numeric(apply(CAA, 1, sum) %*% dat$plba) * errs$time$eCmvL[y,] * as.numeric(errs$rep$eCmvL))
            }
        }else if(nsC == ns){
            obs$obsC <- c(obs$obsC, CW[y,] *
                                    errs$time$eC[y] * errs$rep$eC)
            if(!is.null(obs$timeC))
                timeCi <- floor(utils::tail(obs$timeC,1)) else timeCi <- ny-nyC+1 + yoff
            obs$timeC <- c(obs$timeC, timeCi + 1 + seasonStart)
            ## catch observations at age (SAM, SMS): per season (noise of
            ## its own), the annual ones are their sum
            if(!is.null(obs$obsCAS)){
                caas <- season_at_age(CAA, as2a)
                tot <- 0
                for(s in seq_along(obs$obsCAS)){
                    cs <- caas[,s] * errs$time$eCmvAS[[s]][y,] * as.numeric(errs$rep$eCmvA)
                    obs$obsCAS[[s]] <- rbind(obs$obsCAS[[s]], cs)
                    tot <- tot + cs
                }
                obs$obsCA <- rbind(obs$obsCA, tot)
            }else{
                obs$obsCA <- rbind(obs$obsCA, sum_at_age(apply(CAA, 1, sum), as2a) *
                                              errs$time$eCmvA[y,] * as.numeric(errs$rep$eCmvA))
            }
            if(lenobs){
                obs$obsCL <- rbind(obs$obsCL, as.numeric(apply(CAA, 1, sum) %*% dat$plba) * errs$time$eCmvL[y,] * as.numeric(errs$rep$eCmvL))
            }
        }else{
            stop("Catch observation seasons and operating model seasons do not match. Not yet implemented!")
        }
        ## Effort
        if(is.numeric(nyE)){
            if(nsE == 1){
                obs$obsE <- c(obs$obsE, sum(FM[y,]) * qE * errs$time$eE[y] * errs$rep$eE)
                if(!is.null(obs$timeE)) timeEi <- utils::tail(obs$timeE,1) else timeEi <- ny-nyE+1 + yoff
                obs$timeE <- c(obs$timeE, timeEi + 1)
            }else if(nsE == ns){
                obs$obsE <- c(obs$obsE, FM[y,] * qE * errs$time$eE[y] * errs$rep$eE)
                if(!is.null(obs$timeE))
                    timeEi <- floor(utils::tail(obs$timeE,1)) else timeEi <- ny-nyE+1 + yoff
                obs$timeE <- c(obs$timeE, timeEi + 1 + seasonStart)
            }else{
                stop("Effort observation seasons and operating model seasons do not match. Not yet implemented!")
            }
        }
    }else{
        ## annual obs
        ## Catch
        if(nsC > 1) writeLines("Set dat$ns to > 1 for seasonal catches. Generating annual catches!")
        obs$obsC <- c(obs$obsC, sum(CW[y,]) *
                                errs$time$eC[y] * errs$rep$eC)
        if(!is.null(obs$timeC)) timeCi <- utils::tail(obs$timeC,1) else timeCi <- ny-nyC+1 + yoff
        obs$timeC <- c(obs$timeC, timeCi + 1)
        ## catch observations at age (SAM, SMS)
        obs$obsCA <- rbind(obs$obsCA, sum_at_age(CAA, as2a) * errs$time$eCmvA[y,] * as.numeric(errs$rep$eCmvA))
        if(lenobs){
            obs$obsCL <- rbind(obs$obsCL, as.numeric(as.vector(CAA) %*% dat$plba) * errs$time$eCmvL[y,] * as.numeric(errs$rep$eCmvL))
        }
        ## Effort
        if(is.numeric(nyE)){
            if(nsE > 1) writeLines("Set dat$ns to > 1 for seasonal effort data. Generating annual effort observations!")
            obs$obsE <- c(obs$obsE, sum(FM[y,]) * qE * errs$time$eE[y] * errs$rep$eE)
            if(!is.null(obs$timeE)) timeEi <- utils::tail(obs$timeE,1) else timeEi <- ny-nyE+1 + yoff
            obs$timeE <- c(obs$timeE, timeEi + 1)
        }
    }
    rownames(obs$obsCA)[nrow(obs$obsCA)] <- as.character(y + yoff)
    if(lenobs){
        rownames(obs$obsCL)[nrow(obs$obsCL)] <- as.character(y + yoff)
    }

    ## natural mortality
    obs$obsMAA <- rbind(obs$obsMAA, y = obsMAAtmp)
    rownames(obs$obsMAA)[nrow(obs$obsMAA)] = as.character(y + yoff)

    ## proportion mature
    obs$propMature <- rbind(obs$propMature,
                            matrix(mean_at_age(dat$mat, dat$as2a),
                                   1, amax, byrow = TRUE))
    rownames(obs$propMature)[nrow(obs$propMature)] = as.character(y + yoff)

    ## mean stock weight
    tmp <- sapply(year,
                  function(x) mean_at_age(last_col(weight), dat$as2a)) ## weight[,x]
    WAAs <- t(tmp)
    obs$WAAs <- rbind(obs$WAAs, matrix(WAAs, 1, amax, byrow = TRUE))
    rownames(obs$WAAs)[nrow(obs$WAAs)] = as.character(y + yoff)

    ## mean catch weight
    tmp <- sapply(year,
                  function(x) mean_at_age(last_col(weightF), dat$as2a)) ## weightF[,x]
    WAAc <- t(tmp)
    obs$WAAc <- rbind(obs$WAAc, matrix(WAAc, 1, amax, byrow = TRUE))
    rownames(obs$WAAc)[nrow(obs$WAAc)] = as.character(y + yoff)

    ## proportion females
    obs$propFemale <- rbind(obs$propFemale, matrix(0.0, 1, amax))
    rownames(obs$propFemale)[nrow(obs$propFemale)] <- as.character(y + yoff)

    ## landing fraction
    obs$landFrac = rbind(obs$landFrac, matrix(1.0, 1, amax))
    rownames(obs$landFrac)[nrow(obs$landFrac)] <- as.character(y + yoff)

    ## per season (with seasonal catches)
    if(!is.null(obs$obsCAS)){
        add <- function(l, x){
            x <- at_seasons(x, ns, dat$asmax, spawning)
            for(s in seq_along(l)){
                l[[s]] <- rbind(l[[s]], x[,s])
                rownames(l[[s]])[nrow(l[[s]])] <- as.character(y + yoff)
            }
            l
        }
        obs$obsMAAS <- add(obs$obsMAAS, MAA)
        obs$WAAsS <- add(obs$WAAsS, last_col(weight))
        obs$WAAcS <- add(obs$WAAcS, last_col(weightF))
        obs$propMatureS <- add(obs$propMatureS, dat$mat)
    }

    ## return
    out <- NULL
    out$lastNAA <- NAAS
    out$lastFAA <- FAA
    out$TSB <- TSB
    out$TSBfinal <- TSBfinal
    out$SSBfinal <- SSBfinal
    out$ESBfinal <- ESBfinal
    out$TACprev <- TACreal
    out$ESB <- ESB
    out$SSB <- SSB
    out$rec <- rec
    out$FM <- FM
    out$CW <- CW
    out$TACs <- TACs
    out$tacs <- tacs
    ## the catch compositions of the year: named by year, samples of n fish
    for(nm in c("obsCA", "obsCL"))
        if(!is.null(obs[[nm]])) rownames(obs[[nm]])[nrow(obs[[nm]])] <- as.character(y + yoff)
    for(s in seq_along(obs$obsCAS))
        rownames(obs$obsCAS[[s]])[nrow(obs$obsCAS[[s]])] <- as.character(y + yoff)
    obs <- sample_obs(obs, set, errs$time[["eS"]], year = y, yoff = yoff, what = c("CL", "CA"))
    out$errs <- errs
    out$obs <- obs
    out$tacs <- tacs
    out$refs <- refs
    return(out)
}
