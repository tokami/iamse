#' Check and complete the simulation settings
#'
#' @description `check_set()` completes the settings list `set` of the
#'   simulations with defaults: the noise of all processes and observations,
#'   the settings of the reference point estimation, the number of
#'   replicates and projection years and the timing of the advice. The
#'   harvest control rules to evaluate are added to `set$hcr` afterwards.
#'
#' @param set List of settings; `NULL` (default) gives all defaults. Settings
#'   that are already given are kept.
#'
#' @details Noise: `set$noise$time` holds the noise over time within a
#'   replicate and `set$noise$rep` the noise between replicates (drawn once
#'   per replicate). Each element is a vector `c(sd, rho, bias.cor)` of the
#'   log-normal noise of [gen_noise()] (default `c(0, 0, 0)`, no noise):
#'   `R` recruitment, `F` fishing mortality, `M` natural mortality, `H`
#'   steepness, `R0` unfished recruitment, `Alpha`, `Beta` the parameters of
#'   the stock-recruitment function, `Mat` maturity, `Sel` selectivity, `W`
#'   weight, `Imp` implementation of the advice, `C` catch observations, `I`
#'   index observations, `E` effort observations, and `CmvA`, `CmvL`,
#'   `ImvA`, `ImvL` the multivariate noise of the catch and index
#'   observations at age and length. `ImvA` and `CmvA` may also be a
#'   `list(sd, rho, bias.cor, cor)` with one `sd` per age (0 to `amax`) or a
#'   matrix of them, one row per year, and `cor` the correlation between the
#'   ages (e.g. 1 between the ages of an assessment's plus group); or a list
#'   with one such element (or vector) per survey (`ImvA`) or, for the
#'   catch at age per season, per season (`set$noise$time$CmvA`), see
#'   [noise_spec()].
#'
#' Where some of them apply: `F` only to the fishing mortality of the
#'   history ([init_pop()]). In the projection F follows from the advice, whose
#'   noise is `Imp`, and the reference points ([est_ref_levels()],
#'   [est_productivity()]) are those of a constant F. `Imp` multiplies the
#'   advice of every rule, whether it is a catch, a fishing mortality or an
#'   escapement biomass (see [hcr()]).
#'
#' Process noise on the numbers at age: `set$noise$time$N` is the process
#'   error on survival of SAM (`stockassessment`),
#'   \eqn{\log N_{a+1,y+1} = \log N_{a,y} - Z_{a,y} + \eta}. The numbers at
#'   the start of every year are multiplied by log-normal noise, one value
#'   per age (since birth) and year, independent between years; the plus
#'   group gets one value, and so do all growth-type groups of an age. The
#'   recruits are not affected, their noise is `R` (as in SAM, where they
#'   have a standard deviation of their own). `c(sd, rho, bias.cor)` has the
#'   same `sd` for all ages, and `rho` is the correlation between
#'   neighbouring ages (0 in SAM), not between years. Or, as for `ImvA`, a
#'   `list(sd, rho, bias.cor, cor)` with one `sd` per age (0 to `amax`), or a
#'   matrix years x ages. With `bias.cor = 0` the median of the noise is 1,
#'   so that it adds fish on average (a factor \eqn{\exp(sd^2/2)} per year);
#'   `bias.cor = 1` keeps the mean survival. The noise can also add fish to
#'   a cohort. It applies to the history, the projection and the stochastic
#'   reference points, but not to the equilibrium (or burn-in) the history
#'   starts from. Only over time: there is no `set$noise$rep$N`.
#'
#' Sampling of the compositions: by default the catch and survey
#'   observations at length and age (`obsCL`, `obsCA`, `obsIL`, `obsIA`) are
#'   the expected numbers with the log-normal noise above. `set$sampling`
#'   samples fish from them instead: a list with elements `CL`, `CA`, `IL`,
#'   `IA` (catch and survey at length and age), each `list(n, theta)` with
#'   `n` fish per year (per survey) and, optionally, `theta` the precision
#'   of a Dirichlet-multinomial sample (default `Inf`: multinomial; smaller
#'   values give overdispersed samples, an effective sample size of roughly
#'   \eqn{(n + n\theta)/(n + \theta)}). The observation is then the number
#'   of fish sampled per length class or age, e.g.
#'   `set$sampling <- list(CL = list(n = 200), IA = list(n = 100, theta = 20))`.
#'   All rules of a replicate see the same samples. `CA` also samples the
#'   seasonal catch at age (`obsCAS`), `n` fish per season. For the surveys
#'   (`IL`, `IA`) the element may also be a list with one specification per
#'   survey (`NULL`: not sampled).
#'
#' A trawl survey: `set$sampling$IL` with `type = "survey"` simulates the
#'   hauls of a survey from the expected numbers at length (see
#'   `sample_survey()`): `nhaul` hauls (50); a year effect of catchability
#'   with log-normal sd `sdYear` (0); a patchy density, log-normal between
#'   hauls with sd `sdHaul` (1), and a proportion `pPres` (1) of hauls
#'   within the distribution; size segregation, every haul tilting the
#'   length composition by a normal deviate of sd `sdSeg` (0) per `wseg`
#'   (20) cm around `Lseg` (the mean length); a gear selectivity at length,
#'   logistic with `L50`, `L95` (none) and a dome above `Ldome` (`Inf`) of
#'   width `wdome` (50); Poisson catches with the expected catch per haul
#'   `qh` (1) times the expected numbers; all fish of `Lall` cm and more
#'   measured, of the smaller ones at most `nsub` per haul (`Inf`), raised to
#'   the catch of the haul. `obsIL` is then the raised mean catch per haul at
#'   length divided by `qh` (an index on the scale of the expected numbers,
#'   set by `dat$q`) and `obsILn` the number of fish measured per length
#'   class. The log-normal noise `ImvL` comes on top: set it to 0. E.g.
#'   `set$sampling$IL <- list(list(type = "survey", nhaul = 350, pPres = 0.7,
#'   sdHaul = 1.2, sdYear = 0.25, Lall = 50, nsub = 75), NULL)`.
#'
#' Ageing error: `set$ageError` is the sd (years) of a normal error of the
#'   age readings, discretised to the ages (the youngest and oldest ages take
#'   the tails), or a matrix of the probabilities of the read ages (columns)
#'   given the true ages (rows), ages 0 to `dat$amax`. It applies to the age
#'   compositions (`obsCA`, `obsCAS`, `obsIA`) before they are sampled.
#'
#' Compositions at length: with the length-based processes (`dat$plba`),
#'   the catch and survey observations at length (`obsCL`, `obsIL`) are made
#'   by default (`set$lengthComps = TRUE`). They are the largest
#'   observations (one column per length class) and no rule of iamse uses
#'   them; `set$lengthComps <- FALSE` leaves them out (`NULL`), which makes
#'   [run_mse()] faster. Their noise is drawn anyway, so all other results
#'   stay the same.
#'
#' Simulation:
#' \describe{
#'   \item{nysim, nrep}{Number of projection years (35) and replicates (50).}
#'   \item{seed}{Seed of the simulations (`NA`: one is drawn by
#'     [run_mse()]).}
#'   \item{burnin}{Years simulated before the historical period under the
#'     conditions of the first year. `NA` (default): none if the stock starts
#'     at its exact equilibrium for the initial F (stock-recruitment functions
#'     with a closed-form equilibrium), 500 otherwise (hockey-stick, bent
#'     hyperbola, which start from the unfished stock).}
#'   \item{recordLast}{`0` (default) records the biomasses `TSBfinal`,
#'     `SSBfinal`, `ESBfinal` at the start of the year, `1` at its end.}
#'   \item{surveyBeforeRec}{Logical; whether the surveys take place before
#'     the recruitment of a season (`FALSE`).}
#'   \item{maxF}{Upper bound of the annual fishing mortality when solving
#'     for the F of a TAC (5).}
#' }
#'
#' Reference points, see [est_ref_levels()]:
#' \describe{
#'   \item{refN}{Number of stochastic replicates (1000).}
#'   \item{refYears}{Years simulated to equilibrium (300, at least 100).}
#'   \item{refYearsMSY}{Years at the end of these over which the yield is
#'     averaged (100, less than `refYears`).}
#'   \item{refMethod}{`"mean"` (default) or `"median"`, the average over
#'     years and replicates.}
#' }
#'
#' Timing of the advice:
#' \describe{
#'   \item{assessmentTiming}{Season in which the assessment takes place and
#'     the advice is given (default 1). The advice covers one year from that
#'     season: with `dat$ns = 4` and `assessmentTiming = 3`, seasons 3 and 4
#'     of the advice year and seasons 1 and 2 of the next. Until then the
#'     fishing mortality of the previous advice applies (in the first
#'     projection year, the seasonal pattern of the last historical year).
#'     Seasons are counted from the spawning season, see [check_dat()].}
#'   \item{assessmentInterval}{Years between assessments (default 1).}
#' }
#'
#' `assessmentIntYear`, `stab` and `spType` are set for backward
#' compatibility and currently not used.
#'
#' @return The completed settings list `set`.
#'
#' @seealso [check_dat()], [gen_noise()], [run_mse()]
#'
#' @examples
#' set <- check_set()
#' set$nysim <- 20
#' set$nrep <- 10
#' set$noise$time$R <- c(0.6, 0.3, 1)  ## sd, rho, bias correction
#'
#' @export
check_set <- function(set = NULL) {

    ## empty list
    if(is.null(set)) set <- list()

    ## noise vectors c(sd, rho, bias.cor), see gen_noise(); missing or
    ## malformed ones are no noise
    noise.slots <- c("R", "F", "M", "H", "R0", "Alpha", "Beta", "Mat", "Sel",
                     "W", "Imp", "C", "I", "CmvA", "CmvL", "ImvA", "ImvL", "E")
    if(is.null(set$noise)) set$noise <- list()
    for(type in c("time", "rep")){
        if(is.null(set$noise[[type]])) set$noise[[type]] <- list()
        ## N (process noise on the numbers at age): only over time
        if(type == "rep" && noise_active(set$noise$rep$N))
            stop("There is no noise between replicates on the numbers at age (set$noise$rep$N). Use set$noise$time$N, or set$noise$rep$M for natural mortality.")
        for(slot in c(noise.slots, if(type == "time") "N")){
            val <- set$noise[[type]][[slot]]
            ## ImvA, CmvA: also per age, per survey or season, see noise_spec()
            if(slot %in% c("ImvA", "CmvA", "N") && is.list(val)){
                if(slot == "N" && is.null(val$sd))
                    stop("set$noise$time$N has to be c(sd, rho, bias.cor) or list(sd, rho, bias.cor, cor).")
                el <- if(is.null(val$sd)) val else list(val)
                okel <- vapply(el, function(e)
                    (is.numeric(e) && length(e) == 3) ||
                    (is.list(e) && is.numeric(e$sd) && length(e$sd) >= 1 &&
                     (is.null(e$cor) || (is.matrix(e$cor) &&
                                         nrow(e$cor) == ncol(e$cor)))),
                    logical(1))
                if(!all(okel))
                    stop("set$noise$", type, "$", slot, ": each ",
                         if(slot == "ImvA") "survey's" else "season's",
                         " element has to be c(sd, rho, bias.cor) or list(sd, rho, bias.cor, cor) with one sd per age (or a matrix years x ages) and cor a square matrix.")
                if(slot == "CmvA" && type == "rep" && is.null(val$sd))
                    stop("set$noise$rep$CmvA cannot have one element per season.")
                next
            }
            if(is.null(val)){
                set$noise[[type]][[slot]] <- c(0, 0, 0)
            }else if(length(val) != 3 || !is.numeric(val)){
                writeLines(paste0("'set$noise$", type, "$", slot,
                                  "' needs to be a vector with 3 values corresponding to: sd, rho, bias.cor (see gen_noise). Setting to c(0,0,0)!"))
                set$noise[[type]][[slot]] <- c(0, 0, 0)
            }
        }
    }

    ## maximum F for baranov solution for F given TAC
    if(is.null(set$maxF)) set$maxF <- 5

    ## for estimation of ref levels
    if(is.null(set$refN)) set$refN <- 1e3
    if(is.null(set$refYears)){
        set$refYears <- 300
    }else if(set$refYears < 100){
        writeLines("set$refYears has to be at least 100 years, as the median surplus production over the last 50 years are used for reference estimation. Setting to 100.")
        set$refYears <- 100
    }
    if(is.null(set$refYearsMSY)){
        set$refYearsMSY <- 100
    }else if(set$refYearsMSY >= set$refYears){
        writeLines("set$refYearsMSY cannot be longer than 'set$refYears'. Setting to half of 'set$refYears'.")
        set$refYearsMSY <- floor(set$refYears / 2)
    }
    if(is.null(set$refMethod)){
        set$refMethod <- "mean"
    }else if(length(set$refMethod) != 1 ||
             !set$refMethod %in% c("mean", "median")){
        writeLines("'set$refMethod' has to be mean or median. Setting to 'mean'.")
        set$refMethod <- "mean"
    }

    ## number of years available to assessment method
    if(is.null(set$nysim)) set$nysim <- 35
    if(is.null(set$nrep)) set$nrep <- 50

    ## Assessment
    if(is.null(set$assessmentTiming)) set$assessmentTiming <- 1
    if(is.null(set$assessmentInterval)) set$assessmentInterval <- 1
    if(is.null(set$assessmentIntYear)) set$assessmentIntYear <- 0

    ## HCR
    if(is.null(set$hcr)) set$hcr <- NULL ## c(def_hcr_ref(),def_hcr_ref(consF = "fmsy"))
    ## define constant catch rule
    ## def_hcr_conscat()
    if(is.null(set$stab)) set$stab <- FALSE

    ## burn in period
    if(is.null(set$burnin)) set$burnin <- NA

    ## seed
    if(is.null(set$seed)) set$seed <- NA

    ## SP type used for estimation of reference levels (and porduction curve)
    ## SP based on TSB (spType == 0) or on ESB (spType == 1)
    if(is.null(set$spType)) set$spType <- 0

    ## Record states at end of year or beginning?
    if(is.null(set$recordLast)) set$recordLast <- 0

    if(is.null(set$surveyBeforeRec)) set$surveyBeforeRec <- FALSE
    if(is.null(set$lengthComps)) set$lengthComps <- TRUE

    ## sampling of the compositions (validated here, see sample_spec())
    if(!is.null(set$sampling)){
        if(!is.list(set$sampling) ||
           !all(names(set$sampling) %in% c("CL", "CA", "IL", "IA")))
            stop("set$sampling has to be a list with elements CL, CA, IL and/or IA.")
        for(w in names(set$sampling)) sample_spec(set, w)
    }
    ## ageing error of the age compositions
    if(!is.null(set$ageError)) check_age_error(set$ageError)


    ## return
    return(set)
}
