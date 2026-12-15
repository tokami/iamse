## The advice table (est_tac(), get_tacs()), the reference rules and the
## empirical rules. Assessment-based rules: hcrs_spict.R, hcrs_sam.R.

#' Apply a harvest control rule to the observations
#'
#' @description `est_tac()` calls the harvest control rule `hcr.fun` with
#'   the observations of the stock, its earlier advice and the parameters
#'   that [advance_pop()] makes available to the rule. It is the place where
#'   the operating model asks a rule for its advice.
#'
#' @param obs. Observations available to the assessment (catches, indices,
#'   their timing, observations at age), as built by [init_pop()] and
#'   [advance_pop()].
#' @param hcr.fun The harvest control rule, see [hcr()].
#' @param tacs. Data frame of the earlier advice of the rule, see
#'   [get_tacs()]; `NULL` (default) in the first assessment.
#' @param pars. List of quantities of the operating model available to the
#'   rule: the true stock status (`bbmsy`, `ffmsy`, `b`, `f`), the reference
#'   points of the year (`fmsy`, `bmsy`, `blim`), selectivity, catch weight,
#'   natural mortality and numbers at age (`sel`, `weight`, `m`, `n`), the
#'   errors of a pseudo assessment (`bbmsySD`, `bbmsyBias`, `ffmsySD`,
#'   `ffmsyBias`, `fmsyBias`, `tacSD`, from `set`) and the number of seasons
#'   (`ns`). Default `NULL`.
#'
#' @return The advice table `tacs.` with one row added, see [get_tacs()].
#'
#' @export
est_tac <- function(obs., hcr.fun, tacs.=NULL, pars.=NULL) {

    hcr.fun(obs., tacs., pars.)

}


#' Add a piece of advice to the advice table of an HCR
#'
#' Every harvest control rule returns its advice by adding a row to the data
#' frame of its earlier advice. `get_tacs()` creates that row, with all columns
#' the operating model and the summary functions expect, and appends it. Use it
#' at the end of a custom HCR; see the article [Harvest control rules](https://tokami.github.io/iamse/articles/hcrs.html).
#'
#' @param tacs. The advice table passed to the HCR (`tacs`), `NULL` in the
#'   first advice year.
#' @param id. Identifier of the HCR, recorded in the column `id`. A rule that
#'   falls back to another rule records the other rule's identifier.
#' @param TAC. The advice of a rule of `type = "tac"` (see [hcr()]): one
#'   TAC per year of the management period, stored in the columns `TAC1`,
#'   `TAC2`, ...
#' @param F. The advice of a rule of `type = "f"`: one annual fishing
#'   mortality per year of the management period, stored in the columns
#'   `F1`, `F2`, ... The `TAC*` columns are then `NA`; the operating model
#'   records the realised catch in `TAC1`. For a rule of `type =
#'   "escapement"`, an optional upper limit of the annual fishing mortality.
#' @param B. The advice of a rule of `type = "escapement"`: one total biomass
#'   to leave at the end of the advice period per year of the management
#'   period, stored in the columns `B1`, `B2`, ... The operating model records
#'   the realised catch in `TAC1`.
#' @param obs. The observations passed to the HCR (`obs`); used to create one
#'   pair of columns for the estimated observation error of every survey.
#'
#' @return `tacs.` with one row added. Columns other than `TAC*` and `id`
#'   (e.g. `conv`, `hitSC`, estimates of an assessment) are `NA` or `FALSE`
#'   and can be filled in by the HCR afterwards.
#'
#' @examples
#' ## a rule that always advises the same catch
#' constTAC <- function(obs, tacs = NULL, pars = NULL)
#'     get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 1000, obs. = obs)
#' attr(constTAC, "id") <- "constTAC"
#' tacs <- constTAC(list(obsI = list(1:5)))
#' tacs <- constTAC(list(obsI = list(1:6)), tacs)
#' tacs[, c("TAC1", "id", "conv")]
#'
#' @export
get_tacs <- function(tacs.=NULL, id.="", TAC.=NA, obs.=NULL, F.=NULL, B.=NULL) {

    if(!is.null(obs.) && is.list(obs.$obsI) && length(obs.$obsI) != 0)
        nis <- length(obs.$obsI) else nis <- 1
    nadv <- max(length(F.), length(B.))
    if(nadv > 0 && length(TAC.) == 1 && is.na(TAC.))
        TAC. <- rep(NA_real_, nadv)
    names(TAC.) <- paste0("TAC", seq_len(length(TAC.)))
    Fs <- if(is.null(F.)) NULL else
              stats::setNames(as.list(as.numeric(F.)), paste0("F", seq_along(F.)))
    Bs <- if(is.null(B.)) NULL else
              stats::setNames(as.list(as.numeric(B.)), paste0("B", seq_along(B.)))
    ## the row as a list: data.frame() and rbind() were most of the time of
    ## an empirical rule
    sdi <- rep(list(NA), 2 * nis)
    names(sdi) <- paste0(rep(c("sdi.est","sdi.sd"),nis),rep(1:nis,each=2))
    na_cols <- function(nm) stats::setNames(rep(list(NA), length(nm)), nm)
    tactmp <- c(as.list(TAC.), Fs, Bs,
                list(id = id., hitSC = NA, red = NA, barID = FALSE, sd = NA,
                     conv = FALSE),            ## model convergence
                ## spict estimates (point estimate + sd)
                na_cols(c("fmfmsy.est","fmfmsy.sd","bpbmsy.est","bpbmsy.sd",
                          "cp.est","cp.sd","fmsy.est","fmsy.sd",
                          "bmsy.est","bmsy.sd","sdb.est","sdb.sd")),
                sdi,
                na_cols(c("sdf.est","sdf.sd","sdc.est","sdc.sd",
                          "bmbmsy.est","bmbmsy.sd","n.est","n.sd","K.est","K.sd",
                          "m.est","m.sd","indBref","bmID","assessInt",
                          "medbpbref","bpbref","rwF")))
    attr(tactmp, "row.names") <- 1L
    class(tactmp) <- "data.frame"
    if(is.null(tacs.)){
        tacs. <- tactmp
    }else{
        tacs. <- rbind_tacs(tacs., tactmp)
    }
    return(tacs.)
}

## append a row to the advice table: columnwise if the columns agree (much
## faster than rbind.data.frame), otherwise rbind() (columns added by a rule)
rbind_tacs <- function(a, b){
    if(!is.data.frame(a) || !identical(names(a), names(b)) ||
       any(vapply(a, function(x) is.factor(x) || !is.atomic(x), logical(1))))
        return(rbind(a, b))
    out <- Map(c, a, b)
    attr(out, "row.names") <- .set_row_names(nrow(a) + 1L)
    class(out) <- "data.frame"
    out
}


#' Define a reference harvest control rule
#'
#' @description Reference rules fish at a fixed fishing mortality, using the
#'   true state of the operating model. They show what could be achieved with
#'   perfect knowledge and serve as benchmarks for other rules. They are rules
#'   of `type = "f"` (see [hcr()]): the operating model applies their fishing
#'   mortality directly and records the realised catch as their TAC.
#'
#' @param consF `0` (default) for no fishing (identifier `"noF"`), `"fmsy"`
#'   for fishing at the operating model's \eqn{F_{MSY}} (`"refFmsy"`), or a
#'   positive number for a constant annual fishing mortality
#'   (`"consF_<value>"`).
#' @param fracFmsy If given, fish at this fraction of \eqn{F_{MSY}}
#'   (`"refFmsy_<value>"`); `consF` is then ignored.
#' @param id Identifier of the rule; by default derived from `consF` and
#'   `fracFmsy` as above. The metric `relcatch` of [est_metrics()] is
#'   relative to the rule `"refFmsy"` by default.
#' @param set. Settings list as returned by [check_set()]; its
#'   `assessmentInterval` gives the number of years covered by one advice.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_ref(consF = "fmsy",
#'   set. = set))`.
#'
#' @export
def_hcr_ref <- function(consF = 0,
                        fracFmsy = NULL,
                        id = NULL,
                        set. = check_set(),
                        env = NULL
                        ){

    nint <- set.$assessmentInterval
    if(is.null(nint)) nint <- 1

    if(!is.null(fracFmsy)){
        if(!is.numeric(fracFmsy) || length(fracFmsy) != 1 || fracFmsy < 0)
            stop("'fracFmsy' has to be a single non-negative number.")
        id0 <- paste0("refFmsy_", as.character(fracFmsy))
        frac <- fracFmsy
        ftarget <- function(pars) frac * pars$fmsy
    }else if(is.character(consF)){
        if(length(consF) != 1 || !tolower(consF) %in% c("fmsy", "reffmsy"))
            stop("'consF' has to be either the absolute F (numeric) or 'fmsy'.")
        id0 <- "refFmsy"
        ftarget <- function(pars) pars$fmsy
    }else if(is.numeric(consF) && length(consF) == 1 && consF >= 0){
        id0 <- if(consF == 0) "noF" else paste0("consF_", consF)
        fcons <- consF
        ftarget <- function(pars) fcons
    }else{
        stop("'consF' has to be either the absolute F (numeric) or 'fmsy'.")
    }
    if(is.null(id)) id <- id0

    fun <- function(obs, tacs = NULL, pars = NULL){
        get_tacs(tacs. = tacs, id. = id, F. = rep(ftarget(pars), nint),
                obs. = obs)
    }
    new_hcr(fun, id = id, type = "f", env = env)
}


#' Define an escapement harvest control rule
#'
#' @description An escapement rule leaves a target biomass in the water and
#'   catches the rest: every advice year, the operating model fishes at the
#'   fishing mortality that leaves the target total biomass at the end of the
#'   advice period, and does not fish if the stock is below the target.
#'   Escapement strategies are common for short-lived stocks, whose
#'   recruitment depends on the spawners left behind. The target is set on
#'   the true biomass of the operating model, as for [def_hcr_ref()], so the
#'   rule shows what an escapement strategy could achieve with perfect
#'   knowledge.
#'
#'   The rule is of `type = "escapement"` (see [hcr()]); the realised catch is
#'   recorded as its TAC.
#'
#' @param target The biomass to leave: `"blim"` (default) or `"bmsy"` for the
#'   operating model's \eqn{B_{lim}} (`dat$ref$Blim`, which has to be set)
#'   or \eqn{B_{MSY}} (total biomass), or a positive number for an absolute
#'   biomass.
#' @param frac Multiplier of the target, e.g. `frac = 1.5` with
#'   `target = "blim"` leaves \eqn{1.5 B_{lim}}.
#' @param Fcap Optional upper limit of the annual fishing mortality: `NULL`
#'   (default, only `set$maxF`), `"fmsy"` for the operating model's
#'   \eqn{F_{MSY}}, or a positive number.
#' @param id Identifier of the rule; by default `"escape_<target>"`, with
#'   the fraction and the cap if given (e.g. `"escape_1.5blim_capFmsy"`).
#' @param set. Settings list as returned by [check_set()]; its
#'   `assessmentInterval` gives the number of years covered by one advice.
#'
#' @return The HCR, see [hcr()].
#'
#' @examples
#' set <- check_set()
#' ## leave Bmsy, but fish at most at Fmsy
#' esc <- def_hcr_escape(target = "bmsy", Fcap = "fmsy", set. = set)
#' esc
#'
#' @export
def_hcr_escape <- function(target = "blim", frac = 1, Fcap = NULL,
                           id = NULL, set. = check_set()){
    nint <- set.$assessmentInterval
    if(is.null(nint)) nint <- 1
    if(!is.numeric(frac) || length(frac) != 1 || !is.finite(frac) || frac <= 0)
        stop("'frac' has to be a single positive number.")
    if(is.character(target)){
        target <- tolower(target)
        if(length(target) != 1 || !target %in% c("blim", "bmsy"))
            stop("'target' has to be \"blim\", \"bmsy\" or a positive number.")
        tlab <- target
        tget <- if(target == "blim") function(pars){
            if(is.null(pars$blim) || !is.finite(pars$blim))
                stop("The escapement rule needs Blim: set dat$ref$Blim, e.g. ",
                     "dat$ref$Blim <- 0.5 * dat$ref$Bmsy.", call. = FALSE)
            pars$blim
        } else function(pars) pars$bmsy
    }else if(is.numeric(target) && length(target) == 1 && is.finite(target) &&
             target > 0){
        tlab <- format(target)
        tval <- target
        tget <- function(pars) tval
    }else stop("'target' has to be \"blim\", \"bmsy\" or a positive number.")
    if(is.null(Fcap)){
        clab <- ""
        cget <- function(pars) NA_real_
    }else if(is.character(Fcap) && length(Fcap) == 1 && tolower(Fcap) == "fmsy"){
        clab <- "_capFmsy"
        cget <- function(pars) pars$fmsy
    }else if(is.numeric(Fcap) && length(Fcap) == 1 && is.finite(Fcap) && Fcap >= 0){
        clab <- paste0("_capF", format(Fcap))
        cval <- Fcap
        cget <- function(pars) cval
    }else stop("'Fcap' has to be NULL, \"fmsy\" or a non-negative number.")
    if(is.null(id))
        id <- paste0("escape_", if(frac != 1) format(frac) else "", tlab, clab)
    fr <- frac

    fun <- function(obs, tacs = NULL, pars = NULL){
        get_tacs(tacs. = tacs, id. = id, obs. = obs,
                B. = rep(fr * tget(pars), nint),
                F. = rep(cget(pars), nint))
    }
    new_hcr(fun, id = id, type = "escapement")
}


#' Define a constant-catch harvest control rule
#'
#' `def_hcr_conscat()` defines a simple harvest control rule (HCR) that
#' recommends a constant catch (TAC) over time. The baseline TAC can be
#' supplied directly via `constantC` or estimated from recent catches, and
#' optional reduction rules can be used to step down the TAC when performance
#' is poor (e.g. low biomass or repeated assessment failure).
#'
#' The rule is also the default fallback of the assessment-based rules (see
#' `nonconvHCR` of [def_hcr_spict_ices()]).
#'
#' @param id Character string giving the identifier for this HCR (for example
#'   `"conscat"`). This label is used when selecting HCRs in `set$hcr` and in
#'   summaries and plots.
#' @param constantC Optional numeric giving the constant catch level (e.g. in
#'   tonnes). If `NULL` (default), the constant catch is derived internally
#'   from recent catches, typically using the last `clyears` years.
#' @param clyears Integer specifying the number of historical years used to
#'   calculate the baseline catch level when `constantC` is `NULL`.
#' @param red Optional numeric reduction factor applied to the constant catch
#'   (e.g. `0.8` corresponds to a 20% reduction). If `NA` (default), no
#'   automatic reduction is applied and the TAC remains constant.
#' @param redyears Integer giving the number of years over which the reduction
#'   criteria are evaluated. The exact interpretation depends on the internal
#'   implementation (e.g. how many years of poor performance trigger a
#'   reduction).
#' @param redAlways Logical; if `TRUE`, the reduction rule is evaluated in all
#'   years where the criteria are met. If `FALSE`, the reduction may be applied
#'   only once or under more restrictive conditions, depending on the internal
#'   implementation.
#' @param assessmentInterval Positive integer giving the interval (in years)
#'   between assessments and TAC updates. The default `1` corresponds to an
#'   annual advice cycle.
#' @param ffmsySD Non-negative numeric giving the standard deviation of the
#'   (log) assessment error in \eqn{F/F_{MSY}} used when simulating the assessed
#'   status for this HCR.
#' @param bbtriggerSD Non-negative numeric giving the standard deviation of the
#'   (log) assessment error in biomass-related indicators (e.g. \eqn{B/B_{trigger}})
#'   used for this HCR.
#' @param rightRef Integer index specifying which reference-point set should be
#'   used when evaluating this HCR (e.g. an index into `dat$ref`).
#' @param set. An `iamse` settings list as returned by [check_set()]. This
#'   object is updated to include the newly defined HCR.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_conscat(set. = set))`.
#'
#' @export
def_hcr_conscat <- function(id = "conscat",
                            constantC = NULL,
                            clyears = 1,
                            red = NA,
                            redyears = 2,
                            redAlways = FALSE,
                            assessmentInterval = 1,
                            ffmsySD = 0,
                            bbtriggerSD = 0,
                            rightRef = 1,
                            set. = check_set(),
                            env = NULL
                            ){


    if(is.null(constantC)) constantC = NA


    assessInt0 <- set.$assessmentInterval
    fun <- function(obs, tacs = NULL, pars=NULL){
        red <- red
        redyears <- redyears
        assessInt <- assessInt0

        ffmsy <- rnorm(1, pars$ffmsy, ffmsySD)
        ffmsy[ffmsy < 0] <- 0
        bbtrigger <- rnorm(1, pars$bbmsy*2, bbtriggerSD)
        bbtrigger[bbtrigger < 0] <- 0

        obs <- clean_obs(obs)
        if(is.null(tacs)){
            indBref <- obs$indBref
        }else{
            ## as a fallback (nonconvHCR), tacs come from another rule and indBref can be missing
            indBref <- suppressWarnings(as.numeric(as.character(unlist(strsplit(as.character(tacs$indBref[nrow(tacs)]), "-")))))
        }
        indBref2 <- paste(indBref, collapse="-")


        tac <- constantC
        if(!is.numeric(tac)){
            ## mean catch rate (catch per year) of the complete years
            annualcatch <- annual_full(obs$timeC, obs$obsC / obs$dtc)
            tac <- mean(tail(annualcatch, clyears))
            ## accounted for by rep(tac, assessInt) below
            ## ## Account for non-annual assessments
        }

        ## PA buffer (e.g. 0.2 reduction of TAC) if B < Btrigger proxy or F > Fmsy
        if(is.numeric(red)){
            if(is.null(tacs)){
                if(redAlways){
                    barID <- TRUE
                }else{
                    if(ffmsy > 1 || bbtrigger < 1){
                        barID <- TRUE
                    }else barID <- FALSE
                    right <- ifelse(runif(1) <= rightRef, barID, !barID)
                }
            }else if(any(as.logical(tail(tacs$barID,ceiling(redyears/assessInt-1))),na.rm=TRUE)){
                ## do not apply if applied during last x years (redyears)
                barID <- FALSE
            }else{
                if(redAlways){
                    barID <- TRUE
                }else{
                    if(ffmsy > 1 || bbtrigger < 1){
                        barID <- TRUE
                    }else barID <- FALSE
                    right <- ifelse(runif(1) <= rightRef, barID, !barID)
                }
            }
        }else barID <- FALSE
        ## apply reduction
        if(barID){
            tac <- tac * (1-red)
        }

        tac <- rep(tac, assessInt0)
        tacs <- get_tacs(tacs.=tacs, id. = id, TAC. = tac, obs.=obs)
        tacs$hitSC[nrow(tacs)] <- NA
        tacs$barID[nrow(tacs)] <- barID
        tacs$red[nrow(tacs)] <- red
        tacs$indBref[nrow(tacs)] <- indBref2
        tacs$assessInt[nrow(tacs)] <- assessInt
        return(tacs)
    }

    new_hcr(fun, id = id, type = "tac", env = env)
}


#' Define an index-based harvest control rule
#'
#' `def_hcr_index()` defines an empirical "x over y" harvest control rule: the
#' advice is a reference catch multiplied by the ratio of the mean of the last
#' `x` index values to the mean of the `y` values before those,
#' \deqn{\text{TAC} = C_\text{ref} \, \bar I_{\text{last } x} /
#'   \bar I_{\text{previous } y},}
#' optionally limited by a stability clause and reduced by a precautionary
#' buffer. With several surveys, the ratio is computed per survey and averaged.
#'
#' The function returns the HCR (see [hcr()]). Like every HCR, it has the
#' signature `function(obs, tacs = NULL, pars = NULL)`: `obs` holds the
#' observations, `tacs` the previous advice of the rule, and `pars` the true
#' state of the operating model, used here only for the precautionary buffer.
#'
#' @param id Character string identifying the HCR. Used as the name of the
#'   created function, in `set$hcr`, and in summaries and plots.
#' @param x Number of most recent index values in the numerator. Default 2.
#' @param y Number of index values before those in the denominator. Default 3.
#' @param stab Logical; if `TRUE` (default), limit the advice to between
#'   `lower` and `upper` times the reference catch. Whether a bound was hit is
#'   recorded in the column `hitSC` of `tacs` (1 lower, 2 upper, 0 none).
#' @param lower,upper Bounds of the stability clause, relative to the
#'   reference catch. Defaults 0.8 and 1.2 (at most 20% change).
#' @param clType Reference catch: `"TAC"` (default) uses the previous advice of
#'   the rule, and in the first year the mean of the last three observed
#'   catches; `"observed"` uses the mean of the last `clyears` observed
#'   catches.
#' @param clyears Number of observed catches averaged for `clType =
#'   "observed"`. Default 1.
#' @param red Precautionary buffer: the advice is multiplied by `1 - red`
#'   when the perceived fishing mortality is above \eqn{F_{MSY}} or the
#'   perceived biomass below \eqn{B_{MSY}/2}. `NA` (default) switches it off.
#'   The perceived status is the true status of the operating model plus
#'   normal errors with standard deviations `ffmsySD` and `bbtriggerSD`.
#' @param redyears The buffer is not applied again within `redyears` years of
#'   its last application. Default 3.
#' @param redAlways Logical; if `TRUE`, apply the buffer whenever `redyears`
#'   allows it, regardless of the stock status. Default `FALSE`.
#' @param ffmsySD,bbtriggerSD Standard deviations of the errors of the
#'   perceived \eqn{F/F_{MSY}} and \eqn{B/B_{MSY}} used by the buffer.
#'   Default 0.
#' @param rightRef Probability that the buffer decision based on the
#'   perceived status is kept; with probability `1 - rightRef` it is reversed.
#'   Default 1.
#' @param assessmentInterval Years covered by one piece of advice. Default 1;
#'   other values are not supported by the rule yet.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#'
#' @return The HCR, see [hcr()], e.g.
#'   `set$hcr <- list(def_hcr_index(id = "r23"), def_hcr_index(id = "r12",
#'   x = 1, y = 2))`.
#'
#' @seealso The article [Harvest control rules](https://tokami.github.io/iamse/articles/hcrs.html)
#'
#' @examples
#' \dontrun{
#'   ## 2 over 3 rule with a 20% stability clause
#'   set$hcr <- list(def_hcr_index(id = "r23"),
#'                ## 1 over 2 rule without stability clause
#'                def_hcr_index(id = "r12", x = 1, y = 2, stab = FALSE))
#' }
#'
#' @export
def_hcr_index <- function(id = "r23",
                          x = 2,
                          y = 3,
                          stab = TRUE,
                          lower = 0.8,
                          upper = 1.2,
                          clType = "TAC",
                          clyears = 1,
                          red = NA,
                          redyears = 3,
                          redAlways = FALSE,
                          ffmsySD = 0,
                          bbtriggerSD = 0,
                          rightRef=1,
                          assessmentInterval = 1,
                          env = NULL
                          ){

    if(assessmentInterval != 1)
        stop("def_hcr_index() supports only assessmentInterval = 1: it returns ",
             "one TAC per advice.", call. = FALSE)


    fun <- function(obs, tacs = NULL, pars = NULL){
        x <- x
        y <- y
        stab <- stab
        lower <- lower
        upper <- upper
        clyears <- clyears
        clType <- clType
        red <- red
        redyears <- redyears
        assessInt <- assessmentInterval

        ffmsy <- rnorm(1, pars$ffmsy, ffmsySD)
        ffmsy[ffmsy < 0] <- 0
        bbtrigger <- rnorm(1, pars$bbmsy*2, bbtriggerSD)
        bbtrigger[bbtrigger < 0] <- 0

        obs <- clean_obs(obs)
        if(is.null(tacs)){
            indBref <- obs$indBref
        }else{
            indBref <- as.numeric(as.character(unlist(strsplit(as.character(tacs$indBref[nrow(tacs)]), "-"))))
        }
        indBref2 <- paste(indBref, collapse="-")
        ## benchmark (only benchmark in spict)
        bmID <- FALSE
        inds <- obs$obsI
        if(!is.list(inds)) inds <- list(inds)
        ## ratio of the last x to the preceding y values, per index; with
        ## several indices the mean ratio. Indices can differ in length (a
        ## survey after the assessment has one value less) and in
        ## catchability, so they are not combined value by value.
        rs <- sapply(inds, function(ind){
            ninds <- length(ind)
            inum <- ind[(ninds-(x-1)):ninds]
            iden <- ind[(ninds-(x+y-1)):(ninds-x)]
            mean(inum, na.rm = TRUE)/mean(iden, na.rm = TRUE)
        })
        r <- r0 <- mean(rs)
        ## account for seasonal and annual catches
        if(clType == "observed"){
            cl <- mean(tail(obs$obsC, clyears))
            ## Account for non-annual assessments
            cl <- cl * assessInt
        }else if(clType == "TAC"){
            if(is.null(tacs)){
                cl <- mean(tail(obs$obsC, 3))
                ## Account for non-annual assessments
                cl <- cl * assessInt
            }else{
                cl <- tacs[nrow(tacs),paste0("TAC",assessInt)]
            }
        }
        tac <- cl * r * 1 * 1 ## Clast * r * f * b
        ## uncertainty cap
        if(stab){
            cllo <- cl * lower
            clup <- cl * upper
            hitSC <- 0; if(any(tac < cllo)) hitSC <- 1
            if(any(tac > clup)) hitSC <- 2
            tac[tac < cllo] <- cllo
            tac[tac > clup] <- clup
        }else hitSC <- 0
        ## PA buffer (e.g. 0.2 reduction of TAC) if B < Btrigger proxy or F > Fmsy
        if(is.numeric(red)){
            if(is.null(tacs)){
                if(redAlways){
                    barID <- TRUE
                }else{
                    if(ffmsy > 1 || bbtrigger < 1){
                        barID <- TRUE
                    }else barID <- FALSE
                    barID <- ifelse(runif(1) <= rightRef, barID, !barID)
                }
            }else if(any(as.logical(tail(tacs$barID,ceiling(redyears/assessInt-1))),na.rm=TRUE)){
                ## do not apply if applied during last x years (redyears)
                barID <- FALSE
            }else{
                if(redAlways){
                    barID <- TRUE
                }else{
                    if(ffmsy > 1 || bbtrigger < 1){
                        barID <- TRUE
                    }else barID <- FALSE
                    barID <- ifelse(runif(1) <= rightRef, barID, !barID)
                }
            }
        }else barID <- FALSE
        ## apply reduction
        if(barID){
            tac <- tac * (1-red)
        }
        tacs <- get_tacs(tacs.=tacs, id. = id, TAC. = tac, obs. = obs)
        tacs$hitSC[nrow(tacs)] <- hitSC
        tacs$barID[nrow(tacs)] <- barID
        tacs$red[nrow(tacs)] <- red
        tacs$fmfmsy.est[nrow(tacs)] <- ffmsy
        tacs$bpbmsy.est[nrow(tacs)] <- bbtrigger
        tacs$fmfmsy.sd[nrow(tacs)] <- ffmsySD
        tacs$bpbmsy.sd[nrow(tacs)] <- bbtriggerSD
        tacs$n.est[nrow(tacs)] <- r0
        tacs$indBref[nrow(tacs)] <- indBref2
        tacs$bmID[nrow(tacs)] <- bmID
        tacs$assessInt[nrow(tacs)] <- assessInt
        return(tacs)
    }

    new_hcr(fun, id = id, type = "tac", env = env)
}


#' Define a harvest control rule with a pseudo assessment
#'
#' @description `def_hcr_pseudo()` defines an MSY rule that skips the
#'   assessment: it takes the true stock status of the operating model
#'   (\eqn{B/B_{MSY}}, \eqn{F/F_{MSY}}, \eqn{F_{MSY}}) and adds log-normal
#'   errors and biases given in the settings (`set$bbmsySD`, `set$bbmsyBias`,
#'   `set$ffmsySD`, `set$ffmsyBias`, `set$fmsyBias`, `set$tacSD`; default 0).
#'   The target F is \eqn{F_{MSY}}, reduced by a hockey stick in
#'   \eqn{B/B_{MSY}} below `breakpointB`, and the TAC is the catch at that
#'   F of the current stock. With the fractiles below 0.5 the rule is
#'   precautionary with respect to the errors.
#'
#' @param id Name/ID of HCR. Default: "pseudo-msy"
#' @param fractiles List of the fractiles of the error distributions used
#'   for the `catch`, `ffmsy`, `bbmsy`, `bmsy` and `fmsy`; missing ones are
#'   0.5 (the median). Default all 0.5.
#' @param breakpointB Breakpoint(s) of the hockey stick in units of
#'   \eqn{B_{MSY}}: one value is \eqn{B_{trigger}} (with \eqn{B_{lim} = 0}),
#'   two values are \eqn{B_{lim}} and \eqn{B_{trigger}}; equal values give
#'   a knife edge (F = 0 below). Default `0` (no reduction).
#' @param clType Reference catch of the uncertainty cap: `"TAC"` (default)
#'   the last TAC, `"observed"` the mean observed catch of the last
#'   `clyears` years.
#' @param clyears Number of years of the observed catch for the uncertainty
#'   cap. Default: 1.
#' @param stab Logical; apply the uncertainty cap. Default: FALSE.
#' @param lower Lower bound of the uncertainty cap, relative to the reference
#'   catch. Default: 0.8.
#' @param upper Upper bound of the uncertainty cap, relative to the
#'   reference catch. Default: 1.2.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_pseudo())`.
#'
#' @export
#'
def_hcr_pseudo <- function(id = "pseudo-msy",
                          fractiles = list(catch=0.5,
                                           ffmsy=0.5,
                                           bbmsy=0.5,
                                           bmsy = 0.5,
                                           fmsy = 0.5),
                          breakpointB = 0.0,
                          clType = "TAC",
                          clyears = 1,
                          stab = FALSE,
                          lower = 0.8,
                          upper = 1.2,
                          env = NULL
                          ){

    frc <- fractiles$catch
    if(is.null(frc)) frc <- 0.5
    frff <- fractiles$ffmsy
    if(is.null(frff)) frff <- 0.5
    frbb <- fractiles$bbmsy
    if(is.null(frbb)) frbb <- 0.5
    frb <- fractiles$bmsy
    if(is.null(frb)) frb <- 0.5
    frf <- fractiles$fmsy
    if(is.null(frf)) frf <- 0.5
    breakpointB <- sort(breakpointB)
    if(length(breakpointB) > 1){
        blim <- breakpointB[1]
        btrigger <- breakpointB[2]
    }else{
        blim <- 0
        btrigger <- breakpointB[1]
    }
    ## Knife-edge hockey-stick
    flagKE <- ifelse(blim == btrigger, TRUE, FALSE)


    fun <- function(obs, tacs = NULL, pars=NULL){


        inp <- obs[c("obsC","timeC")]
        bbmsy <- pars[["bbmsy"]]
        bbmsySD <- pars[["bbmsySD"]]
        bbmsyBias <- pars[["bbmsyBias"]]
        ffmsy <- pars[["ffmsy"]]
        ffmsySD <- pars[["ffmsySD"]]
        ffmsyBias <- pars[["ffmsyBias"]]
        tacSD <- pars[["tacSD"]]
        fmsy <- pars[["fmsy"]]
        fmsyBias <- pars[["fmsyBias"]]

        lower <- lower
        upper <- upper
        clyears <- clyears
        clType <- clType

        ## pseudo-assessment-hcr
        ffmsyi <- exp(qnorm(1 - frf, log(ffmsy + ffmsy * ffmsyBias), ffmsySD))
        ffmsy5 <- exp(qnorm(0.5, log(ffmsy + ffmsy * ffmsyBias), ffmsySD))
        fred <- ffmsy5 / ffmsyi
        if(!flagKE){
        if(btrigger > 0){
           hsSlope <- 1/(btrigger-blim)
           hsIntercept <- - hsSlope * blim
           bbmsyi <- hsSlope * exp(qnorm(frb, log(bbmsy + bbmsy * bbmsyBias),
                                         bbmsySD)) + hsIntercept
           fred <- fred * min(1, max(0,bbmsyi))
        }
}else{
        if(btrigger > 0){
           bbmsyi <- 1/blim * exp(qnorm(frb, log(bbmsy + bbmsy * bbmsyBias),
                                         bbmsySD))
           fred <- fred * ifelse(bbmsyi < 1, 0, 1)
        }
}
        targetF <- (fred + 1e-8) * (fmsy + fmsy * fmsyBias) / pars[["ns"]]

        faa <- targetF * pars[["sel"]]
        caa <- baranov(faa, pars[["m"]], pars[["n"]])
        tac <- sum(caa * pars[["weight"]])
        tac <- exp(qnorm(frc, log(tac), tacSD))

        ## last years catch/tac
        if(clType == "observed"){
            cl <- mean(tail(inp$obsC, clyears))
        }else if(clType == "TAC"){
            if(is.null(tacs)){
                cl <- mean(tail(inp$obsC, clyears))
                cl <- cl ## * assessInt
            }else{
                ## one TAC per advice (assessInt was never defined here)
                cl <- tacs[nrow(tacs), "TAC1"]
            }
        }

        if(stab){
            cllo <- cl * lower
            clup <- cl * upper
            hitSC <- 0; if(any(tac < cllo)) hitSC <- 1
            if(any(tac > clup)) hitSC <- 2
            tac[tac < cllo] <- cllo
            tac[tac > clup] <- clup
        }else hitSC <- 0

        tacs <- get_tacs(tacs.=tacs, id.=id, TAC.=tac, obs.=obs)
        tacs$hitSC[nrow(tacs)] <- hitSC
        return(tacs)
    }

    new_hcr(fun, id = id, type = "tac", env = env)
}


#' Observations as an empirical rule uses them
#'
#' @description What the empirical rules ([def_hcr_conscat()],
#'   [def_hcr_index()]) used `spict::check.inp()` for: catch and index
#'   observations that are missing, zero or negative are dropped (with their
#'   times), and the catch interval `dtc` is set if missing (the smallest
#'   interval between catch observations, 1 with a single observation).
#' @param obs Observations, see [init_pop()].
#' @return `obs` with `obsC`, `timeC`, `dtc`, `obsI`, `timeI` cleaned.
#' @keywords internal
clean_obs <- function(obs){
    if(is.null(obs$dtc)){
        d <- diff(obs$timeC)
        obs$dtc <- if(length(d) > 0) min(d) else 1
    }
    if(length(obs$dtc) == 1) obs$dtc <- rep(obs$dtc, length(obs$obsC))
    ok <- is.finite(obs$obsC) & obs$obsC > 0
    obs$obsC <- obs$obsC[ok]; obs$timeC <- obs$timeC[ok]; obs$dtc <- obs$dtc[ok]
    if(!is.null(obs$obsI)){
        islist <- is.list(obs$obsI)
        oI <- if(islist) obs$obsI else list(obs$obsI)
        tI <- if(is.list(obs$timeI)) obs$timeI else list(obs$timeI)
        for(i in seq_along(oI)){
            ok <- is.finite(oI[[i]]) & oI[[i]] > 0
            oI[[i]] <- oI[[i]][ok]
            if(length(tI) >= i && length(tI[[i]]) == length(ok)) tI[[i]] <- tI[[i]][ok]
        }
        obs$obsI <- if(islist) oI else oI[[1]]
        obs$timeI <- if(islist) tI else tI[[1]]
    }
    obs
}


#' Annual summaries over the complete years
#'
#' @description As `spict::annual()`: the summary of the values of each
#'   calendar year, for the years with the most observations (with seasonal
#'   catches, the complete years).
#' @param time,value Times and values.
#' @param fun Summary function. Default [mean()].
#' @return The annual values, one per complete year, in time order.
#' @keywords internal
annual_full <- function(time, value, fun = mean){
    yr <- floor(time)
    n <- table(yr)
    full <- as.numeric(names(n)[n == max(n)])
    vapply(full, function(y) fun(value[yr == y]), numeric(1))
}
