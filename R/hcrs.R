#' Can the installed spict run a management scenario under reportmode 1?
#'
#' @description `spict::add.man.scenario()` is what [def_hcr_spict_ices()] uses
#'   to derive the advice, and in the released spict it refuses to run unless
#'   the fit was made with `inp$reportmode = 0`, because it validates the fit
#'   with `check.man()` at that function's default `reportmode0 = TRUE`.
#'   Reporting every state is considerably slower, which matters when an
#'   assessment is fitted in every advice year of every replicate.
#'
#' @details The `iamse` branch of spict
#'   (`remotes::install_github("tokami/spict/spict", ref = "iamse")`) passes
#'   `reportmode0 = FALSE` there, and additionally `ADREPORT`s `logCpred` and
#'   `logBBmsy` under reportmode 1, which is everything the advice rule needs.
#'   This function reports whether the installed spict has that change, so that
#'   the harvest control rule can use the fast path where it is available and
#'   fall back where it is not, rather than pinning the analysis to one fork.
#'
#'   The check runs in two steps. The source of `add.man.scenario()` is
#'   inspected first, which rules out the released spict without fitting
#'   anything. If that passes, a small bundled data set (`pol$albacore`) is
#'   fitted with `reportmode = 1` and the two things the rule needs are tried
#'   for real: extracting the full `logCpred` series and running
#'   `add.man.scenario()`. A spict that fixes one half but not the other
#'   therefore reports `FALSE` instead of silently sending every advice year to
#'   the fallback rule.
#'
#'   The result is cached for the session.
#'
#' @return `TRUE` if a management scenario can be run on a reportmode 1 fit.
#'
#' @seealso [def_hcr_spict_ices()]
#'
#' @export
spict_reportmode1_ok <- function(){

    if(!is.null(.iamse.cache$reportmode1)) return(.iamse.cache$reportmode1)

    ok <- FALSE
    if(requireNamespace("spict", quietly = TRUE)){
        f <- try(get("add.man.scenario", envir = asNamespace("spict")), silent = TRUE)
        if(!inherits(f, "try-error")){
            src <- paste(deparse(body(f)), collapse = " ")
            ## add.man.scenario() validates the fit with check.man() in two
            ## places. Both have to pass reportmode0 = FALSE: the released
            ## version does so in the first call only, and the second then
            ## inherits the default TRUE and rejects a reportmode 1 fit.
            calls <- regmatches(src, gregexpr("check\\.man\\([^)]*\\)", src))[[1]]
            ok <- length(calls) > 0 &&
                  all(grepl("reportmode0[[:space:]]*=[[:space:]]*FALSE", calls))
        }
        if(ok) ok <- spict_reportmode1_probe()
    }
    .iamse.cache$reportmode1 <- ok
    return(ok)
}

## Behavioural half of spict_reportmode1_ok(): fit a small data set with
## reportmode 1 and do what def_hcr_spict_ices() does with the fit.
spict_reportmode1_probe <- function(){
    env <- new.env()
    dat <- try(utils::data("pol", package = "spict", envir = env), silent = TRUE)
    if(inherits(dat, "try-error") || is.null(env$pol$albacore)) return(FALSE)
    res <- try(suppressWarnings(suppressMessages({
        inp <- spict::check.inp(env$pol$albacore)
        last <- inp$timeC[length(inp$timeC)]
        inp$maninterval <- c(last + 2, last + 3)
        inp$maneval <- last + 3
        inp$reportmode <- 1
        fit <- spict::fit.spict(inp, verbose = FALSE)
        if(is.null(fit$opt$convergence) || fit$opt$convergence != 0)
            stop("probe fit did not converge")
        cpred <- spict::get.par("logCpred", fit, exp = TRUE)
        if(length(fit$inp$timeCpred) != nrow(cpred) || anyNA(cpred[, 2]))
            stop("logCpred is not reported as a series under reportmode 1")
        fit.tmp <- spict::add.man.scenario(fit, maninterval = inp$maninterval,
                                           verbose = FALSE)
        length(fit.tmp$man) > 0
    })), silent = TRUE)
    isTRUE(res)
}

## session cache for the probe above
.iamse.cache <- new.env(parent = emptyenv())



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

    ## func <- get(hcr.)
    ## res <- func(obs., tacs., pars.)
    ## return(res)
    hcr.fun(obs., tacs., pars.)

}



#' Add a piece of advice to the advice table of an HCR
#'
#' Every harvest control rule returns its advice by adding a row to the data
#' frame of its earlier advice. `get_tacs()` creates that row, with all columns
#' the operating model and the summary functions expect, and appends it. Use it
#' at the end of a custom HCR; see `vignette("hcrs", package = "iamse")`.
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
    tactmp <- data.frame(c(as.list(TAC.), Fs, Bs), check.names = FALSE)
    tactmp <- data.frame(tactmp, id=id.,
                         hitSC=NA,
                         red=NA,
                         barID=FALSE,
                         sd=NA,
                         conv = FALSE,               ## model convergence
                         fmfmsy.est=NA,fmfmsy.sd=NA, ## bunch of spict estimates (point estimate + sd)
                         bpbmsy.est=NA,bpbmsy.sd=NA,
                         cp.est=NA,cp.sd=NA,
                         fmsy.est=NA,fmsy.sd=NA,
                         bmsy.est=NA,bmsy.sd=NA,
                         sdb.est=NA,sdb.sd=NA)
    sdi <- rep(c(NA,NA),nis)
    names(sdi) <- paste0(rep(c("sdi.est","sdi.sd"),nis),rep(1:nis,each=2))
    tactmp <- data.frame(c(tactmp,
                           sdi,
                           sdf.est=NA,sdf.sd=NA,
                           sdc.est=NA,sdc.sd=NA,
                           bmbmsy.est=NA,bmbmsy.sd=NA,
                           n.est=NA,n.sd=NA,
                           K.est=NA,K.sd=NA,
                           m.est=NA,m.sd=NA,
                           indBref = NA,
                           bmID=NA, assessInt=NA,
                           medbpbref=NA, bpbref=NA,
                           rwF=NA))
    if(is.null(tacs.)){
        tacs. <- tactmp
    }else{
        tacs. <- rbind(tacs., tactmp)
    }
    return(tacs.)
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
#'   `fracFmsy` as above. [est_metrics()] treats the rules `"noF"` and
#'   `"refFmsy"` as the references for some metrics.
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

    if (!requireNamespace("spict", quietly = TRUE)) {
        stop("The 'spict' package is required for this function. ",
             "Please install it from GitHub: DTUAqua/spict/spict.", call. = FALSE)
    }

    if(is.null(constantC)) constantC = NA


    assessInt0 <- set.$assessmentInterval
    fun <- function(obs, tacs = NULL, pars=NULL){
        red <- red
        redyears <- redyears
        assessInt <- assessInt0

        ffmsy <- rnorm(1, pars$ffmsy, ffmsySD)
        ## ffmsy <- runif(1, pars$ffmsy * ffmsySD, pars$ffmsy)
        ffmsy[ffmsy < 0] <- 0
        bbtrigger <- rnorm(1, pars$bbmsy*2, bbtriggerSD)
        ## bbtrigger <- runif(1, pars$bbmsy*2, pars$bbmsy*2 * bbtriggerSD)
        bbtrigger[bbtrigger < 0] <- 0

        obs <- spict::check.inp(obs, verbose = FALSE)
        if(is.null(tacs)){
            indBref <- obs$indBref
        }else{
            ## as a fallback (nonconvHCR), tacs come from another rule and indBref can be missing
            indBref <- suppressWarnings(as.numeric(as.character(unlist(strsplit(as.character(tacs$indBref[nrow(tacs)]), "-")))))
        }
        indBref2 <- paste(indBref, collapse="-")


        tac <- constantC
        if(!is.numeric(tac)){
            annualcatch <- spict::annual(obs$timeC, obs$obsC/obs$dtc, type = "mean") ## CHECK: why not sum?
            tac <- mean(tail(annualcatch$annvec, clyears))
            ## accounted for by rep(tac, assessInt) below
            ## ## Account for non-annual assessments
            ## tac <- tac * assessInt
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
#'   reference catch. Defaults 0.8 and 1.2 (at most 20\% change).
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
#' @seealso `vignette("hcrs", package = "iamse")`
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

    if (!requireNamespace("spict", quietly = TRUE)) {
        stop("The 'spict' package is required for this function. ",
             "Please install it from GitHub: DTUAqua/spict/spict.", call. = FALSE)
    }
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
        ## ffmsy <- runif(1, pars$ffmsy * ffmsySD, pars$ffmsy)
        ffmsy[ffmsy < 0] <- 0
        bbtrigger <- rnorm(1, pars$bbmsy*2, bbtriggerSD)
        ## bbtrigger <- runif(1, pars$bbmsy*2, pars$bbmsy*2 * bbtriggerSD)
        bbtrigger[bbtrigger < 0] <- 0

        obs <- spict::check.inp(obs, verbose = FALSE)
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
        ## cl <- sum(tail(obs$obsC, tail(1/obs$dtc,1))) ## CHECK: dtc required?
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





#' Define a SPiCT-based harvest control rule
#'
#' `def_hcr_spict()` defines one or more harvest control rules (HCRs) that use
#' the SPiCT model (stochastic surplus production model in continuous time)
#' to generate catch advice. For each call, a function is created that:
#'
#' 1. Fits or updates a SPiCT assessment using catch and index data,
#' 2. Extracts stock status and predicted catch distributions, and
#' 3. Translates these into TAC recommendations according to specified
#'    fractiles, biomass breakpoints, safeguards, and stabilisation rules.
#'
#' The generated HCR function(s) are assigned to the environment `env`
#' (typically the global environment) and can then be used within a management
#' strategy evaluation (MSE) framework.
#'
#' @param id Character string giving the name/ID of the HCR. Default is
#'   `"spict-msy"`. If vectors are supplied for some arguments, multiple HCRs
#'   can be created in one call, each with its own `id`.
#' @param fractiles List of fractiles used to derive advice from SPiCT output.
#'   Typical elements include quantiles for predicted catch and reference
#'   points, e.g. `list(catch = 0.5, ffmsy = 0.5, bbmsy = 0.5, bmsy = 0.5,
#'   fmsy = 0.5)`. Values are probabilities in \[0, 1].
#' @param breakpointB Numeric biomass breakpoint (on the scale of
#'   \eqn{B/B_{MSY}} or related indicator) that can modify the rule below a
#'   given biomass level (e.g. more conservative advice when biomass is low).
#' @param evalBreakpointB Numeric or integer specifying how the breakpoint
#'   should be evaluated (e.g. over which period or using which biomass
#'   indicator). The exact interpretation depends on the internal
#'   implementation.
#' @param safeguard List describing an additional biomass safeguard, typically
#'   of the form `list(limitB = <threshold>, prob = <probability>)`. For
#'   example, the rule may reduce or cap TAC if the probability that biomass is
#'   below `limitB` exceeds `1 - prob`.
#' @param dteuler Time step of the forward Euler scheme used by SPiCT to solve
#'   the underlying continuous-time model. Default is `1/4` (quarterly).
#' @param reportmode Integer flag passed to SPiCT controlling the level of
#'   detail in reporting and output.
#' @param stabilise Numeric or logical argument passed to SPiCT's `stabilise`
#'   option, controlling how strongly the SPiCT fit is stabilised (e.g. in the
#'   presence of limited data). Default is `0` (no additional stabilisation).
#'
#' @param priorlogn Numeric vector giving the prior for the initial depletion
#'   (log scale), typically of the form `c(mean, sd, p)` where `p` is an
#'   indicator controlling whether the prior is active.
#' @param priorlogsdf Numeric vector giving the prior for the process-noise
#'   standard deviation on fishing mortality (log scale).
#' @param priorlogsdc Numeric vector giving the prior for the process-noise
#'   standard deviation on catches (log scale).
#' @param priorlogalpha Numeric vector giving the prior for the production
#'   function exponent \eqn{\alpha} (log scale).
#' @param priorlogbeta Numeric vector giving the prior for the production
#'   function exponent \eqn{\beta} (log scale).
#' @param priorlogbkfrac Numeric vector giving the prior for the fraction of
#'   carrying capacity at which biomass starts (log scale).
#' @param priorlogr Numeric vector giving the prior for the intrinsic growth
#'   rate \eqn{r} (log scale).
#'
#' @param fixn Optional value indicating whether the depletion parameter
#'   (`n`) should be fixed in the SPiCT fit. Default `NA` means it is
#'   estimated.
#' @param bfac Optional numeric factor used to scale biomass-based reference
#'   points when computing advice. Default `NA` means no additional scaling.
#' @param bref Character string specifying how the biomass reference level is
#'   defined, e.g. `"current"`, `"lowest"`, `"highest"`, `"average"` or
#'   `"last"`. This reference is used together with `brefType`, `nyBref`,
#'   and `btar` to construct biomass-based triggers.
#' @param brefType Character string specifying the type of biomass reference,
#'   typically `"target"` or `"limit"`. This affects how conservative the rule
#'   becomes when biomass is near or below the reference.
#' @param nyBref Integer giving the number of years used to define the biomass
#'   reference (e.g. average biomass over the last `nyBref` years).
#' @param btar Character string specifying the target biomass level used in
#'   the rule, e.g. `"bmsy"` for biomass at MSY.
#' @param probtar Numeric probability (in \[0, 1]) indicating how conservative
#'   the target rule should be (e.g. requiring that the probability of being
#'   above `btar` exceeds `probtar`).
#' @param brule Numeric code or scaling factor controlling how the biomass
#'   rule is applied below the target (e.g. linear reduction, more aggressive
#'   reductions, or no reduction).
#'
#' @param red Optional numeric reduction factor applied to the advised catch
#'   when additional criteria are met (e.g. low biomass, repeated assessment
#'   failure). For example, `0.8` corresponds to a 20\% reduction. If `NA`,
#'   no such reduction is applied.
#' @param redyears Integer indicating over how many years the reduction
#'   criteria are evaluated (e.g. number of years below a threshold before the
#'   reduction is triggered).
#' @param redAlways Logical; if `TRUE`, the reduction rule is evaluated and
#'   applied every time the criteria are met. If `FALSE`, the reduction may be
#'   applied more sparingly, depending on the internal implementation.
#' @param rai Numeric "raising factor" that controls how quickly the rule
#'   responds when moving back towards higher catches (e.g. after a reduction).
#'   Default is `0.2`.
#'
#' @param manstartdY Numeric management start year offset relative to the
#'   assessment time series (e.g. `0` for the last year, negative values for
#'   earlier years). Default is `0`.
#' @param assessmentInterval Positive integer giving the interval (in years)
#'   between full SPiCT assessments and advice updates. Default is `1`, i.e.
#'   annual assessments.
#' @param cpvec Logical; if `TRUE`, use a vector of catch profiles or control
#'   points when computing advice. Default is `FALSE`.
#' @param halfAssessInt Logical; if `TRUE`, the assessment is effectively
#'   shifted by half an assessment interval (e.g. mid-year updates). Default
#'   is `FALSE`.
#' @param intC Numeric or `NA`. If non-`NA`, this can be used to specify a
#'   predefined catch level in an initial period or over an interval. Default
#'   is `NA`.
#'
#' @param nonconvHCR HCR used when the assessment fails, e.g.
#'   `def_hcr_conscat(set. = set)`. `NULL` (default) uses the constant-catch
#'   rule of [def_hcr_conscat()] with its defaults. The name of an HCR function
#'   in the global environment is accepted from earlier versions.
#'
#' @param clType Character string specifying the type of control variable
#'   returned by the HCR, e.g. `"TAC"` for catch advice. Used in combination
#'   with the stabilisation cap.
#' @param clyears Integer giving the number of years used to compute the
#'   reference level for the stabilisation cap (e.g. mean catch over the last
#'   `clyears` years). Default is `1`.
#' @param stab Logical; if `TRUE`, apply an uncertainty or stabilisation cap
#'   that limits year-to-year changes in the advice (e.g. TAC). Default is
#'   `FALSE`.
#' @param lower Numeric lower bound for the stabilisation cap, typically
#'   interpreted as the minimum allowed ratio \eqn{\text{Advice}_{y+1} /
#'   \text{Advice}_y}. Default is `0.8` (maximum 20\% decrease).
#' @param upper Numeric upper bound for the stabilisation cap, typically
#'   interpreted as the maximum allowed ratio \eqn{\text{Advice}_{y+1} /
#'   \text{Advice}_y}. Default is `1.2` (maximum 20\% increase).
#'
#' @param bm Logical or numeric. If `FALSE` (default), no explicit benchmarks
#'   are applied. If a positive integer is supplied (e.g. `5`), the biomass
#'   reference `Bref` may be redefined every `bm` years (benchmarking).
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#' @param scenario Optional label (character or `NA`) used to identify the
#'   scenario associated with this HCR in subsequent summaries and plots.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_spict())`.
#'
#' @details
#' This function assumes that the **spict** package is available and that the
#' underlying catch and index data can be passed to SPiCT in the expected
#' format. Many arguments (e.g. priors and Euler time step) are passed directly
#' to SPiCT's input list and control how the assessment behaves. For details on
#' SPiCT itself, see the **spict** documentation.
#'
#' @importFrom doBy which.minn
#'
#' @export
def_hcr_spict <- function(id = "spict-msy",
                          fractiles = list(catch=0.5,
                                           ffmsy=0.5,
                                           bbmsy=0.5,
                                           bmsy = 0.5,
                                           fmsy = 0.5),
                          breakpointB = 0.0,
                          evalBreakpointB = 0,
                          safeguard = list(limitB = 0, prob = 0.95),
                          dteuler = 1/4,
                          reportmode = 1,
                          stabilise = 0,
                          priorlogn = c(log(2),2,1),
                          priorlogsdf = c(5,2,0),
                          priorlogsdc = c(log(0.2),2,0),
                          priorlogalpha = c(log(1),2,1),
                          priorlogbeta = c(log(1),2,1),
                          priorlogbkfrac = c(log(0.5),2,0),
                          priorlogr = c(log(0.4),2,0),
                          fixn = NA,
                          bfac = NA,
                          bref = "current", ## lowest or "highest" or "average" or "last"
                          brefType = "target",
                          nyBref = 5,
                          btar = "bmsy",
                          probtar = 0.4,
                          brule = 0,
                          red = NA,
                          redyears = 3,
                          redAlways = FALSE,
                          rai = 0.2,
                          manstartdY = 0,
                          assessmentInterval = 1,
                          cpvec = FALSE,
                          halfAssessInt = FALSE,
                          intC = NA,
                          nonconvHCR = NULL,
                          clType = "TAC",
                          clyears = 1,
                          stab = FALSE,
                          lower = 0.8,
                          upper = 1.2,
                          bm = FALSE,  ## e.g. 5 => re-defining Bref at every benchmark
                          env = NULL,
                          scenario = NA
                          ) {

    if (!requireNamespace("spict", quietly = TRUE)) {
        stop("The 'spict' package is required for this function. ",
             "Please install it from GitHub: DTUAqua/spict/spict.", call. = FALSE)
    }

    if(is.null(scenario)) stop("Set scenario to NA!")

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
    limitB <- safeguard$limitB
    if(is.null(limitB)) limitB <- 0
    prob <- safeguard$prob
    if(is.null(prob)) prob <- 0.95
    breakpointB1 <- breakpointB[1]
    breakpointB2 <- breakpointB[2]
    ## spict::get.TAC() rejects NA: a single breakpoint is c(b), not c(b, NA)
    bpB <- breakpointB[!is.na(breakpointB)]
    if(length(bpB) == 0) bpB <- 0


    ## features of a development version of spict
    useBref <- brule %in% c(1, 2)
    if(useBref && !exists("set.bref", envir = asNamespace("spict"), inherits = FALSE))
        stop("brule = ", brule, " uses biomass reference levels (set.bref()), ",
             "which the installed spict does not provide. They are on the ",
             "'pubFF' branch: remotes::install_github(\"tokami/spict/spict\", ",
             "ref = \"pubFF\"). brule = 0 works with the released spict.",
             call. = FALSE)
    if(isTRUE(cpvec) && !"cpvec" %in% names(formals(spict:::get.TAC)))
        stop("cpvec = TRUE needs a spict version whose get.TAC() has the ",
             "argument cpvec (e.g. the 'pubFF' branch of tokami/spict).",
             call. = FALSE)
    ## get.TAC() with the arguments the installed spict knows; the checks
    ## above make sure that only arguments at their defaults are dropped
    getTAC <- function(...){
        a <- list(...)
        keep <- names(a) == "" | names(a) %in% names(formals(spict:::get.TAC))
        do.call(spict:::get.TAC, a[keep])
    }

    ## resolved now, so that the fallback travels with the rule
    setfb <- check_set(); setfb$assessmentInterval <- assessmentInterval
    nonconvHCR <- resolve_fallback(nonconvHCR, setfb)
    fun <- function(obs, tacs = NULL, pars=NULL){

if(is.null(obs$timeE)){

inp <- obs[c("obsC","timeC","obsI","timeI")]

}else if(is.null(obs$timeI)){

inp <- obs[c("obsC","timeC","obsE","timeE")]

}else{

inp <- obs[c("obsC","timeC","obsI","timeI","obsE","timeE")]
}

        func2 <- nonconvHCR
        inp$reportmode <- reportmode
        inp$dteuler <- dteuler
        inp$stabilise <- stabilise
        bfac <- bfac
        bm <- bm
        fixn <- fixn
        prob <- prob
        lower <- lower
        upper <- upper
        probtar <- probtar
        red <- red
        redyears <- redyears
        rai <- rai
        brule <- brule
        assessInt <- assessmentInterval
        clyears <- clyears
        clType <- clType
        nyBref <- nyBref
        ## Intermediate year
        manstart <- inp$timeC[length(inp$timeC)] + 1 + manstartdY ## assumes annual catches
        if(halfAssessInt){
            inp$maninterval <- c(manstart, manstart + 1)
        }else{
            inp$maninterval <- c(manstart, manstart + assessInt)
        }
        inp$maneval <- max(inp$maninterval)
        ## Check inp
        inp <- spict::check.inp(inp, verbose = FALSE)
        ## priors
        inp$priors$logn <- c(priorlogn[1],priorlogn[2],priorlogn[3])
        inp$priors$logsdf <- c(priorlogsdf[1],priorlogsdf[2],priorlogsdf[3])
        inp$priors$logsdc <- c(priorlogsdc[1],priorlogsdc[2],priorlogsdc[3])
        inp$priors$logalpha <- c(priorlogalpha[1],priorlogalpha[2],priorlogalpha[3])
        inp$priors$logbeta <- c(priorlogbeta[1],priorlogbeta[2],priorlogbeta[3])
        inp$priors$logbkfrac <- c(priorlogbkfrac[1],priorlogbkfrac[2],priorlogbkfrac[3])
        inp$priors$logr <- c(priorlogr[1],priorlogr[2],priorlogr[3])
        ## Catch for intermediate year
        if(is.na(intC)){
            intC2 <- NULL
        }else{
            if(is.null(tacs)){
                intC2 <- tail(inp$obsC,manstartdY) ## does not account for seasonal catches!
            }else{
                intC2 <- tacs[nrow(tacs),paste0("TAC",assessInt)] * manstartdY
            }
        }
        if(is.numeric(fixn) && !is.na(fixn)){
            inp$phases$logn <- -1
            inp$ini$logn <- log(fixn)
        }
        if(is.list(inp$obsI) && length(inp$obsI) != 0) nis <- length(inp$obsI) else nis <- 1
        if(is.null(tacs)){
            indBref <- inp$indBref
        }else{
            indBref <- as.numeric(as.character(unlist(strsplit(as.character(tacs$indBref[nrow(tacs)]), "-"))))
        }
        indBref2 <- paste(indBref, collapse="-")
        medbpbref <- NA
        bpbref <- NA
        ## benchmark (assuming bm always in first year)
        if(is.null(tacs)){
            bmID <- TRUE
        }else{
            if(!is.numeric(bm) ||
               any(as.logical(tail(tacs$bmID,ceiling(bm/assessInt-1))),na.rm=TRUE)){
                bmID <- FALSE
            }else bmID <- TRUE
        }

        ## ## if TAC/catch very small -> adjust random walk
        ## if(!is.null(tacs) && any(tacs$TAC  < 10)){
        ##     inp$priors$logbeta <- c(0,0,0)
        ##     inp$priors$logsdf <- c(1,0.5,1)
        ##     inp$priors$logsdc <- c(log(0.2),0.2,1)
        ##     rwF <- TRUE
        ## }else{
        ##     rwF <- FALSE
        ## }

        ## fit spict
        rwF  <- FALSE
## save.fits <- TRUE ## HERE:
## if(save.fits){
## inp$reportmode <- 0
## }
## if(scenario == 1){
## if(inp$nobsC > 50) inp$stdevfacC[51] <- 0.1
## if(inp$nobsC > 51) inp$stdevfacC[52] <- 0.1
## }
## if(scenario == 2){
## inp$priors$logsdf <- c(2,0.5,1)
## inp$priors$logsdc <- c(log(0.15),0.5,1)
## }
        fit <- try(spict::fit.spict(inp), silent=TRUE)
## if(save.fits){
## save(fit, file = paste0("fit_",inp$nobsC,"_",scenario,".RData"))
## }
##  try(plot(fit),silent=TRUE)
        ## non-convergence
        if(inherits(fit, "try-error") || fit$opt$convergence != 0 || any(is.infinite(fit$sd))){
            tacs <- func2(inp, tacs, pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs$indBref[nrow(tacs)] <- indBref2
            tacs$bmID[nrow(tacs)] <- bmID
            tacs$assessInt[nrow(tacs)] <- assessInt
            tacs$rwF[nrow(tacs)] <- rwF
            return(tacs)
        }
        ## last years catch/tac
        if(clType == "observed"){
            cl <- mean(tail(inp$obsC, clyears))
        }else if(clType == "estimated"){
            cl <- mean(tail(spict::get.par("logCpred",fit, exp=TRUE)[,2], clyears))
        }else if(clType == "TAC"){
            if(is.null(tacs)){
                cl <- mean(tail(inp$obsC, clyears))
                cl <- cl * assessInt
            }else{
                cl <- tacs[nrow(tacs),paste0("TAC",assessInt)]
            }
        }
        fmfmsy <- try(spict::get.par("logFmFmsynotS",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(!is.numeric(fmfmsy)) print(paste0("fmfmsy not numeric. fmfmsy: ", fmfmsy))
        if(all(is.numeric(fmfmsy))){
            fmfmsy <- round(fmfmsy,2)
        }else fmfmsy <- c(NA, NA)
        names(fmfmsy) <- c("fmfmsy.est","fmfmsy.sd")
        bpbmsy <- try(spict::get.par("logBpBmsy",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(bpbmsy))){
            bpbmsy <- round(bpbmsy,2)
        }else bpbmsy <- c(NA,NA)
        names(bpbmsy) <- c("bpbmsy.est","bpbmsy.sd")
        cp <- try(spict::get.par("logCp",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(cp))){
            cp <- round(cp,2)
        }else cp <- c(NA,NA)
        names(cp) <- c("cp.est","cp.sd")
        ##
        fmsy <- try(spict::get.par("logFmsy",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(fmsy))){
            fmsy <- round(fmsy,2)
        }else fmsy <- c(NA,NA)
        names(fmsy) <- c("fmsy.est","fmsy.sd")
        bmsy <- try(spict::get.par("logBmsy",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(bmsy))){
            bmsy <- round(bmsy,2)
        }else bmsy <- c(NA,NA)
        names(bmsy) <- c("bmsy.est","bmsy.sd")
        sdb <- try(spict::get.par("logsdb",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(sdb))){
            sdb <- round(sdb,2)
        }else sdb <- c(NA,NA)
        names(sdb) <- c("sdb.est","sdb.sd")
        sdi <- try(spict::get.par("logsdi",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(sdi))){
            sdi <- round(sdi,2)
            sdi <- as.numeric(t(sdi))
        }else{
            sdi <- rep(c(NA,NA),nis)
        }
        names(sdi) <- paste0(rep(c("sdi.est","sdi.sd"),nis),rep(1:nis,each=2))
        sdf <- try(spict::get.par("logsdf",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(sdf))){
            sdf <- round(sdf,2)
        }else sdf <- c(NA,NA)
        names(sdf) <- c("sdf.est","sdf.sd")
        sdc <- try(spict::get.par("logsdc",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(sdc))){
            sdc <- round(sdc,2)
        }else sdc <- c(NA,NA)
        names(sdc) <- c("sdc.est","sdc.sd")
        bmbmsy <- try(spict::get.par("logBmBmsy",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(bmbmsy))){
            bmbmsy <- round(bmbmsy,2)
        }else bmbmsy <- c(NA,NA)
        names(bmbmsy) <- c("bmbmsy.est","bmbmsy.sd")
        nest <- try(spict::get.par("logn",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(nest))){
            nest <- round(nest,2)
        }else nest <- c(NA,NA)
        names(nest) <- c("n.est","n.sd")
        Kest <- try(spict::get.par("logK",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(Kest))){
            Kest <- round(Kest,2)
        }else Kest <- c(NA,NA)
        names(Kest) <- c("K.est","K.sd")
        mest <- try(spict::get.par("logm",fit, exp=TRUE)[,c(2,4)],silent=TRUE)
        if(all(is.numeric(mest))){
            mest <- round(mest,2)
        }else mest <- c(NA,NA)
        names(mest) <- c("m.est","m.sd")
        ##
        quantstmp <- c(fmfmsy, bpbmsy, cp, fmsy, bmsy, sdb, sdi, sdf, sdc, bmbmsy, nest, Kest, mest)

        if(is.na(fixn) &&
           reportmode %in% c(0,1) && any(is.na(quantstmp)[-which(names(quantstmp) == "sdi.sd1")])){
            ## n.sd is NA if schaefer (n fixed), reportmode 3 does not report most quantities
            tacs <- func2(inp, tacs, pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs$indBref[nrow(tacs)] <- indBref2
            tacs$bmID[nrow(tacs)] <- bmID
            tacs$assessInt[nrow(tacs)] <- assessInt
            tacs$medbpbref[nrow(tacs)] <- medbpbref
            tacs$bpbref[nrow(tacs)] <- bpbref
            tacs$rwF[nrow(tacs)] <- rwF
            return(tacs)
        }

        if(useBref){
        ## resetting brefs at benchmark
        if(bmID){
            logB <- fit$obj$report(fit$obj$env$last.par.best)$logB[inp$indest]
            logB[1:(2/inp$dteuler)] <- NA    ## hack: remove first year, because first B est often outlier
            logB[is.infinite(logB)] <- NA    ## hack: remove first year, because first B est often outlier
            if(bref == "current"){
                indBref <- inp$indlastobs
            }else if(bref == "lowest"){
                timeX <- inp$time[inp$indest]
                ann <- spict:::annual(timeX,logB)
                ann2 <- ann$anntime[sort(doBy::which.minn(ann$annvec, nyBref))]
                indBref <- which(floor(timeX) %in% ann2)
            }else if(bref == "highest"){
                timeX <- inp$time[inp$indest]
                ann <- spict:::annual(timeX,logB)
                ann2 <- ann$anntime[sort(doBy::which.maxn(ann$annvec, nyBref))]
                indBref <- which(floor(timeX) %in% ann2)
            }else if(bref == "average"){
                indBref <- (2/inp$dteuler):length(logB)
            }else if(bref == "last"){
                indBref <- (length(logB)-(nyBref * 1/inp$dteuler)):length(logB)
            }else stop(paste0("bref = ",bref, " not known! Either current, lowest, highest, average, or last."))
        }else{
            indBref <- as.numeric(as.character(unlist(strsplit(as.character(tacs$indBref[nrow(tacs)]), "-"))))
        }
        if(any(is.na(indBref)) || length(indBref) < 1 || any(is.infinite(indBref))){
            tacs <- func2(inp, tacs, pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs$indBref[nrow(tacs)] <- indBref2
            tacs$bmID[nrow(tacs)] <- bmID
            tacs$assessInt[nrow(tacs)] <- assessInt
            tacs$medbpbref[nrow(tacs)] <- medbpbref
            tacs$bpbref[nrow(tacs)] <- bpbref
            tacs$rwF[nrow(tacs)] <- rwF
            return(tacs)
        }else{
            ## set.bref() is on the pubFF branch of spict only (checked
            ## when the rule is defined)
            fit <- try(get("set.bref", envir = asNamespace("spict"))(
                fit, indBref = indBref), silent = TRUE)
        }
        }

        ## get TAC
        if(inherits(fit, "try-error")){
            tacs <- func2(inp, tacs, pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs$indBref[nrow(tacs)] <- indBref2
            tacs$bmID[nrow(tacs)] <- bmID
            tacs$assessInt[nrow(tacs)] <- assessInt
            tacs$medbpbref[nrow(tacs)] <- medbpbref
            tacs$bpbref[nrow(tacs)] <- bpbref
            tacs$rwF[nrow(tacs)] <- rwF
            return(tacs)
        }

        ## Indicators
        ## -----------------------
        if(btar == "bmsy"){
            logBpBtar <- spict::get.par("logBpBmsy", fit, exp = FALSE)
        }else if(btar == "btrigger"){
            logBpBtar <- spict::get.par("logBpBtrigger", fit, exp = FALSE)
        }else stop("btar not known. Use either bmsy or btrigger")
        logFmFtar <- spict::get.par("logFmFmsynotS", fit, exp = FALSE)
        bindi <- exp(qnorm(probtar, logBpBtar[2], logBpBtar[4]))
        findi <- exp(qnorm(1-probtar, logFmFtar[2], logFmFtar[4]))
        if(useBref){
            indBref2 <- paste(fit$inp$indBref, collapse="-")
            logBpBref <- spict::get.par("logBpBref", fit, exp = FALSE)
            medbpbref <- as.numeric(exp(logBpBref[,2]))
            bpbref <- exp(qnorm(1-prob, logBpBref[2], logBpBref[4]))
        }
        barID <- FALSE
        if(brule == 0){
            ## standard rule
            tac <- try(getTAC(fit,
                                       ## bfac = bfac,                    ## not in pubFF yet
                                       ## bref.type = brefType,     ## not in pubFF yet
                                       fractiles = list(catch = frc,
                                                        ffmsy = frff,
                                                        bbmsy = frbb,
                                                        bmsy  = frb,
                                                        fmsy  = frf),
                                       breakpointB = bpB,
                                       evalBreakpointB = evalBreakpointB,
                                       cpvec = cpvec,
                                       safeguardB = list(limitB = limitB,prob = prob),
                                       intermediatePeriodCatch = intC2,
                                       verbose = FALSE),
                       silent = TRUE)
        }else if(brule == 1){
            ## standard bref rule + pa buffer
            if(!is.numeric(bindi) || is.na(bindi) || !is.numeric(findi) || is.na(findi) ||
               !is.numeric(bpbref) || is.na(bpbref)){
                tacs <- func2(inp, tacs=tacs, pars=pars)
                tacs$conv[nrow(tacs)] <- FALSE
                tacs$indBref[nrow(tacs)] <- indBref2
                tacs$bmID[nrow(tacs)] <- bmID
                tacs$assessInt[nrow(tacs)] <- assessInt
                tacs$medbpbref[nrow(tacs)] <- medbpbref
                tacs$bpbref[nrow(tacs)] <- bpbref
                tacs$rwF[nrow(tacs)] <- rwF
                return(tacs)
            }
            tac <- try(getTAC(fit,
                                       bfac = bfac,
                                       bref.type = brefType,
                                       fractiles = list(catch = frc,
                                                        ffmsy = frff,
                                                        bbmsy = frbb,
                                                        bmsy  = frb,
                                                        fmsy  = frf),
                                       breakpointB = bpB,
                                       evalBreakpointB = evalBreakpointB,
                                       cpvec = cpvec,
                                       safeguardB = list(limitB = limitB,prob = prob),
                                       intermediatePeriodCatch = intC2,
                                       verbose = FALSE),
                       silent = TRUE)

            ## PA buffer (e.g. 0.2 reduction of TAC) if B < Btrigger or F > Fmsy
            if(is.numeric(red)){
                if(any(as.logical(tail(tacs$barID,ceiling(redyears/assessInt-1))),na.rm=TRUE)){
                    ## do not apply if applied during last x years (redyears)
                    barID <- FALSE
                }else{
                    if(redAlways){
                        barID <- TRUE
                    }else{
                        if((bindi - 1) < -1e-3 || (1 - findi) < -1e-3){
                            ## apply if any ref indicates overexploitation
                            barID <- TRUE
                        }else barID <- FALSE
                    }
                }
            }else barID <- FALSE

        }else if(brule == 2){
            ## decision tree using spict reference levels qualitatively
            if(!is.numeric(bindi) || is.na(bindi) || !is.numeric(findi) || is.na(findi) ||
               !is.numeric(bpbref) || is.na(bpbref)){
                tacs <- func2(inp, tacs=tacs, pars=pars)
                tacs$conv[nrow(tacs)] <- FALSE
                tacs$indBref[nrow(tacs)] <- indBref2
                tacs$bmID[nrow(tacs)] <- bmID
                tacs$assessInt[nrow(tacs)] <- assessInt
                tacs$medbpbref[nrow(tacs)] <- medbpbref
                tacs$bpbref[nrow(tacs)] <- bpbref
                tacs$rwF[nrow(tacs)] <- rwF
                return(tacs)
            }
            ## 4 stock status categories
            ## -------------------------
            if((bpbref - bfac) < -1e-3){
                ## Overfished
                ## -----------------------
                ## -> find F that meets pi
                tac <- try(getTAC(fit,
                                           bfac = bfac,
                                           bref.type = brefType,
                                           fractiles = list(catch = frc,
                                                            ffmsy = frff,
                                                            bbmsy = frbb,
                                                            bmsy  = frb,
                                                            fmsy  = frf),
                                           breakpointB = bpB,
                                           evalBreakpointB = evalBreakpointB,
                                           cpvec = cpvec,
                                           safeguardB = list(limitB = limitB,prob = prob),
                                           intermediatePeriodCatch = intC2,
                                           verbose = FALSE),
                           silent = TRUE)
            }else if((bindi - 1) < -1e-3 || (1 - findi) < -1e-3){
                ## Indication of overfishing
                ## -----------------------
                ## -> reduce F/TAC by red%
                tac <- try(getTAC(fit,
                                           ffac = 1 * (1-red),
                                           intermediatePeriodCatch = intC2,
                                           verbose = FALSE),
                           silent = TRUE)
            }else{
                ## No indication of overfishing
                ## -----------------------
                ## -> raise F/TAC by rai%
                tac <- try(getTAC(fit,
                                           ffac = 1 * (1+rai),
                                           intermediatePeriodCatch = intC2,
                                           verbose = FALSE),
                           silent = TRUE)
            }
            ## if((bindi - 1) < -1e-3 || (1 - findi) < -1e-3){
            ##     ## Indication of overfishing
            ##     ## -----------------------
            ##     ## -> reduce TAC by red%
            ##     tac <- red * cl
            ## }else{
            ##     ## No indication of overfishing
            ##     ## -----------------------
            ##     ## -> raise TAC by rai%
            ##     tac <- rai * cl
            ## }
        }

        if(any(inherits(tac, "try-error")) || any(!is.numeric(tac)) || any(is.na(tac))){
            tacs <- func2(inp, tacs=tacs, pars=pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs$indBref[nrow(tacs)] <- indBref2
            tacs$bmID[nrow(tacs)] <- bmID
            tacs$assessInt[nrow(tacs)] <- assessInt
            tacs$medbpbref[nrow(tacs)] <- medbpbref
            tacs$bpbref[nrow(tacs)] <- bpbref
            tacs$rwF[nrow(tacs)] <- rwF
            return(tacs)
        }

        if(stab){
            cllo <- cl * lower
            clup <- cl * upper
            hitSC <- 0; if(any(tac < cllo)) hitSC <- 1
            if(any(tac > clup)) hitSC <- 2
            tac[tac < cllo] <- cllo
            tac[tac > clup] <- clup
        }else hitSC <- 0

        ## apply reduction
        if(barID){
            tac <- tac * (1-red)
        }

        if(!cpvec && assessInt > 1){
             tac <- rep(tac / assessInt, assessInt)
        }
        if(halfAssessInt){
            tac <- rep(tac, assessInt)
        }

        names(tac) <- paste0("TAC", seq(length(tac)))
        tactmp <- data.frame(t(tac), id=id, hitSC=hitSC,
                             red=red, barID=barID, sd=NA, conv = TRUE)
        tactmp <- data.frame(c(tactmp, quantstmp,
                               indBref = indBref2, bmID=bmID,
                               assessInt = assessInt,
                               medbpbref = medbpbref, bpbref = bpbref,
                               rwF = rwF))
        if(is.null(tacs)){
            tacs <- tactmp
        }else{
            tacs <- rbind(tacs, tactmp)
        }

        return(tacs)
    }

    new_hcr(fun, id = id, type = "tac", env = env)
}




#' Define a SAM-based harvest control rule
#'
#' @description `def_hcr_sam()` defines a rule that fits the state-space
#'   assessment model SAM (package `stockassessment`) with its default
#'   configuration to the catch and index observations at age, and advises
#'   the catch of the short-term forecast at status quo fishing mortality.
#'   If the fit or the forecast fails, the fallback rule `nonconvHCR` gives
#'   the advice and the replicate is marked as not converged.
#'
#' @param id Name/ID of HCR. Default: "sam"
#' @param nonconvHCR HCR used when the assessment fails, e.g.
#'   `def_hcr_conscat(set. = set)`. `NULL` (default) uses the constant-catch
#'   rule of [def_hcr_conscat()] with its defaults. The name of an HCR function
#'   in the global environment is accepted from earlier versions.
#' @param silent Logical; passed to `stockassessment::sam.fit()`. Default
#'   `TRUE`.
#' @param verbose Logical; print a message when the assessment fails.
#'   Default `FALSE`.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_sam())`.
#'
#' @note Needs the package `stockassessment` (not on CRAN, see
#'   <https://github.com/fishfollower/SAM>).
#'
#' @export
#'
def_hcr_sam <- function(id = "sam",
                        nonconvHCR = NULL,
                        silent = TRUE,
                        verbose = FALSE,
                        env = NULL
                        ){


    ## resolved now, so that the fallback travels with the rule
    nonconvHCR <- resolve_fallback(nonconvHCR, check_set())
    fun <- function(obs, tacs = NULL, pars=NULL){
    silent <- silent
    verbose <- verbose
    func <- nonconvHCR

    ## setup SAM data
    dat <- stockassessment::setup.sam.data(surveys = obs$obsIA,
                                           residual.fleet = obs$obsCA,
                                           prop.mature = obs$propMature,
                                           stock.mean.weight = obs$WAAs,
                                           catch.mean.weight = obs$WAAc,
                                           dis.mean.weight = obs$WAAc,
                                           land.mean.weight = obs$WAAc,
                                           prop.f = obs$propFemale,
                                           prop.m = obs$propFemale,
                                           natural.mortality = obs$obsMAA,
                                           land.frac = obs$landFrac)

    ## configurations
    conf <- stockassessment::defcon(dat)

    ## starting values
    par <- stockassessment::defpar(dat, conf)

    ## fit SAM (to make faster re-code sam.fit)
    fit <- try(stockassessment::sam.fit(dat, conf, par, ignore.parm.uncertainty = TRUE,
                                        rel.tol = 1e-6,
                                        silent=silent),
               silent=TRUE)

    if(inherits(fit, "try-error")){
        if(verbose) cat("Error in model fitting.\n")
        tacs <- func(obs, tacs=tacs, pars=pars)
        tacs$conv[nrow(tacs)] <- FALSE
        return(tacs)
    }else{
        ## reference levels (using simEQ)
        ## estimating fval
        ## fval = Fmsy based on simEQ

        ## sam forecast given Fval
        ## fore = forecast(fit, nextssb = c(NA,ssbref), fval = c(1,NA))  ## doesnt work
        fore <- try(stockassessment::forecast(fit, fval = c(1,1)), silent = TRUE)

        if(inherits(fore, "try-error")){
            if(verbose) cat("Error in model fitting.\n")
            tacs <- func(obs, tacs=tacs, pars=pars)
            tacs$conv[nrow(tacs)] <- FALSE
            return(tacs)

        }else{

            ## predicted catches
            shorttab <- attr(fore,"shorttab")
            tac <- shorttab[4,2]

            ## plots
            ## ssbplot(fit)
            ## catchplot(fit)
            ## dataplot(fit)
            ## fitplot(fit)

            ## write output object
            tacs <- get_tacs(tacs.=tacs, id.=id, TAC.=tac, obs.=obs)
            tacs$conv[nrow(tacs)] <- TRUE
            return(tacs)
        }
    }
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


#' Define an ICES-style SPiCT harvest control rule
#'
#' `def_hcr_spict_ices()` defines a harvest control rule that fits a SPiCT
#' assessment to the observations of the current MSE year and derives the TAC
#' with the ICES advice rule for category 1 stocks assessed with a stochastic
#' surplus-production model, following the ICES technical guidelines
#' (May 2025).
#'
#' Relative to [def_hcr_spict()], which calls `spict:::get.TAC()`, this rule
#'
#' * derives the advice with [spict::add.man.scenario()], so that the
#'   intermediate year is handled explicitly through an assumed catch,
#' * sets the advice to zero when the biomass at the **start** of the
#'   management period is more likely than not to be below `blim * Bmsy`, and
#' * splits a multi-annual management period into one TAC per year, rather
#'   than issuing a single TAC for the whole period.
#'
#' The function returns the HCR (see [hcr()]); add it to the rules of a run
#' with `set$hcr <- c(set$hcr, list(def_hcr_spict_ices(set. = set)))`.
#'
#' @section Convergence:
#' The SPiCT fit is rejected, and `nonconvHCR` used instead, when the optimiser
#' does not converge, when any of the quantities needed for the advice is `NA`,
#' when the standard deviations are not finite, or when the CV of `K` or `m`
#' exceeds `maxCV`. The rejection is recorded in the `conv` column of the
#' returned `tacs` data frame, so a run can be filtered afterwards with
#' [get_converged()].
#'
#' @section Report mode:
#' The rule needs the `logCpred` time series, the annual catch of the
#' management scenario and `logBpBmsy`, and it derives the advice with
#' `spict::add.man.scenario()`.
#'
#' In the released spict, `add.man.scenario()` validates the fit with
#' `check.man()` at that function's default `reportmode0 = TRUE` and so refuses
#' to run on anything but a `reportmode = 0` fit, which also does not report
#' `logCpred` as a series. The `iamse` branch
#' (`remotes::install_github("tokami/spict/spict", ref = "iamse")`) passes
#' `reportmode0 = FALSE` and `ADREPORT`s `logCpred` and `logBBmsy` under
#' reportmode 1, which is appreciably faster.
#'
#' `reportmode = NA` (the default) detects which of the two is installed with
#' [spict_reportmode1_ok()] and uses the fast path when it is available. Set it
#' to 0 or 1 to override. Do not silently run with a mode the installed spict
#' cannot serve: every advice year would fall back to `nonconvHCR` and the
#' results would look plausible but be constant catch throughout.
#'
#' @param id Character string identifying the HCR. Used as the name of the
#'   created function, in `set$hcr`, and in summaries and plots.
#' @param fractiles Named list of fractiles applied to the predicted catch
#'   (`catch`), to \eqn{F/F_{MSY}} (`ffmsy`) and to \eqn{B/B_{MSY}} (`bbmsy`)
#'   when deriving the advice. Values below 0.5 make the advice more
#'   precautionary. Default `list(catch = 0.35, ffmsy = 0.5, bbmsy = 0.5)`,
#'   the ICES default catch fractile.
#' @param breakpointB Numeric vector of length two, `c(lower, trigger)`, giving
#'   the breakpoints of the hockey-stick in units of \eqn{B_{MSY}}: below
#'   `lower` the advice is zero, between `lower` and `trigger` the target
#'   fishing mortality is reduced linearly. Default `c(0, 0.5)`, i.e. the
#'   `MSY B_trigger` rule at half of \eqn{B_{MSY}}. Use `c(0, 1)` to put the
#'   trigger at \eqn{B_{MSY}}.
#' @param blim Biomass limit in units of \eqn{B_{MSY}} used for the zero-catch
#'   rule. Default `0.3`.
#' @param evalBlim Logical; if `TRUE` (default), set the advice to zero when
#'   \eqn{P(B > blim \cdot B_{MSY})} at the start of the management period is
#'   `<= 0.5`. Set to `FALSE` to switch the rule off and isolate its effect.
#' @param dteuler Euler time step of the SPiCT fit. Default `1/4`.
#' @param priorlogn,priorlogr,priorlogbkfrac,priorlogsdc,priorlogsdb,priorlogsdf,priorlogalpha,priorlogbeta
#'   Priors of the SPiCT assessment, each a numeric vector
#'   `c(log mean, log sd, use)` where `use = 0` switches the prior off. The
#'   defaults switch off `alpha` and `beta` (so that the observation error is
#'   estimated), put a moderately informative prior on `n`, `sdc` and `sdb`,
#'   and leave `r` and `bkfrac` unconstrained. A prior on `r` is usually
#'   needed for short time series, e.g.
#'   `priorlogr = c(log(0.2), 0.5, 1)`.
#' @param assessmentInterval Positive integer giving the number of years
#'   covered by one piece of advice. Values greater than one produce one TAC
#'   per year of the management period. Defaults to `set.$assessmentInterval`.
#' @param manstartdY Number of years between the last observation and the
#'   start of the management period, i.e. the length of the intermediate
#'   period. Default `0`.
#' @param maxCV Reject the assessment when the CV of `K` or `m` exceeds this
#'   value. Default `10`.
#' @param reportmode SPiCT report mode for the assessment: `NA` (default)
#'   detects what the installed spict supports, see the Report mode section;
#'   `0` reports every state and works everywhere but is slower; `1` is faster
#'   and needs the `iamse` branch of spict.
#' @param nonconvHCR HCR used when the assessment fails, e.g.
#'   `def_hcr_conscat(set. = set)`. `NULL` (default) uses the constant-catch
#'   rule of [def_hcr_conscat()] with its defaults. The name of an HCR function
#'   in the global environment is accepted from earlier versions.
#' @param set. An `iamse` settings list as returned by [check_set()].
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#' @param dbg Integer; `> 1` opens a browser after the fit and keeps the full
#'   SPiCT report so that `plot(fit)` works. Default `0`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_spict_ices(set. = set))`.
#'
#' @seealso [def_hcr_spict()], [def_hcr_conscat()], [run_mse()]
#'
#' @export
def_hcr_spict_ices <- function(id = "spict-ICES",
                               fractiles = list(catch = 0.35,
                                                ffmsy = 0.5,
                                                bbmsy = 0.5),
                               breakpointB = c(0, 0.5),
                               blim = 0.3,
                               evalBlim = TRUE,
                               dteuler = 1/4,
                               priorlogn = c(log(2) - 0.5^2/2, 0.5, 1),
                               priorlogr = c(0, 0, 0),
                               priorlogbkfrac = c(0, 0, 0),
                               priorlogsdc = c(log(0.2) - 0.5^2/2, 0.5, 1),
                               priorlogsdb = c(log(0.1) - 0.5^2/2, 0.5, 1),
                               priorlogsdf = c(0, 0, 0),
                               priorlogalpha = c(0, 0, 0),
                               priorlogbeta = c(0, 0, 0),
                               assessmentInterval = set.$assessmentInterval,
                               manstartdY = 0,
                               maxCV = 10,
                               reportmode = NA,
                               nonconvHCR = NULL,
                               set. = check_set(),
                               env = NULL,
                               dbg = 0){

    if(!requireNamespace("spict", quietly = TRUE))
        stop("The 'spict' package is required for this function. ",
             "Please install it from GitHub: DTUAqua/spict/spict.", call. = FALSE)

    if(length(breakpointB) != 2)
        stop("'breakpointB' has to be a numeric vector of length two: ",
             "c(lower, trigger).")
    if(is.null(assessmentInterval) || assessmentInterval < 1)
        stop("'assessmentInterval' has to be a positive integer.")

    ## resolve the fallback HCR now, so that the function object travels with
    ## the closure and is available on parallel workers
    ## the name, for messages; nonconvHCR itself becomes the function below
    nonconvHCR <- resolve_fallback(nonconvHCR, set.)
    nonconvName <- hcr_ids(nonconvHCR)

    ## Which spict reportmode to fit with. Reporting every state (0) is slow,
    ## and the released spict refuses to run a management scenario on anything
    ## else; the iamse branch lifts that restriction. Resolve once here rather
    ## than per assessment. See spict_reportmode1_ok().
    if(length(reportmode) != 1 ||
       !(is.na(reportmode) || (is.numeric(reportmode) && reportmode %in% c(0, 1))))
        stop("'reportmode' has to be 0, 1, or NA to detect it automatically.")
    if(is.na(reportmode)){
        reportmode <- if(spict_reportmode1_ok()) 1L else 0L
    }else{
        reportmode <- as.integer(reportmode)
        if(reportmode == 1L && !spict_reportmode1_ok())
            warning("reportmode = 1 was requested, but the installed spict ",
                    "cannot run a management scenario on a reportmode 1 fit, so ",
                    "every advice year will fall back to '", nonconvName,
                    "'. Install the iamse branch of spict, or use ",
                    "reportmode = 0.")
    }

    frc <- if(is.null(fractiles$catch)) 0.5 else fractiles$catch
    frff <- if(is.null(fractiles$ffmsy)) 0.5 else fractiles$ffmsy
    frbb <- if(is.null(fractiles$bbmsy)) 0.5 else fractiles$bbmsy

    templati <- local({

        id <- id
        bblim <- breakpointB[1]
        bbtrigger <- breakpointB[2]
        blim <- blim
        evalBlim <- evalBlim
        frac.c <- frc
        frac.ffmsy <- frff
        frac.bbmsy <- frbb
        nonconvHCR <- nonconvHCR
        dteuler <- dteuler
        priors <- list(logn = priorlogn, logr = priorlogr,
                       logbkfrac = priorlogbkfrac, logsdc = priorlogsdc,
                       logsdb = priorlogsdb, logsdf = priorlogsdf,
                       logalpha = priorlogalpha, logbeta = priorlogbeta)
        assessmentInterval <- assessmentInterval
        manstartdY <- manstartdY
        maxCV <- maxCV
        reportmode <- reportmode
        dbg <- dbg

        ## helper: one estimate + sd pair, NA if not available
        getpar2 <- function(nm, fit, nms){
            v <- try(spict::get.par(nm, fit, exp = TRUE)[, c(2,4)], silent = TRUE)
            if(!inherits(v, "try-error") && all(is.numeric(v)) && length(v) == 2){
                v <- round(as.numeric(v), 2)
            }else v <- c(NA_real_, NA_real_)
            names(v) <- nms
            v
        }

        ## P(B > bmsyfrac * Bmsy).  Uses the scalar logBpBmsy (B/Bmsy at the
        ## start of the management period) rather than the logBBmsy time
        ## series, which is not reported for every report mode.
        prob.above <- function(fit, bmsyfrac, par = "logBpBmsy"){
            lBBmsy <- spict::get.par(par, fit, exp = FALSE)
            1 - stats::pnorm(log(bmsyfrac), lBBmsy[2], sd = lBBmsy[4])
        }

        getAnnualCatch <- function(fit){
            b <- spict::get.par("logB", fit, exp = TRUE)[, 2]
            f <- spict::get.par("logF", fit, exp = TRUE)[, 2]
            data.frame(spict::annual(fit$inp$time, b * f * fit$inp$dteuler, sum))
        }

        get.tac.multi.year <- function(fit, manintervals, tacs = NULL,
                                       verbose = FALSE){

            ## full management period
            maninterval <- range(unlist(lapply(manintervals, range)))

            tacs.out <- rep(NA_real_, length(manintervals))
            names(tacs.out) <- lapply(manintervals, min)

            ## ICES technical guidelines (May 2025): if the biomass at the
            ## start of the management period is below Blim, the advice is zero
            if(evalBlim){
                probi <- tryCatch(prob.above(fit, bmsyfrac = blim),
                                  error = function(e)
                                      stop("prob.above() failed: ",
                                           conditionMessage(e)))
                if(probi <= 0.5){
                    tacs.out[] <- 0
                    return(tacs.out)
                }
            }

            ## intermediate period: assume the last preceding TAC is taken
            ## (in the first projection year that is last year's catch)
            cpred <- try(spict::get.par("logCpred", fit, exp = TRUE),
                         silent = TRUE)
            if(inherits(cpred, "try-error"))
                stop("Could not extract logCpred from the fit.")
            if(length(fit$inp$timeCpred) != nrow(cpred))
                stop("logCpred has ", nrow(cpred), " rows but the fit has ",
                     length(fit$inp$timeCpred), " prediction times. ",
                     "Was the assessment run with reportmode > 0?")
            rownames(cpred) <- fit$inp$timeCpred

            intTime <- fit$inp$timerangeObs[2]:(min(manintervals[[1]]) - 1)
            if(is.null(tacs)){
                intC <- as.numeric(cpred[which(fit$inp$timeCpred %in% (intTime - 1)), 1])
            }else{
                indi <- grep("TAC", colnames(tacs))
                intC <- tacs[nrow(tacs), max(indi)]
            }
            intList <- list(timeC = intTime,
                            ## a catch of 0 would be dropped and a catch < 1
                            ## can make the retape fail
                            obsC = intC + 1,
                            dtc = rep(1, length(intTime)))

            fit.tmp <- tryCatch({
                spict::add.man.scenario(fit,
                                        maninterval = maninterval,
                                        fractiles = list(catch = frac.c,
                                                         ffmsy = frac.ffmsy,
                                                         bbmsy = frac.bbmsy),
                                        breakpointB = c(bblim, bbtrigger),
                                        intermediatePeriodCatchList = intList,
                                        verbose = verbose)
            }, error = function(e)
                stop("add.man.scenario() failed: ", conditionMessage(e)))

            ## one TAC per year of a multi-annual management period
            cpred <- getAnnualCatch(fit.tmp$man[[1]])
            indi <- which(cpred$anntime %in% sapply(manintervals, min))
            if(length(indi) != length(manintervals))
                stop("The management scenario returned ", length(indi),
                     " annual catches for ", length(manintervals),
                     " management years.")
            tacs.out[] <- cpred$annvec[indi]
            return(tacs.out)
        }


        function(obs, tacs = NULL, pars = NULL){

            ny <- length(obs$obsC)
            nyE <- length(obs$obsE)

            ## SPiCT input: catch plus a CPUE index derived from catch/effort
            inp <- list(obsC = obs$obsC,
                        timeC = obs$timeC,
                        obsI = obs$obsC[(ny - nyE + 1):ny] / obs$obsE,
                        timeI = obs$timeE + 0.5)
            inp$dteuler <- dteuler
            inp <- spict::check.inp(inp)

            ## intermediate year + management period (assumes annual catches)
            assessInt <- assessmentInterval
            manstart <- inp$timeC[length(inp$timeC)] + 1 + manstartdY
            inp$maninterval <- c(manstart, manstart + assessInt)
            inp$maneval <- max(inp$maninterval)
            if(diff(inp$maninterval) > 1){
                manintervals <- lapply(seq_len(diff(inp$maninterval)),
                                       function(x) c(inp$maninterval[1] + x - 1,
                                                     inp$maninterval[1] + x))
            }else{
                manintervals <- list(inp$maninterval)
            }

            for(nm in names(priors)) inp$priors[[nm]] <- priors[[nm]]

            if(is.list(inp$obsI) && length(inp$obsI) != 0)
                nis <- length(inp$obsI) else nis <- 1

            ## see the Report mode section and spict_reportmode1_ok()
            inp$reportmode <- reportmode

            fit <- tryCatch(spict::fit.spict(inp, verbose = FALSE),
                            error = function(e){
                                message("fit.spict() failed: ",
                                        conditionMessage(e))
                                NULL
                            })

            if(dbg > 1) browser()

            ## ---- convergence ------------------------------------------
            bad <- is.null(fit) || inherits(fit, "try-error") ||
                is.null(fit$opt$convergence) || is.na(fit$opt$convergence) ||
                fit$opt$convergence != 0 || any(is.infinite(fit$sd))
            if(!bad){
                need <- try(c(spict::get.par("logFm", fit, exp = TRUE)[2],
                              spict::get.par("logFmsy", fit, exp = TRUE)[2],
                              spict::get.par("logBmsy", fit, exp = TRUE)[2],
                              spict::get.par("logFpFmsynotS", fit),
                              spict::get.par("logBpBmsy", fit),
                              spict::get.par("logFmFmsynotS", fit),
                              spict::get.par("logBmBmsy", fit)), silent = TRUE)
                bad <- inherits(need, "try-error") || anyNA(need)
            }
            if(!bad){
                for(nm in c("logK", "logm")){
                    cv <- try(spict::get.par(nm, fit, exp = TRUE), silent = TRUE)
                    if(inherits(cv, "try-error")){ bad <- TRUE; break }
                    cv <- as.numeric(cv)
                    if(length(cv) < 5 || any(is.na(cv[5])) || any(cv[5] > maxCV)){
                        bad <- TRUE; break
                    }
                }
            }
            if(bad) return(nonconvHCR(inp, tacs, pars))

            ## ---- advice ------------------------------------------------
            tac <- tryCatch({
                get.tac.multi.year(fit, manintervals, tacs = tacs,
                                   verbose = FALSE)
            }, error = function(e){
                message("get.tac.multi.year() failed: ", conditionMessage(e))
                NULL
            })
            if(is.null(tac) || inherits(tac, "try-error") || anyNA(tac))
                return(nonconvHCR(inp, tacs, pars))

            ## ---- estimates recorded alongside the advice ---------------
            sdi <- try(spict::get.par("logsdi", fit, exp = TRUE)[, c(2,4)],
                       silent = TRUE)
            if(!inherits(sdi, "try-error") && all(is.numeric(sdi))){
                sdi <- as.numeric(t(round(sdi, 2)))
            }else sdi <- rep(NA_real_, 2 * nis)
            names(sdi) <- paste0(rep(c("sdi.est","sdi.sd"), nis),
                                 rep(1:nis, each = 2))

            quantstmp <- c(getpar2("logFmFmsynotS", fit, c("fmfmsy.est","fmfmsy.sd")),
                           getpar2("logBpBmsy", fit, c("bpbmsy.est","bpbmsy.sd")),
                           getpar2("logCp", fit, c("cp.est","cp.sd")),
                           getpar2("logFmsy", fit, c("fmsy.est","fmsy.sd")),
                           getpar2("logBmsy", fit, c("bmsy.est","bmsy.sd")),
                           getpar2("logsdb", fit, c("sdb.est","sdb.sd")),
                           sdi,
                           getpar2("logsdf", fit, c("sdf.est","sdf.sd")),
                           getpar2("logsdc", fit, c("sdc.est","sdc.sd")),
                           getpar2("logBmBmsy", fit, c("bmbmsy.est","bmbmsy.sd")),
                           getpar2("logn", fit, c("n.est","n.sd")),
                           getpar2("logK", fit, c("K.est","K.sd")),
                           getpar2("logm", fit, c("m.est","m.sd")))

            names(tac) <- paste0("TAC", seq_along(tac))
            tactmp <- data.frame(t(tac), id = id, hitSC = NA,
                                 red = NA, barID = NA, sd = NA, conv = TRUE)
            tactmp <- data.frame(c(tactmp, quantstmp,
                                   indBref = NA, bmID = NA,
                                   assessInt = assessInt,
                                   medbpbref = NA, bpbref = NA,
                                   rwF = NA))

            if(is.null(tacs)) tacs <- tactmp else tacs <- rbind(tacs, tactmp)
            return(tacs)
        }
    })

    new_hcr(templati, id = id, type = "tac", env = env)
}
