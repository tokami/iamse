## Harvest control rules based on a SPiCT assessment, and what they need
## of the installed spict. spict is a suggested package: every function here
## checks for it.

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
#'   failure). For example, `0.8` corresponds to a 20% reduction. If `NA`,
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
#'   \text{Advice}_y}. Default is `0.8` (maximum 20% decrease).
#' @param upper Numeric upper bound for the stabilisation cap, typically
#'   interpreted as the maximum allowed ratio \eqn{\text{Advice}_{y+1} /
#'   \text{Advice}_y}. Default is `1.2` (maximum 20% increase).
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
    if(isTRUE(cpvec) && !"cpvec" %in% names(formals(spict::get.TAC)))
        stop("cpvec = TRUE needs a spict version whose get.TAC() has the ",
             "argument cpvec (e.g. the 'pubFF' branch of tokami/spict).",
             call. = FALSE)
    ## get.TAC() with the arguments the installed spict knows; the checks
    ## above make sure that only arguments at their defaults are dropped
    getTAC <- function(...){
        a <- list(...)
        keep <- names(a) == "" | names(a) %in% names(formals(spict::get.TAC))
        do.call(spict::get.TAC, a[keep])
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


        ## fit spict
        rwF  <- FALSE
        fit <- try(spict::fit.spict(inp), silent=TRUE)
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
                ann <- spict::annual(timeX,logB)
                ann2 <- ann$anntime[sort(doBy::which.minn(ann$annvec, nyBref))]
                indBref <- which(floor(timeX) %in% ann2)
            }else if(bref == "highest"){
                timeX <- inp$time[inp$indest]
                ann <- spict::annual(timeX,logB)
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


#' Define an ICES-style SPiCT harvest control rule
#'
#' `def_hcr_spict_ices()` defines a harvest control rule that fits a SPiCT
#' assessment to the observations of the current MSE year and derives the TAC
#' with the ICES advice rule for category 1 stocks assessed with a stochastic
#' surplus-production model, following the ICES technical guidelines
#' (May 2025).
#'
#' Relative to [def_hcr_spict()], which calls `spict::get.TAC()`, this rule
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
