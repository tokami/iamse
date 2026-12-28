#' @name get_smsr_targets
#'
#' @title Extract annual conditioning targets from an smsR fit
#'
#' @description Pulls the quantities the operating model is conditioned on
#'   out of a fitted smsR assessment (package `smsR`, the seasonal
#'   single-species SMS model), aligned with the operating model's historic
#'   period: the **last** `dat$ny` years of the assessment.
#'
#' @details smsR is seasonal: the annual F at age is the sum of its F at age
#'   over the seasons. Its spawning stock biomass refers to the start of the
#'   year (first season, with the proportions of mortality before spawning
#'   `propM`, `propF` of the assessment); the operating model's counterpart
#'   is `ssbs` of [sim_hist()]. smsR's recruitment is the number at its
#'   youngest age (normally 0) in the season of recruitment, so the recruits
#'   of year `t` of the operating model correspond to smsR's recruitment of
#'   year `t + min(ages)`. smsR's F is not a random walk; `sdf` is the
#'   standard deviation of the year-to-year changes of its log largest F at
#'   age.
#'
#' @param fit a fitted smsR object (class `sms`, from
#'   `smsR::runAssessment()`)
#' @param dat stock data list, as returned by [check_dat()]
#' @param verbose print messages about the alignment
#'
#' @return A list with, for the `dat$ny` historic years: `years`, `ssb` and
#'   its 95% confidence interval `ssb.ci`, `faa` (annual F at age, years x
#'   ages), `fmax` (the largest F at age), `fbar`, `catch` (total catch
#'   biomass estimated by smsR), `faas` (F at age per season, years x ages
#'   x seasons), `logR` (log recruitment aligned with the
#'   operating model's recruits, `NA` where smsR has none); and `ages`,
#'   `nya` (number of assessment years), `nseason` and `sdf`.
#'
#' @seealso [condition_on_smsr()], [get_sam_targets()]
#'
#' @export
get_smsr_targets <- function(fit, dat, verbose = TRUE){

    if(!requireNamespace("smsR", quietly = TRUE))
        stop("Package 'smsR' is required. Install it with pak::pak(\"nissandjac/smsR\").")
    if(!inherits(fit, "sms")) stop("'fit' is not a fitted smsR object (class 'sms').")

    df <- fit$dat
    yrsA <- as.numeric(df$years)
    nya <- length(yrsA)
    ages <- as.numeric(df$age)
    nage <- length(ages)
    nseas <- df$nseason
    ny <- dat$ny
    if(ny > nya)
        stop(paste0("dat$ny (", ny, ") is larger than the number of years in ",
                    "the smsR fit (", nya, "). Shorten the historic period ",
                    "of the operating model."))
    idx <- (nya - ny + 1):nya
    years <- yrsA[idx]
    if(verbose && ny < nya)
        message("Aligning the ", ny, " historic years of the operating model ",
                "with the last ", ny, " of the ", nya,
                " assessment years (", years[1], "-", years[ny], ").")

    ## log-scale estimates and standard errors of the sdreport
    sdr <- summary(fit$reps)
    est <- function(nm) {
        x <- sdr[rownames(sdr) == nm, , drop = FALSE]
        if(nrow(x) == 0) stop("smsR's sdreport has no '", nm, "'.")
        x
    }

    ## spawning stock biomass at the start of the year (nya + 1 values)
    lssb <- est("logSSB")[idx, , drop = FALSE]
    ssb <- exp(lssb[, 1])
    ssb.ci <- cbind(lo = exp(lssb[, 1] - 1.96 * lssb[, 2]),
                    up = exp(lssb[, 1] + 1.96 * lssb[, 2]))

    ## F at age: age fastest, then year, then season; 0 where log F is 0
    lf <- est("logF0")[, 1]
    if(length(lf) != nage * nya * nseas)
        stop("smsR's F at age does not have nage x nyears x nseason values.")
    fs <- exp(lf)
    fs[lf == 0] <- 0
    fa <- array(fs, c(nage, nya, nseas))
    faa <- t(apply(fa, c(1, 2), sum))[idx, , drop = FALSE]
    dimnames(faa) <- list(years, ages)
    faas <- aperm(fa, c(2, 1, 3))[idx, , , drop = FALSE]
    dimnames(faas) <- list(years, ages, seq_len(nseas))
    if(any(!is.finite(faa))) stop("smsR's F at age is missing for some of the years.")
    fmax <- apply(faa, 1, max)

    fbar <- exp(est("logFavg")[idx, 1])
    catch <- exp(est("logCatchtot")[idx, 1])

    ## recruitment: smsR's of year t + min(ages) are the OM's recruits of year t
    lrec <- est("logRec")[, 1]
    logR <- as.numeric(lrec[match(years + min(ages), yrsA)])

    lfm <- log(pmax(fmax, 1e-6))
    sdf <- if(ny > 2) stats::sd(diff(lfm)) else NA_real_

    list(years = years, nya = nya, ages = ages, nseason = nseas,
         ssb = as.numeric(ssb), ssb.ci = ssb.ci,
         faa = faa, faas = faas, fmax = as.numeric(fmax), fbar = as.numeric(fbar),
         catch = as.numeric(catch), logR = logR, sdf = sdf)
}


#' @name condition_on_smsr
#'
#' @title Condition an operating model on an smsR assessment
#'
#' @description Finds the historic fishing mortality, and the recruitment
#'   deviations, with which the spawning stock biomass and the recruitment
#'   of the `iamse` operating model follow a fitted smsR assessment (package
#'   `smsR`, the seasonal stock assessment model SMS). The selectivity of
#'   each year can be taken from smsR's annual F at age. Life history
#'   (growth, weight, maturity, natural mortality) stays that of `dat`.
#'
#' @details This is [condition_on_sam()] with the targets of
#'   [get_smsr_targets()]; see there for the fit. The fitted F is the
#'   largest annual F at age (summed over smsR's seasons); in the history the
#'   operating model spreads the annual F evenly over its seasons, and the
#'   seasonal pattern is in the selectivity: with `seasonal = TRUE` (and as
#'   many seasons as smsR, the calendar of the operating model being smsR's)
#'   each age-season group gets smsR's F of its age and calendar season, so
#'   that the operating model's F at age and season is smsR's (see
#'   [faa_sel()]); otherwise the annual F at age, the same in all seasons.
#'   With the seasonal pattern in the selectivity, leave `dat$Fseason` at 1
#'   (it would apply the pattern twice in the projection). The default `sdF`
#'   is the standard deviation of the year-to-year changes of smsR's log
#'   largest F at age, because smsR's F is not a random walk.
#'
#'   Not transferred: smsR's natural mortality, weights and maturity at age
#'   and its stock-recruitment relationship; the catch is not fitted and
#'   serves as a diagnostic.
#'
#'   \preformatted{
#'   res <- condition_on_smsr(dat, set, fit, nrep = set$nrep)
#'   dat <- est_ref_levels(res$dat, set)   ## sel and R0 have changed
#'   set$noise$time$F <- c(0, 0, 1)
#'   set$errs <- res$errs
#'   mse <- run_mse(dat, set, fest = res$FM)
#'   }
#'
#' @param fit a fitted smsR object (class `sms`, from
#'   `smsR::runAssessment()`)
#' @param sdF standard deviation of the random walk of log fishing
#'   mortality; default: that of smsR's largest F at age (`sdf` of
#'   [get_smsr_targets()])
#' @param seasonal logical; with `sel = "year"` or `"mean"`, the
#'   selectivity per age and season from smsR's seasonal F at age (default
#'   `TRUE`; only if the operating model has smsR's number of seasons)
#' @inheritParams condition_on_sam
#'
#' @return An object of class `iamse.cond.smsr` (and `iamse.cond.age`,
#'   `iamse.cond`), with the elements described in [condition_on_sam()].
#'
#' @seealso [get_smsr_targets()], [condition_on_sam()],
#'   [plot_iamse_conditioning()], [def_hcr_smsr()]
#'
#' @export
condition_on_smsr <- function(dat, set = NULL, fit, nrep = 1,
                              method = c("rw", "scale"),
                              sel = c("year", "mean", "none"),
                              rec = TRUE, shape = TRUE, rescale.R0 = TRUE,
                              seasonal = TRUE,
                              sdB = 0.1, sdF = NULL, sdF1 = 0.5,
                              sdFobs = 0.1, sdRobs = 0.2, sdR = NULL,
                              est.sdB = FALSE, maxtries = 3, gr.tol = 1e-3,
                              verbose = TRUE){

    if(!requireNamespace("RTMB", quietly = TRUE))
        stop("Package 'RTMB' is required for condition_on_smsr(). Please install it.")
    method <- match.arg(method)
    sel <- match.arg(sel)
    if(is.null(set)) set <- check_set()

    obs <- get_smsr_targets(fit, dat, verbose = verbose)
    if(seasonal && obs$nseason != dat$ns){
        if(verbose && obs$nseason > 1)
            message("smsR has ", obs$nseason, " seasons, the operating model ", dat$ns,
                    ": the selectivity is from the annual F at age.")
        seasonal <- FALSE
    }

    cond_age(dat, set, obs, model = "smsR", nrep = nrep, method = method,
             sel = sel, rec = rec, shape = shape, rescale.R0 = rescale.R0,
             seasonal = seasonal, sdB = sdB,
             sdF = sdF, sdF1 = sdF1, sdFobs = sdFobs, sdRobs = sdRobs,
             sdR = sdR, est.sdB = est.sdB, maxtries = maxtries,
             gr.tol = gr.tol, verbose = verbose)
}
