#' @name get_sam_targets
#'
#' @title Extract annual conditioning targets from a SAM fit
#'
#' @description Pulls the quantities the operating model is conditioned on
#'   out of a fitted SAM assessment (package `stockassessment`), aligned with
#'   the operating model's historic period: the **last** `dat$ny` years of
#'   the assessment.
#'
#' @details The spawning stock biomass of SAM refers to the start of the
#'   year (with the fractions of mortality before spawning of the
#'   assessment); the operating model's counterpart is `ssbs` of
#'   [sim_hist()]. SAM's recruitment is the number at its youngest age
#'   (`minAge`) at the start of the year, so the recruits of year `t` of the
#'   operating model (age 0) correspond to SAM's recruitment of year
#'   `t + minAge`; the last `minAge` years have none.
#'
#'   The process error on survival is the difference between SAM's log
#'   numbers at age and those predicted from the year before,
#'   \eqn{\log N_{a-1,y-1} - F_{a-1,y-1} - M_{a-1,y-1}} (in the plus group with
#'   the survivors of the group itself). As SAM's numbers are smoothed
#'   estimates, it varies less than its estimated standard deviation.
#'
#' @param fit a fitted SAM object (class `sam`)
#' @param dat stock data list, as returned by [check_dat()]
#' @param verbose print messages about the alignment
#'
#' @return A list with, for the `dat$ny` historic years: `years`, `ssb` and
#'   its 95% confidence interval `ssb.ci`, `faa` (F at age, years x ages),
#'   `fmax` (the largest F at age), `fbar`, `catch` (`NA` where SAM has no
#'   estimate), `logR` (log recruitment aligned with the operating model's
#'   recruits), `logNdev` (years x ages, the process error on survival, see
#'   Details; `NA` for the youngest age and the first assessment year);
#'   `sdN` (its estimated standard deviation per age, `NA` for the youngest),
#'   `bias.corN` (`1` if SAM's survival is unbiased in the mean, `0` in the
#'   median, its default), `plus` (whether the oldest age is a plus group);
#'   and `ages`, `nya` (number of assessment years) and `sdf`
#'   (the standard deviation of SAM's random walk of log F).
#'
#' @seealso [condition_on_sam()]
#'
#' @export
get_sam_targets <- function(fit, dat, verbose = TRUE){

    if(!requireNamespace("stockassessment", quietly = TRUE))
        stop("Package 'stockassessment' is required. Install it with pak::pak(\"fishfollower/SAM/stockassessment\").")
    if(!inherits(fit, "sam")) stop("'fit' is not a fitted SAM object (class 'sam').")

    tab <- function(x) {
        x <- as.matrix(x)
        list(yr = as.numeric(rownames(x)), x = x)
    }
    ssbt <- tab(stockassessment::ssbtable(fit))
    yrsA <- ssbt$yr
    nya <- length(yrsA)
    ny <- dat$ny
    if(ny > nya)
        stop(paste0("dat$ny (", ny, ") is larger than the number of years in ",
                    "the SAM fit (", nya, "). Shorten the historic period ",
                    "of the operating model."))
    years <- yrsA[(nya - ny + 1):nya]
    if(verbose && ny < nya)
        message("Aligning the ", ny, " historic years of the operating model ",
                "with the last ", ny, " of the ", nya,
                " assessment years (", years[1], "-", years[ny], ").")

    at <- function(t, col = 1) as.numeric(t$x[match(years, t$yr), col])

    faa <- as.matrix(stockassessment::faytable(fit))
    ages <- as.numeric(colnames(faa))
    if(any(is.na(ages))) ages <- seq(fit$data$minAge, length.out = ncol(faa))
    faa <- faa[match(years, as.numeric(rownames(faa))), , drop = FALSE]
    if(any(!is.finite(faa))) stop("SAM's F at age is missing for some of the years.")

    rect <- tab(stockassessment::rectable(fit))
    logR <- log(as.numeric(rect$x[match(years + min(ages), rect$yr), 1]))

    surv <- sam_survival(fit)
    logNdev <- surv$logNdev[match(years, yrsA), , drop = FALSE]

    catch <- try(tab(stockassessment::catchtable(fit)), silent = TRUE)
    catch <- if(inherits(catch, "try-error")) rep(NA_real_, ny) else at(catch)

    sdf <- exp(mean(fit$pl$logSdLogFsta))

    list(years = years, nya = nya, ages = ages,
         ssb = at(ssbt),
         ssb.ci = cbind(lo = at(ssbt, 2), up = at(ssbt, 3)),
         faa = faa, fmax = apply(faa, 1, max),
         fbar = at(tab(stockassessment::fbartable(fit))),
         catch = catch, logR = logR, sdf = sdf,
         logNdev = logNdev, sdN = surv$sdN, bias.corN = surv$bias.cor,
         plus = surv$plus)
}


## The process error on survival of a SAM fit, all assessment years x ages
## (see get_sam_targets())
sam_survival <- function(fit){
    logN <- t(fit$pl$logN)
    na <- ncol(logN)
    ny <- nrow(logN)
    faa <- unname(as.matrix(stockassessment::faytable(fit)))[seq_len(ny), , drop = FALSE]
    M <- unname(as.matrix(fit$data$natMor))[seq_len(ny), , drop = FALSE]
    surv <- logN - faa - M          ## log survivors at the end of the year
    plus <- isTRUE(fit$conf$maxAgePlusGroup[1] == 1)
    dev <- matrix(NA_real_, ny, na)
    if(ny > 1 && na > 1){
        pred <- surv[-ny, -na, drop = FALSE]
        if(plus)
            pred[, na - 1] <- log(exp(pred[, na - 1]) + exp(surv[-ny, na]))
        dev[-1, -1] <- logN[-1, -1] - pred
    }
    sdN <- exp(fit$pl$logSdLogN)[fit$conf$keyVarLogN + 1]
    sdN[1] <- NA                    ## recruitment
    ## the assumption about the ages above the youngest (0 median, 1 mean)
    bc <- fit$conf$logNMeanAssumption
    list(logNdev = dev, sdN = sdN,
         bias.cor = if(length(bc) > 1 && isTRUE(bc[2] == 1)) 1 else 0,
         plus = plus)
}


#' Process error on survival of an assessment as noise on the numbers
#'
#' @description `surv_noise()` puts the process error on survival of an
#'   assessment ([get_sam_targets()]) onto the ages of the operating model.
#'
#' @details The operating model's ages count from birth. At the start of
#'   the year, when the noise applies (`n_errs()`), they are the ages of the
#'   assessment if the stock spawns in season 1, and one less if it spawns
#'   later in the year. Ages up to the assessment's youngest have no process
#'   error (its numbers are the recruitment), ages above its oldest get that
#'   of the oldest. Nor does the first assessment year.
#'
#' @param obs targets, see [get_sam_targets()]
#' @param dat stock data list
#'
#' @return A list with `eN`, the noise of the history (`dat$ny` x ages 0 to
#'   `amax`, natural scale), and `noise`, the setting of `set$noise$time$N`
#'   that continues it in the projection: the estimated `sd` per age,
#'   `rho = 0`, `bias.cor`, and `cor`, which is 1 between the ages in the
#'   assessment's plus group.
#'
#' @keywords internal
surv_noise <- function(obs, dat){
    late <- dat$ns > 1 && which.max(dat$spawning) > 1
    age <- 0:dat$amax + late
    col <- match(pmin(age, max(obs$ages)), obs$ages)
    none <- age <= min(obs$ages)
    col[none] <- 1
    eN <- exp(obs$logNdev[, col, drop = FALSE])
    eN[, none] <- 1
    eN[!is.finite(eN)] <- 1
    dimnames(eN) <- NULL
    sd <- obs$sdN[col]
    sd[none] <- 0
    cor <- diag(length(age))
    if(isTRUE(obs$plus)){
        pl <- which(age >= max(obs$ages) & !none)
        cor[pl, pl] <- 1
    }
    list(eN = eN, noise = list(sd = sd, rho = 0, bias.cor = obs$bias.corN,
                               cor = cor))
}


#' @name faa_sel
#'
#' @title Selectivity of the operating model from an assessment's F at age
#'
#' @description Converts the F at age of an age-based assessment (SAM,
#'   smsR) into the selectivity of the operating model (ages below the
#'   assessment's youngest age: 0; above its oldest: the oldest).
#'
#' @details In the history, the operating model's F of an age-season group
#'   is the annual F divided by the number of seasons times the selectivity
#'   (`dat$FM` is the annual F spread evenly, see [run_mse()]). The
#'   selectivity is scaled so that its mean over the seasons is 1 at the most
#'   selected age, i.e. the annual F is that of the most selected age.
#'
#'   Annual F at age (`faas = NULL`): every age-season group of an age gets
#'   the F at age relative to the largest. Seasonal F at age (`faas`, for an
#'   assessment with the operating model's seasons): the group of age `a` in
#'   calendar season `s` (`dat$as2c`) gets `ns * F[a, s] / max_a sum_s F[a,
#'   s]`, so that the operating model's F at age and season is the
#'   assessment's; values above 1 are possible (an age fished in one
#'   season only).
#'
#' @param faa F at age, years x ages (from [get_sam_targets()] or
#'   [get_smsr_targets()])
#' @param ages the ages of the columns of `faa`
#' @param dat stock data list
#' @param mean logical; one selectivity, averaged over the years
#' @param faas optional seasonal F at age, years x ages x seasons (`faas` of
#'   [get_smsr_targets()]), with `dat$ns` seasons
#'
#' @return A list of selectivity vectors in age-season order, one per row
#'   of `faa` (or one with `mean = TRUE`).
#'
#' @keywords internal
faa_sel <- function(faa, ages, dat, mean = FALSE, faas = NULL){
    omage <- dat$as2a - 1
    col <- match(pmin(pmax(omage, min(ages)), max(ages)), ages)
    if(any(is.na(col))) stop("The ages of the assessment are not consecutive.")
    ns <- dat$ns
    if(!is.null(faas) && dim(faas)[3] != ns)
        stop("The seasonal F at age has ", dim(faas)[3], " seasons, the operating model ", ns, ".")
    ## the age of each group within its growth-type group, for the mean over
    ## the seasons of an age
    agrp <- paste(rep(seq_len(n_gtg(dat$as2a, dat$asmax)), each = dat$asmax),
                  dat$as2a[seq_len(dat$asmax)])
    norm <- function(s) s / max(stats::ave(s, agrp))
    cs <- as2c_of(dat)
    sel <- lapply(seq_len(nrow(faa)), function(y){
        s <- if(is.null(faas)) as.numeric(faa[y, col])
             else faas[cbind(y, col, cs)]
        s[omage < min(ages)] <- 0
        norm(s)
    })
    if(mean) sel <- list(norm(Reduce(`+`, sel) / length(sel)))
    sel
}


#' @name condition_on_sam
#'
#' @title Condition an operating model on a SAM assessment
#'
#' @description Finds the historic fishing mortality, and the recruitment
#'   deviations, with which the spawning stock biomass and the recruitment
#'   of the `iamse` operating model follow a fitted SAM assessment (package
#'   `stockassessment`). The selectivity of each year can be taken from
#'   SAM's F at age. Life history (growth, weight, maturity, natural
#'   mortality) stays that of `dat`.
#'
#' @details The fit uses the same machinery as [condition_on_spict()]
#'   (`RTMB` and [sim_hist()]). The spawning stock biomass at the start of
#'   the year is fitted on the log scale, by its **shape** (both series
#'   minus their log mean), because the units and the absolute level of the
#'   two models differ; `rescale.R0 = TRUE` then sets the level by scaling
#'   `dat$R0`. The shape alone does not pin down the level of fishing
#'   mortality (a higher F with more recruitment fits about as well), so SAM's
#'   fishing mortality is fitted as well: the operating model's F is the F
#'   of the fully selected age, and with SAM's selectivity its counterpart is
#'   SAM's largest F at age (`sdFobs`). The log fishing mortality also
#'   follows a random walk with SAM's standard deviation.
#'
#'   With `rec = TRUE`, the recruitment deviations of each year are
#'   estimated too, with a normal prior on the log scale (sd `sdR`), and
#'   the shape of the operating model's recruitment is fitted to SAM's
#'   (recruits of year `t` are SAM's recruitment at its youngest age in
#'   year `t + minAge`). They are returned in `errs`, so that [run_mse()]
#'   reproduces the conditioned history. Their average level cannot be told
#'   apart from `R0`: the deviations are centred at 1, and the scaled `R0`
#'   takes up the average recruitment of the history.
#'
#'   With `survival = TRUE`, the process error on survival that SAM
#'   estimated for each year and age ([get_sam_targets()]) is applied to the
#'   operating model's numbers at age (`errs$time$eN`), the same in all
#'   replicates, so that its cohorts gain and lose the fish that SAM's do.
#'   Set `set$noise$time$N <- res$noiseN` afterwards for random process error
#'   with SAM's estimated standard deviation in the projection and the
#'   reference points.
#'
#'   Not transferred: SAM's natural mortality, weights and maturity at
#'   age; the catch is not fitted and serves
#'   as a diagnostic, like in [condition_on_spict()]. The catch weight
#'   `dat$weightF` stays that of the selectivity of `dat`.
#'
#'   Use the result like that of [condition_on_spict()]:
#'
#'   \preformatted{
#'   res <- condition_on_sam(dat, set, fit, nrep = set$nrep, survival = TRUE)
#'   set$noise$time$N <- res$noiseN        ## only with survival = TRUE
#'   dat <- est_ref_levels(res$dat, set)   ## sel and R0 have changed
#'   set$noise$time$F <- c(0, 0, 1)
#'   set$errs <- res$errs
#'   mse <- run_mse(dat, set, fest = res$FM)
#'   }
#'
#' @param dat stock data list, as returned by [check_dat()]; reference
#'   points are not needed
#' @param set settings list, as returned by [check_set()]
#' @param fit a fitted SAM object
#' @param nrep number of replicates. `nrep = 1` (default) uses noise-free
#'   deviations; `nrep > 1` draws one set of deviations per replicate and
#'   returns them in `errs`.
#' @param method `"rw"` (default): one fishing mortality per year,
#'   penalised by a random walk; `"scale"`: SAM's largest F at age times one
#'   estimated factor.
#' @param sel `"year"` (default): the selectivity of every year from SAM's
#'   F at age (`dat$sel` becomes a list with one element per year, so
#'   [est_ref_levels()] computes reference points per year); `"mean"`: their
#'   average; `"none"`: keep `dat$sel`.
#' @param rec logical; estimate the recruitment deviations (default
#'   `TRUE`)
#' @param survival logical; apply the process error on survival that SAM
#'   estimated to the numbers at age of the history (default `FALSE`), see
#'   Details
#' @param shape logical; fit the spawning stock biomass by its shape
#'   (default `TRUE`) and set its level with `rescale.R0`. `FALSE` fits the
#'   absolute spawning stock biomass, for an operating model in the units of
#'   the assessment (weight at age and recruitment on its scale), and does
#'   not rescale `R0`. Use it when the level cannot be set by scaling `R0`,
#'   e.g. with a hockey stick, below whose breakpoint recruitment and
#'   spawning stock biomass scale together, so that the shape alone does
#'   not determine the level.
#' @param rescale.R0 logical; scale `dat$R0` so that the spawning stock
#'   biomass matches SAM's in level, not only in shape (default `TRUE`;
#'   ignored with `shape = FALSE`). Exact for stock-recruitment
#'   relationships parameterised by steepness and `R0`.
#' @param sdB standard deviation of the fit of the log spawning stock
#'   biomass
#' @param sdF standard deviation of the random walk of log fishing
#'   mortality; default: SAM's (`logSdLogFsta`)
#' @param sdF1 standard deviation of the prior of the first year's log
#'   fishing mortality, centred at SAM's
#' @param sdFobs standard deviation of the fit of the log fishing mortality
#'   to SAM's largest F at age (`method = "rw"`); `NULL` fits only the
#'   biomass
#' @param sdRobs standard deviation of the fit of the log recruitment
#' @param sdR standard deviation of the prior of the log recruitment
#'   deviations; default: `set$noise$time$R[1]`, or 0.6 if that is 0
#' @param est.sdB,maxtries,gr.tol see [condition_on_spict()]
#' @param verbose print progress
#'
#' @return An object of class `iamse.cond.sam` (and `iamse.cond.age`,
#'   `iamse.cond`): a list
#'   with `FM` (`nrep x dat$ny` annual fishing mortality, for the `fest`
#'   argument of [run_mse()]), `errs` (for `set$errs`), `ssbs` (spawning
#'   stock biomass at the start of the year), `ssb`, `esb`, `cw`, `rec`
#'   (`nrep x dat$ny`), `obs` (see [get_sam_targets()]), `conv`, `dat`
#'   (with the new `sel`, `R0`, `fixProcs = TRUE` and without `ref`), `fac`
#'   (the factor applied to `R0`), `seed` and, with `survival = TRUE`,
#'   `noiseN` (for `set$noise$time$N`).
#'
#' @seealso [get_sam_targets()], [condition_on_spict()],
#'   [plot_iamse_conditioning()]
#'
#' @export
condition_on_sam <- function(dat, set = NULL, fit, nrep = 1,
                             method = c("rw", "scale"),
                             sel = c("year", "mean", "none"),
                             rec = TRUE, shape = TRUE, rescale.R0 = TRUE,
                             survival = FALSE,
                             sdB = 0.1, sdF = NULL, sdF1 = 0.5,
                             sdFobs = 0.1, sdRobs = 0.2, sdR = NULL,
                             est.sdB = FALSE, maxtries = 3, gr.tol = 1e-3,
                             verbose = TRUE){

    if(!requireNamespace("RTMB", quietly = TRUE))
        stop("Package 'RTMB' is required for condition_on_sam(). Please install it.")
    method <- match.arg(method)
    sel <- match.arg(sel)
    if(is.null(set)) set <- check_set()

    obs <- get_sam_targets(fit, dat, verbose = verbose)

    cond_age(dat, set, obs, model = "SAM", nrep = nrep, method = method,
             sel = sel, rec = rec, shape = shape, rescale.R0 = rescale.R0,
             survival = survival, sdB = sdB,
             sdF = sdF, sdF1 = sdF1, sdFobs = sdFobs, sdRobs = sdRobs,
             sdR = sdR, est.sdB = est.sdB, maxtries = maxtries,
             gr.tol = gr.tol, verbose = verbose)
}


#' @name cond_age
#'
#' @title Condition an operating model on the targets of an age-based
#'   assessment
#'
#' @description The core shared by [condition_on_sam()] and
#'   [condition_on_smsr()]: selectivity from the assessment's F at age, fit
#'   of the spawning stock biomass at the start of the year (shape), of the
#'   largest F at age and of the recruitment with [cond_fit()], and the
#'   level by scaling `R0`.
#'
#' @param obs targets, as returned by [get_sam_targets()] or
#'   [get_smsr_targets()]
#' @param model name of the assessment model, for messages and printing
#' @param seasonal logical; selectivity from the seasonal F at age of the
#'   assessment (`obs$faas`), see [faa_sel()]
#' @inheritParams condition_on_sam
#'
#' @return An object of class `iamse.cond.<model>`, `iamse.cond.age` and
#'   `iamse.cond`, see [condition_on_sam()].
#'
#' @keywords internal
cond_age <- function(dat, set, obs, model, nrep = 1,
                     method = "rw", sel = "year", rec = TRUE,
                     shape = TRUE, rescale.R0 = TRUE, seasonal = FALSE,
                     survival = FALSE, sdB = 0.1, sdF = NULL, sdF1 = 0.5,
                     sdFobs = 0.1, sdRobs = 0.2, sdR = NULL,
                     est.sdB = FALSE, maxtries = 3, gr.tol = 1e-3,
                     verbose = TRUE){

    ny <- dat$ny
    if(is.null(sdF)) sdF <- obs$sdf
    if(!is.finite(sdF) || sdF <= 0)
        stop("Could not take a random walk standard deviation from the ", model, " fit. Please supply 'sdF'.")
    if(is.null(sdR)){
        sdR <- set$noise$time$R[1]
        if(!isTRUE(sdR > 0)) sdR <- 0.6
    }
    if(isTRUE(set$noise$time$F[1] > 0))
        warning("set$noise$time$F[1] is ", signif(set$noise$time$F[1], 3),
                ". The historic fishing mortality returned here is already ",
                "conditioned on the assessment; set set$noise$time$F <- c(0, 0, 1) ",
                "before run_mse() to avoid adding further noise on top of it.")

    ## ---- selectivity from the assessment -----------------------------------------
    if(sel != "none"){
        if(length(dat$sel) > ny && verbose)
            message("dat$sel of the projection years (add_future()) is replaced by the selectivity of ", model, ".")
        dat$sel <- faa_sel(obs$faa, obs$ages, dat, mean = sel == "mean",
                           faas = if(seasonal) obs$faas)
        dat$fixProcs <- TRUE
    }
    if(!is.null(dat$ref)){
        dat$ref <- NULL
        if(verbose) message("dat$ref removed: re-estimate the reference points with est_ref_levels().")
    }

    check_cond_dims(dat)

    logRobs <- if(rec) obs$logR else NULL
    if(rec && sum(is.finite(logRobs)) < 2){
        warning("Fewer than two recruitments of the ", model, " fit fall into the historic period; recruitment is not fitted.")
        logRobs <- NULL
    }

    ## process error on survival of the assessment
    surv <- NULL
    if(survival){
        if(is.null(obs$logNdev))
            stop("The ", model, " fit has no process error on survival (survival = TRUE).")
        surv <- surv_noise(obs, dat)
    }

    fitc <- cond_fit(dat, set, nrep = nrep, logObs = log(obs$ssb),
                     what = "ssbs", scale = 1, shape = shape,
                     logF0 = log(pmax(obs$fmax, 1e-6)), method = method,
                     sdB = sdB, sdF = sdF, sdF1 = sdF1, est.sdB = est.sdB,
                     maxtries = maxtries, gr.tol = gr.tol,
                     logRobs = logRobs, sdRobs = sdRobs, sdR = sdR,
                     logFobs = if(is.null(sdFobs)) NULL else log(pmax(obs$fmax, 1e-6)),
                     sdFobs = if(is.null(sdFobs)) 0.1 else sdFobs,
                     eN = surv$eN,
                     verbose = verbose)

    ## ---- level: scale R0 ------------------------------------------------
    fac <- 1
    if(!shape) rescale.R0 <- FALSE
    if(rescale.R0){
        med <- apply(fitc$ssbs, 2, stats::median)
        fac <- exp(mean(log(obs$ssb)) - mean(log(med)))
        dat$R0 <- dat$R0 * fac
        ## re-run the history with the new R0 (exactly fac times the old
        ## one if the stock-recruitment relationship scales with R0)
        for(i in seq_len(nrep)){
            pre <- prep_hist(dat, set, list(time = fitc$errs$time[[i]],
                                            rep = fitc$errs$rep[[i]]))
            sim <- sim_hist(pre, fitc$FM[i, ])
            for(nm in c("esb", "cw", "ssb", "ssbs", "rec")) fitc[[nm]][i, ] <- sim[[nm]]
        }
        lin <- exp(mean(log(apply(fitc$ssbs, 2, stats::median))) - mean(log(obs$ssb)))
        if(verbose)
            message("dat$R0 scaled by ", signif(fac, 4), " to match the level of the spawning stock biomass of ", model,
                    if(abs(log(lin)) > 0.01) paste0(" (remaining ratio ", signif(lin, 3),
                                                    ": the stock-recruitment relationship does not scale with R0)") else "",
                    ".")
    }

    dat <- set_start_year(dat, obs$years[1], verbose)
    res <- list(model = model, FM = fitc$FM, errs = fitc$errs, esb = fitc$esb, cw = fitc$cw,
                ssb = fitc$ssb, ssbs = fitc$ssbs, rec = fitc$rec,
                obs = obs, conv = fitc$conv, dat = dat,
                method = method, sel = sel, rec.fitted = !is.null(logRobs), shape = shape,
                seasonal = seasonal, survival = survival,
                sdF = sdF, fac = fac, rescale.R0 = rescale.R0,
                seed = fitc$seed)
    if(survival) res$noiseN <- surv$noise
    class(res) <- c(paste0("iamse.cond.", tolower(model)), "iamse.cond.age",
                    "iamse.cond", "list")
    res
}


#' @rdname print.iamse.cond
#' @export
print.iamse.cond.age <- function(x, ...){
    ny <- ncol(x$FM)
    med <- function(m) apply(m, 2, stats::median)
    shp <- function(a) a - mean(a, na.rm = TRUE)
    rmse <- function(a, b){
        ok <- is.finite(a) & is.finite(b)
        sqrt(mean((a[ok] - b[ok])^2))
    }
    model <- if(is.null(x$model)) "SAM" else x$model
    ## "an smsR", "an SS3" (spelled out), but "a SAM"
    art <- if(model %in% c("smsR", "SS3")) "an" else "a"
    cat("Operating model conditioned on", art, model, "assessment\n")
    cat("  replicates        : ", nrow(x$FM), " (all converged)\n", sep = "")
    cat("  historic years    : ", ny, " (", x$obs$years[1], "-",
        x$obs$years[ny], " of ", x$obs$nya, " assessment years)\n", sep = "")
    cat("  method / sel      : ", x$method, " / ", x$sel, "\n", sep = "")
    cat("  F random walk sd  : ", signif(x$sdF, 3), "\n", sep = "")
    if(isTRUE(x$survival))
        cat("  survival          : process error of ", model, "\n", sep = "")
    cat("  fitted   log rmse : SSB, shape ", signif(rmse(shp(log(x$obs$ssb)),
                                                         shp(log(med(x$ssbs)))), 3), "\n", sep = "")
    if(isFALSE(x$shape))
        cat("                      SSB, absolute ", signif(rmse(log(x$obs$ssb),
                                                            log(med(x$ssbs))), 3), "\n", sep = "")
    if(isTRUE(x$rec.fitted)){
        iR <- is.finite(x$obs$logR)
        cat("                      recruitment, shape ",
            signif(rmse(shp(x$obs$logR[iR]), shp(log(med(x$rec))[iR])), 3), "\n", sep = "")
    }
    if(isTRUE(x$rescale.R0)){
        cat("  R0 scaled by      : ", signif(x$fac, 4), "\n", sep = "")
        cat("  unfitted log rmse : catch ", signif(rmse(log(x$obs$catch), log(med(x$cw))), 3),
            "\n", sep = "")
    }
    cat("  F last year       : ", signif(stats::median(x$FM[, ny]), 3),
        " (operating model) vs ", signif(x$obs$fmax[ny], 3),
        " (assessment, largest F at age)\n", sep = "")
    invisible(x)
}


#' @name check_cond_dims
#'
#' @title Check the annual dimensions of a stock list for conditioning
#'
#' @param dat stock data list
#'
#' @return `NULL`, invisibly; stops with an error if a dimension does not
#'   fit.
#'
#' @keywords internal
check_cond_dims <- function(dat){
    ny <- dat$ny
    ns <- dat$ns
    chk <- function(n, what)
        if(!(n %in% c(1, ny)))
            stop(paste0(what, " has length/dimension ", n,
                        ", which is neither 1 nor dat$ny (", ny, ")."))
    if(!inherits(dat$M, "matrix") || ncol(dat$M) != ns)
        stop(paste0("dat$M has to be a matrix with ", ns, " columns."))
    if(nrow(dat$M) < ny)
        stop(paste0("dat$M has ", nrow(dat$M), " rows but dat$ny is ", ny, "."))
    if(!inherits(dat$FM, "matrix") || any(dim(dat$FM) != c(ny, ns)))
        stop(paste0("dat$FM has to be a matrix with dimensions ", ny, " x ", ns, "."))
    chk(length(dat$sel), "dat$sel")
    chk(length(dat$Msel), "dat$Msel")
    if(inherits(dat$weight, "matrix")) chk(ncol(dat$weight), "dat$weight")
    if(inherits(dat$weightF, "matrix")) chk(ncol(dat$weightF), "dat$weightF")
    invisible(NULL)
}
