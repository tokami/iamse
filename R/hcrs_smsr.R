## Harvest control rule based on an smsR assessment (the SMS model).

#' @name smsr_data
#'
#' @title Input of smsR from the observations of the operating model
#'
#' @description Builds the input list of `smsR::get_TMB_parameters()` from
#'   the observations of the operating model: annual catch numbers at age
#'   (`obsCA`), the survey indices at age (`obsIA`), and the weights,
#'   maturity and natural mortality at age (`WAAc`, `WAAs`, `propMature`,
#'   `obsMAA`). With the seasonal catch at age of the operating model
#'   (`obs$obsCAS`, catches observed per season) and `seasonal = TRUE`, the
#'   model has the seasons of the operating model, with the seasonal
#'   weights, maturity and M (`WAAcS`, `WAAsS`, `propMatureS`, `obsMAAS`);
#'   otherwise it is annual (`nseason = 1`).
#'
#' @details The years are those of the catch at age. Survey observations
#'   outside them (a survey of the current year before the assessment) are
#'   dropped, and so are zero or missing values. The timing of a survey is
#'   its time of the year (`attr(obsIA[[k]], "time")[k]`), which gives its
#'   season and its time within the season.
#'
#'   Ages: the operating model counts age from birth, smsR from the start of
#'   the year, with the recruits entering in `recseason` (the main spawning
#'   season of the operating model). In the seasons before `recseason`, a
#'   fish of age `a` since birth is of age `a + 1` in smsR, so the catch and
#'   the indices of those seasons move up one age (the plus group takes the
#'   last two ages) and age 0 is empty.
#'
#'   Plus group: with `plusgroup`, the catch and index numbers of the ages
#'   from `plusgroup` on are summed (after the move up one age), and the
#'   weights, maturity and M of the plus group are their averages weighted
#'   by the catch numbers (of the season, or of the year in the annual
#'   model), i.e. the catch weight of the plus group is exact, and the other
#'   quantities are exact when the selectivity is flat over the ages of the
#'   plus group; without catch, the plain average. An index of an age without
#'   observation counts as zero in the sum, the plus group is missing only
#'   when all its ages are.
#'
#'   Defaults (each can be overridden by an element of `conf`): the first
#'   age with catch in every year is the youngest age with F (`Fminage`,
#'   `CminageSeason`) and the first age with an index in every year the
#'   youngest of a survey (`Qminage`), per season for the catch; F and catchability are constant from
#'   the second-oldest age on (`Fmaxage`, `Qlastage`); `Fbarage` spans the
#'   ages from `Fminage + 1` to `Fmaxage`; one standard deviation for the
#'   catch and for each survey; recruitment as deviations from a mean
#'   (`recmodel = 2`). An element `NULL` in `conf` removes the default, so
#'   that smsR's own default applies (e.g. `Qlastage = NULL`).
#'
#'   Data lag: with `conf$endFseason` (smsR: the last season with fishing in
#'   the last year) before the last season, the catch of the later seasons
#'   of the last year is dropped and marked as not fished (`nocatch`), as in
#'   an assessment that takes place before the end of the year (e.g. North
#'   Sea sprat, whose year starts in July).
#'
#' @param obs observations of the operating model
#' @param conf named list of arguments of `smsR::get_TMB_parameters()` that
#'   replace the defaults
#' @param seasonal logical; use the seasonal observations if there are any
#' @param plusgroup age of smsR's plus group: the ages of the operating
#'   model from `plusgroup` on become one age (at least 2, at most the
#'   oldest age of the observations). `NULL` (default): the ages of the
#'   operating model
#'
#' @return The input list of smsR (`df.tmb`).
#'
#' @keywords internal
smsr_data <- function(obs, conf = list(), seasonal = TRUE, plusgroup = NULL){

    num <- function(x) as.numeric(x)
    CA <- as.matrix(obs$obsCA)
    yrs <- num(rownames(CA))
    ages <- num(colnames(CA))
    if(any(is.na(yrs))) yrs <- seq_len(nrow(CA))
    if(any(is.na(ages))) ages <- seq_len(ncol(CA)) - 1
    if(ages[1] != 0)
        stop("smsR needs the ages to start at 0.")
    na <- length(ages)
    ny <- length(yrs)
    if(ny < 3) stop("smsR needs at least three years of catch at age.")
    if(na < 3) stop("smsR needs at least three ages.")

    seasonal <- isTRUE(seasonal) && length(obs$obsCAS) > 1
    ns <- if(seasonal) length(obs$obsCAS) else 1
    ssp <- if(seasonal) which.max(attr(obs$obsCAS, "spawning")) else 1
    if(seasonal && length(ssp) == 0) ssp <- 1

    ## the operating model counts age from birth, smsR from the start of the
    ## year: in the seasons before the spawning season (recseason), a fish of
    ## age a since birth is of age a + 1. Numbers move up one age (the plus
    ## group takes the last two); quantities per fish take the value of the
    ## age, the plus group that of the oldest; age 0 does not exist yet
    shift_n <- function(x) c(0, x[1:(na - 2)], x[na - 1] + x[na])
    shift_q <- function(x) c(x[1], x[1:(na - 2)], x[na])
    shift <- function(x, s, number) if(s >= ssp) x else
                                        if(number) shift_n(x) else shift_q(x)

    ## years x ages, aligned with the catch years (a year without a row
    ## takes the last row)
    rows <- function(m){
        m <- as.matrix(m)
        r <- num(rownames(m))
        i <- if(anyNA(r)) seq_len(ny) else match(yrs, r)
        i[is.na(i) | i > nrow(m)] <- nrow(m)
        m[i, , drop = FALSE]
    }
    ## a list of one matrix per season (or one annual matrix) -> ages x
    ## years x seasons
    arr <- function(l, number = FALSE){
        if(!is.list(l)) l <- list(l)
        a <- array(NA_real_, c(na, ny, length(l)))
        for(s in seq_along(l)){
            m <- rows(l[[s]])
            a[, , s] <- apply(m, 1, shift, s = s, number = number)
        }
        a
    }
    if(seasonal){
        C <- arr(obs$obsCAS, number = TRUE)
        mtrx <- list(weca = arr(obs$WAAcS), west = arr(obs$WAAsS),
                     mat = arr(obs$propMatureS), M = arr(obs$obsMAAS))
    }else{
        C <- arr(CA, number = TRUE)
        mtrx <- list(weca = arr(obs$WAAc), west = arr(obs$WAAs),
                     mat = arr(obs$propMature), M = arr(obs$obsMAA))
    }
    if(any(vapply(mtrx, anyNA, logical(1))))
        stop("The seasonal weights, maturity or M at age are missing in obs.")

    ## plus group: the ages from plusgroup on become one age; numbers add
    ## up, quantities per fish are averages weighted by the catch numbers
    if(!is.null(plusgroup)){
        if(!(length(plusgroup) == 1 && is.finite(plusgroup) &&
             plusgroup == round(plusgroup) && plusgroup >= 2))
            stop("'plusgroup' has to be one integer age of at least 2.")
        if(plusgroup > max(ages))
            stop("'plusgroup' is older than the oldest age of the observations (",
                 max(ages), ").")
    }
    pg <- if(is.null(plusgroup)) integer(0) else which(ages >= plusgroup)
    pos <- function(x){ x[!is.finite(x) | x < 0] <- 0; x }
    collapse <- function(a, w = NULL){
        if(length(pg) < 2) return(a)
        x <- a[pg, , , drop = FALSE]
        if(is.null(w)){
            p <- colSums(pos(x))
            p[colSums(x > 0 & is.finite(x)) == 0] <- -1
        }else{
            w <- pos(w[pg, , , drop = FALSE])
            sw <- colSums(w)
            p <- ifelse(sw > 0, colSums(x * w) / pmax(sw, 1e-300), colMeans(x))
        }
        b <- a[seq_len(pg[1]), , , drop = FALSE]
        b[pg[1], , ] <- p
        b
    }

    surv <- obs$obsIA
    if(is.null(surv) || length(surv) == 0)
        stop("smsR needs at least one survey index at age (obs$obsIA).")
    nsurv <- length(surv)
    S <- array(-1, c(na, ny, nsurv))
    tm <- numeric(nsurv)
    for(k in seq_len(nsurv)){
        ti <- attr(surv[[k]], "time")
        tm[k] <- if(length(ti) >= k) ti[k] else if(length(ti)) ti[1] else 0
    }
    tm <- tm - floor(tm)
    ## season of each survey and its time within the season
    sseas <- pmin(floor(tm * ns + 1e-9) + 1, ns)
    tin <- pmin(pmax(tm * ns - (sseas - 1), 0), 1)
    for(k in seq_len(nsurv)){
        m <- as.matrix(surv[[k]])
        r <- match(num(rownames(m)), yrs)
        ok <- !is.na(r)
        if(!any(ok)) next
        x <- apply(m[ok, , drop = FALSE], 1, shift, s = sseas[k], number = TRUE)
        x[!is.finite(x) | x <= 0] <- -1
        S[, r[ok], k] <- x
    }
    if(length(pg) > 1){
        mtrx <- lapply(mtrx, collapse, w = C)
        C <- collapse(C)
        S <- collapse(S)
        ages <- ages[seq_len(pg[1])]
        na <- length(ages)
    }
    C[!is.finite(C) | C <= 0] <- -1

    ## youngest ages with data in every year
    first_age <- function(x){
        full <- which(apply(x > 0, 1, all))
        if(length(full) == 0) full <- which(apply(x > 0, 1, any))
        if(length(full) == 0) return(NA_real_)
        ages[min(full)]
    }
    Cmin <- vapply(seq_len(ns), function(s) first_age(C[, , s]), numeric(1))
    if(anyNA(Cmin)) stop("A season has no catch at age.")
    Qmin <- vapply(seq_len(nsurv), function(k) first_age(S[, , k]), numeric(1))
    if(anyNA(Qmin)) stop("A survey has no index at age in the years of the catch.")
    amax <- max(ages)
    Fmin <- min(Cmin)
    Fmax <- max(Cmin, amax - 1)

    ## data lag: catch of the last year only up to season endFseason
    nocatch <- matrix(1, ny, ns)
    efs <- conf$endFseason
    if(!is.null(efs)){
        if(!(length(efs) == 1 && efs %in% seq_len(ns)))
            stop("conf$endFseason has to be one of the seasons 1 to ", ns, ".")
        if(efs < ns){
            C[, ny, (efs + 1):ns] <- -1
            nocatch[ny, (efs + 1):ns] <- 0
        }
    }

    args <- list(mtrx = mtrx, Surveyobs = S, Catchobs = C, years = yrs,
                 nseason = ns, ages = ages, recseason = ssp,
                 Fminage = Fmin, Fmaxage = Fmax, CminageSeason = Cmin,
                 Fbarage = c(min(Fmin + 1, Fmax), Fmax),
                 Qminage = Qmin, Qmaxage = rep(amax, nsurv),
                 Qlastage = pmax(Qmin, pmin(Fmax, amax)),
                 surveyStart = tin, surveyEnd = tin, surveySeason = sseas,
                 surveySD = as.list(Qmin), catchSD = rep(list(Fmin), ns),
                 nocatch = nocatch,
                 estSD = c(0, 0, 0), recmodel = 2)
    ## conf replaces whole elements (modifyList() would merge list elements
    ## such as surveySD); NULL removes one (smsR's default applies)
    for(nm in names(conf)) args[[nm]] <- conf[[nm]]
    do.call(smsR::get_TMB_parameters, args)
}


#' @name smsr_forecast
#'
#' @title Short-term forecast of an smsR fit for the advice year
#'
#' @description Projects the numbers at the start of the year after the
#'   last assessment year (`term_logN_next`) through that year with
#'   `smsR::forecast.sms()`, as `smsR::getForecastTable()`. The recruitment
#'   is the geometric mean of the estimated recruitment (of the years
#'   `rec.years`, all by default), and enters in the season of recruitment;
#'   the selectivity is the F at age and season of the last assessment year
#'   (zero below `Fminage`), and F is either the largest annual F at age (the
#'   sum over the seasons; `Fscale = "max"`) or the mean annual F over the
#'   ages `Fbarage` (`"fbar"`, as smsR's forecast table and ICES advice).
#'
#' @param fit smsR fit
#' @param rule `"sq"` (F at age of the last year), `"f"` (that pattern
#'   scaled to a largest F at age of `Ftarget`) or `"escape"` (the F that
#'   leaves the spawning stock biomass `Btarget` at the start of the
#'   following year, at most `Fcap`, with `smsR::calcBescape()`)
#' @param Ftarget,Btarget,Fcap,Fscale,weca.years see [def_hcr_smsr()]
#' @param rec.years years of the mean recruitment: calendar years, or, if
#'   none is positive, years relative to the last assessment year (0 the last,
#'   e.g. `-10:-1`); `NULL`: all
#'
#' @return A list with the catch `TAC` (biomass), the F (largest F at age or
#'   Fbar, see `Fscale`) `F` and the spawning stock biomass `SSB` at the
#'   start of the following year.
#'
#' @keywords internal
smsr_forecast <- function(fit, rule = c("sq", "f", "escape"),
                          Ftarget = NULL, Btarget = NULL, Fcap = 2,
                          rec.years = NULL, Fscale = c("max", "fbar"),
                          weca.years = NULL){
    rule <- match.arg(rule)
    Fscale <- match.arg(Fscale)
    df <- fit$dat
    ## catch weights of the advice year: mean of the last weca.years years
    if(!is.null(weca.years)){
        k <- min(weca.years, df$nyears)
        df$weca[, df$nyears + 1, ] <-
            apply(df$weca[, df$nyears - k + seq_len(k), , drop = FALSE], c(1, 3), mean)
    }
    ns <- df$nseason
    na <- df$nage
    sdr <- summary(fit$reps)
    val <- function(nm) sdr[rownames(sdr) == nm, 1]
    ## numbers at the start of the advice year: the adults in the first
    ## season, the recruits (geometric mean) in the season of recruitment
    N0 <- exp(val("term_logN_next"))
    lR <- val("logRec")
    if(!is.null(rec.years)){
        if(all(rec.years <= 0)) rec.years <- df$years[df$nyears] + rec.years
        lR <- lR[df$years %in% rec.years]
        if(length(lR) == 0) stop("No estimated recruitment in 'rec.years'.")
    }
    N <- matrix(0, na, ns)
    N[-1, 1] <- N0[-1]
    N[1, df$recseason] <- exp(mean(lR))

    ## F at age and season of the last year (age, year, season order)
    lf <- val("logF0")
    fs <- exp(lf); fs[lf == 0] <- 0
    fs <- matrix(array(fs, c(na, df$nyears, ns))[, df$nyears, ], na, ns)
    fs[df$age < df$Fminage, ] <- 0
    fa <- rowSums(fs)
    fsc <- function(fa) if(Fscale == "max") max(fa) else
                            mean(fa[df$age >= df$Fbarage[1] & df$age <= df$Fbarage[2]])
    fref <- fsc(fa)
    if(!(fref > 0)) stop("smsR's F at age of the last year is zero.")
    sel <- fs / fref   ## the largest annual F at age, or Fbar, is 1

    F0 <- switch(rule,
                 sq = fs,
                 f = sel * Ftarget,
                 escape = sel * smsR::calcBescape(Btarget, df, N, sel, Fcap))
    fc <- smsR::forecast.sms(df, N, F0)
    list(TAC = fc$Catch, F = fsc(rowSums(F0)), SSB = fc$SSB)
}


#' @name smsr_converged
#'
#' @title Did an smsR fit converge?
#'
#' @param fit smsR fit
#' @param pdHess logical; require a positive definite Hessian as well
#' @param gr.tol largest absolute gradient of the fixed effects that are not
#'   on one of smsR's bounds (smsR's criterion: 0.1)
#'
#' @return Logical.
#'
#' @keywords internal
smsr_converged <- function(fit, pdHess = FALSE, gr.tol = 0.1){
    gr <- as.numeric(fit$reps$gradient.fixed)
    ## a parameter on one of smsR's bounds (e.g. the sd of recruitment
    ## without recruitment deviations) has a gradient at the optimum
    p <- as.numeric(fit$reps$par.fixed)
    bnd <- tryCatch(utils::getFromNamespace("fix_boundaries", "smsR")(
        fit$obj, list(NA), list(NA)), error = function(e) NULL)
    if(!is.null(bnd) && length(bnd[[1]]) == length(p)){
        tol <- 1e-6 * pmax(1, abs(p))
        free <- !(abs(p - bnd[[2]]) < tol | abs(p - bnd[[1]]) < tol)
        gr <- gr[free]
    }
    ok <- isTRUE(fit$opt$convergence == 0) && all(is.finite(gr)) &&
        (length(gr) == 0 || max(abs(gr)) < gr.tol)
    if(pdHess) ok <- ok && isTRUE(fit$reps$pdHess)
    ok
}


#' Define an smsR-based harvest control rule
#'
#' @description `def_hcr_smsr()` defines a rule that fits the seasonal stock
#'   assessment model SMS (package `smsR`) to the catch and survey indices
#'   at age, and advises the catch of a short-term forecast: at status quo
#'   fishing mortality (`rule = "sq"`), at a target fishing mortality
#'   (`"f"`), or the catch that leaves a target spawning stock biomass
#'   (`"escape"`). If the fit fails, does not converge (`nlminb()`, or a
#'   largest absolute gradient of 0.1 or more, smsR's own criterion, among
#'   the parameters that are not on smsR's bounds), or the
#'   forecast fails, the fallback rule `nonconvHCR` gives the advice and the
#'   replicate is marked as not converged.
#'
#' @details With catches observed per season (`dat$catchSeasons ==
#'   dat$ns`), the model has the seasons of the operating model; otherwise,
#'   or with `seasonal = FALSE`, it is annual. See the internal `smsr_data()`
#'   for the defaults of its input. Change any argument of `smsR::get_TMB_parameters()`
#'   through `conf`, e.g. `conf = list(recmodel = 1, Fmaxage = 5)`. smsR's
#'   years are those of the observations, i.e. calendar years with
#'   `dat$startYear` (set by [condition_on_smsr()]): give year-valued
#'   settings such as `blocks` or `tuneStart` in calendar years.
#'
#'   With `rule = "f"`, `Ftarget` is the F of the fully selected age (the
#'   largest F at age), as `dat$ref$Fmsy`, or with `Fscale = "fbar"` the
#'   mean F over smsR's `Fbarage` (as the F of ICES advice); the same holds
#'   for `Fcap`. The selectivity is smsR's F at age of the last assessment
#'   year. With `rule = "escape"`, `Btarget` is in the
#'   units of the observed weights at age (`obs$WAAs`), i.e. those of the
#'   operating model's biomass. smsR's forecast uses the catch weight for
#'   the spawning stock biomass of the following year.
#'
#' @param id Name/ID of HCR. Default: `"smsr"`
#' @param rule `"sq"` (default), `"f"` or `"escape"`, see the description
#' @param Ftarget target F of the fully selected age, for `rule = "f"`
#'   (e.g. `dat$ref$Fmsy[1]`)
#' @param Btarget target spawning stock biomass at the start of the year
#'   after the advice year, for `rule = "escape"`
#' @param Fcap largest F of the escapement rule. Default: 2
#' @param Fscale `"max"` (default): `Ftarget`, `Fcap` and the reported F
#'   are the largest annual F at age; `"fbar"`: the mean annual F over the
#'   ages `Fbarage` of smsR's input (set it through `conf`)
#' @param weca.years catch weights of the forecast: the mean of the last
#'   `weca.years` years; `NULL` (default): smsR's (the mean of the last
#'   five years)
#' @param conf named list of arguments of `smsR::get_TMB_parameters()` that
#'   replace the defaults
#' @param seasonal logical; fit the seasonal model when the operating model
#'   observes the catch per season. Default `TRUE`
#' @param plusgroup age of smsR's plus group, e.g. `3` for an operating
#'   model with ages 0 to 5 and an assessment with ages 0 to 3+; `NULL`
#'   (default): the ages of the operating model. See `smsr_data()`
#' @param pdHess logical; count a fit as converged only if its Hessian is
#'   positive definite as well. Default `FALSE`: the advice uses only the
#'   point estimates, and with several seasons smsR's catch standard
#'   deviations per season are often too weakly determined for a positive
#'   definite Hessian although the fit is good
#' @param rec.years years of the geometric mean recruitment of the
#'   forecast: calendar years (`dat$startYear`), or, if none is positive,
#'   years relative to the last assessment year, e.g. `-10:-1` for the ten
#'   years before it; `NULL` (default): all assessment years
#' @param parms.fun optional `function(parms, df)` that changes smsR's
#'   starting values (`smsR::getParms(df)`) before the fit, e.g.
#'   `function(p, df){ p$SDsurvey[] <- 0.3; p }`
#' @param nonconvHCR HCR used when the assessment fails, e.g.
#'   `def_hcr_conscat(set. = set)`. `NULL` (default) uses the constant-catch
#'   rule of [def_hcr_conscat()] with its defaults.
#' @param verbose Logical; print a message when the assessment fails.
#'   Default `FALSE`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_smsr())`.
#'
#' @note Needs the package `smsR` (not on CRAN, see
#'   <https://github.com/nissandjac/smsR>).
#'
#' @seealso [condition_on_smsr()], [def_hcr_sam()]
#'
#' @export
#'
def_hcr_smsr <- function(id = "smsr",
                         rule = c("sq", "f", "escape"),
                         Ftarget = NULL,
                         Btarget = NULL,
                         Fcap = 2,
                         Fscale = c("max", "fbar"),
                         weca.years = NULL,
                         conf = list(),
                         seasonal = TRUE,
                         plusgroup = NULL,
                         rec.years = NULL,
                         pdHess = FALSE,
                         parms.fun = NULL,
                         nonconvHCR = NULL,
                         verbose = FALSE){

    rule <- match.arg(rule)
    Fscale <- match.arg(Fscale)
    if(!is.null(parms.fun) && !is.function(parms.fun))
        stop("'parms.fun' has to be a function(parms, df).")
    if(rule == "f" && !(length(Ftarget) == 1 && is.finite(Ftarget) && Ftarget >= 0))
        stop("rule = \"f\" needs one non-negative 'Ftarget'.")
    if(rule == "escape" && !(length(Btarget) == 1 && is.finite(Btarget) && Btarget > 0))
        stop("rule = \"escape\" needs one positive 'Btarget'.")
    if(!is.list(conf)) stop("'conf' has to be a named list.")
    if(!is.null(plusgroup) && !(length(plusgroup) == 1 && is.finite(plusgroup) &&
                                plusgroup == round(plusgroup) && plusgroup >= 2))
        stop("'plusgroup' has to be one integer age of at least 2.")
    ## resolved now, so that the fallback travels with the rule
    nonconvHCR <- resolve_fallback(nonconvHCR, check_set())

    fun <- function(obs, tacs = NULL, pars = NULL){
        if(!requireNamespace("smsR", quietly = TRUE))
            stop("Package 'smsR' is required for def_hcr_smsr(). Install it with pak::pak(\"nissandjac/smsR\").")
        fallback <- function(msg){
            if(verbose) cat("smsR:", msg, "\n")
            tacs <- nonconvHCR(obs, tacs = tacs, pars = pars)
            tacs$conv[nrow(tacs)] <- FALSE
            tacs
        }

        fit <- try({
            df <- smsr_data(obs, conf, seasonal = seasonal,
                            plusgroup = plusgroup)
            parms <- smsR::getParms(df)
            if(!is.null(parms.fun)) parms <- parms.fun(parms, df)
            suppressWarnings(suppressMessages(
                smsR::runAssessment(df, parms, silent = TRUE)))
        }, silent = TRUE)
        if(inherits(fit, "try-error"))
            return(fallback("error in model fitting."))
        if(!smsr_converged(fit, pdHess = pdHess))
            return(fallback("the model did not converge."))

        fc <- try(smsr_forecast(fit, rule = rule, Ftarget = Ftarget,
                                Btarget = Btarget, Fcap = Fcap,
                                rec.years = rec.years, Fscale = Fscale,
                                weca.years = weca.years), silent = TRUE)
        if(inherits(fc, "try-error") || !is.finite(fc$TAC) || fc$TAC < 0)
            return(fallback("error in the forecast."))

        tacs <- get_tacs(tacs. = tacs, id. = id, TAC. = fc$TAC, obs. = obs)
        tacs$conv[nrow(tacs)] <- TRUE
        tacs
    }

    new_hcr(fun, id = id, type = "tac")
}
