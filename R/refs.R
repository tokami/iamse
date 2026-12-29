#' Estimate reference points
#'
#' `est_ref_levels()` estimates the MSY-based reference points
#' \eqn{F_{MSY}}, \eqn{B_{MSY}}, MSY, \eqn{ESB_{MSY}}, \eqn{SSB_{MSY}} and the
#' unfished biomass \eqn{B_0} (\eqn{ESB_0}) of the operating model, by
#' simulating it to equilibrium for `set$refYears` years.
#'
#' \eqn{F_{MSY}} maximises the long-term yield (mean or median, see
#' `set$refMethod`, over the last `set$refYearsMSY` years), searched with
#' [optimise()] between 0.001 and `fmax`; the upper bound is raised up to
#' `fmax.limit` while \eqn{F_{MSY}} is found at the bound.
#'
#' **Stochastic reference points.** With `stochastic = TRUE` (default) and
#' noise in `set$noise`, the reference points are estimated for each of
#' `set$refN` replicates with process noise (recruitment, natural mortality,
#' ...), and `dat$ref` holds their mean or median (`set$refMethod`); the
#' replicates are kept in `dat$refdist`. Without noise in `set`, or with
#' `stochastic = FALSE`, a single deterministic replicate is used.
#'
#' **Time-varying processes.** If natural mortality (`dat$M`), its age
#' pattern (`dat$Msel`), selectivity (`dat$sel`) change over the years,
#' or weight at age, steepness or \eqn{R_0}, given per year, the reference
#' points are estimated for each distinct combination of them over the
#' years ([tv_combos()]) and `dat$ref` holds those of each year
#' (`timevarying = TRUE`, default). By default, the projection keeps the
#' conditions of the last historical year, and [run_mse()] uses its
#' reference points. Conditions given for projection years (see
#' [add_future()]) get their own reference points: `dat$ref` then has a row
#' for each of those years too, which [run_mse()], the rules that use the
#' true reference points ([def_hcr_ref()], [def_hcr_escape()]) and
#' [est_metrics()] follow.
#' With `timevarying = FALSE`, one set of reference points for the average
#' conditions of the historical years is used for all years; with
#' `get.final = TRUE`, the one for the conditions of the last historical
#' year.
#'
#' @param dat Data object as returned by [check_dat()].
#' @param set Settings list as returned by [check_set()]; default
#'   `check_set()`. Used are the noise settings, `refN`, `refYears`,
#'   `refYearsMSY` and `refMethod`.
#' @param stochastic Logical; if `TRUE` (default), stochastic reference
#'   points with the noise in `set`, else deterministic ones.
#' @param fmax Initial upper bound of the search for \eqn{F_{MSY}} (annual
#'   fishing mortality). Default is `10`.
#' @param fmax.limit Largest upper bound of the search. If \eqn{F_{MSY}} is
#'   still at the bound, the yield increases with F throughout, and a warning
#'   is given. Default is `100`.
#' @param ncores Number of cores for the replicates ([parallel::mclapply()],
#'   serial on Windows). Default is `1`.
#' @param ref Reference levels to estimate, any of `"Fmsy"`, `"Bmsy"`,
#'   `"MSY"`, `"ESBmsy"`, `"SSBmsy"`, `"B0"` and `"ESB0"` (default: all).
#' @param timevarying Logical; reference points per year for time-varying
#'   processes (default), see Details.
#' @param get.final Logical; reference points for the conditions of the last
#'   historical year. Default is `FALSE`.
#' @param plot Logical; plot the reference points (see
#'   [plot_iamse_refs()]). Default is `FALSE`.
#' @param fvec Deprecated: a vector of fishing mortalities, whose maximum is
#'   used as `fmax`.
#'
#' @return `dat` with `dat$ref`, a data frame with one row per year (the
#'   historical years and any projection years with given conditions, see
#'   [add_future()]) and one column per reference level, `dat$refdist`, a list with one
#'   matrix per reference level (replicates x combinations of time-varying
#'   processes), and `dat$refyear`, the combination of each year.
#'
#' @seealso [est_productivity()], [plot_iamse_refs()]
#' @examples
#' \donttest{
#' data(stocklist)
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' dat <- est_ref_levels(dat)
#' dat$ref[1, ]
#' }
#' @importFrom parallel detectCores mclapply
#' @export
est_ref_levels <- function(dat, set = NULL, stochastic = TRUE,
                           fmax = 10, fmax.limit = 100, ncores = 1,
                           ref = c("Fmsy","Bmsy","MSY","ESBmsy","SSBmsy","B0","ESB0"),
                           timevarying = TRUE, get.final = FALSE,
                           plot = FALSE, fvec = NULL) {

    if(is.null(set)) set <- check_set()
    if(!is.null(fvec)){
        if(!is.numeric(fvec) || max(fvec) <= 0.001)
            stop("fvec has to contain fishing mortalities larger than 0.001.")
        fmax <- max(fvec)
    }
    if(!(set$refMethod %in% c("mean","median")))
        stop("'set$refMethod' not known! Has to be 'mean' or 'median'!")
    refall <- c("Fmsy","MSY","Bmsy","ESBmsy","SSBmsy","B0","ESB0")
    if(length(ref) == 0 || any(!ref %in% refall))
        stop("Unknown reference level(s) in 'ref': ",
             paste(setdiff(ref, refall), collapse = ", "),
             ". Use any of: ", paste(refall, collapse = ", "), ".")

    ## a single replicate if deterministic or without noise
    if(!stochastic || !has_noise(set)){
        set <- zero_noise(set)
        set$refN <- 1
    }
    nrep <- set$refN
    nyref <- set$refYears
    nyrefmsy <- ref_years_msy(set)
    ny <- dat$ny
    avg <- if(set$refMethod == "mean") mean else stats::median

    ## conditions for which reference points are estimated
    dats <- ref_conditions(dat, timevarying = timevarying, get.final = get.final)
    ncomb <- length(dats$dat)

    ## the equilibrium runs draw their own errors over set$refYears; errors
    ## given for the historical period (set$errs) do not apply
    set$errs <- NULL
    errs <- list()
    errs$time <- errs$rep <- vector("list", nrep)
    for(i in 1:nrep){
        errs$time[[i]] <- get_errs(dat, set, 1:nyref)
        errs$rep[[i]] <- get_errs(dat, set, 1, rep = TRUE)
    }
    setrep <- function(x){
        setx <- set
        setx$errs <- list(time = errs$time[[x]], rep = errs$rep[[x]])
        setx
    }
    run <- function(fun) parallel::mclapply(as.list(1:nrep), fun, mc.cores = mc_cores(ncores))
    ## nrep x ncomb matrix from a list (replicates) of lists (combinations)
    collect <- function(res, k)
        matrix(vapply(res, function(r) vapply(r, function(x) x[[k]], 0), numeric(ncomb)),
               nrow = nrep, ncol = ncomb, byrow = TRUE)

    refs <- setNames(vector("list", length(refall)), refall)
    if(any(ref %in% c("Fmsy","Bmsy","MSY","ESBmsy","SSBmsy"))){
        res <- run(function(x){
            setx <- setrep(x)
            lapply(dats$dat, function(datx){
                opt <- search_fmsy(function(lf) unlist(sim_pop(lf, datx, setx, out = 1)),
                                   fmax = fmax, fmax.limit = fmax.limit)
                fmsy <- exp(opt$maximum)
                p <- sim_pop(log(fmsy), datx, setx, out = 0)
                c(fmsy, avg(tail(p$CW, nyrefmsy)), avg(tail(p$TSB, nyrefmsy)),
                  avg(tail(p$ESB, nyrefmsy)), avg(tail(p$SSB, nyrefmsy)))
            })
        })
        for(k in 1:5) refs[[c("Fmsy","MSY","Bmsy","ESBmsy","SSBmsy")[k]]] <- collect(res, k)
        if(any(refs$Fmsy > 0.95 * max(fmax, fmax.limit), na.rm = TRUE))
            warning("Fmsy is at the upper limit of the search (fmax.limit = ",
                    max(fmax, fmax.limit), "): the yield still increases with ",
                    "F, so Fmsy is not defined. This happens when fish can ",
                    "spawn before they are caught, e.g. selectivity at or ",
                    "after maturity.", call. = FALSE)
    }
    if(any(ref %in% c("B0","ESB0"))){
        res <- run(function(x){
            setx <- setrep(x)
            lapply(dats$dat, function(datx){
                p <- sim_pop(log(1e-20), datx, setx, out = 0)
                c(avg(tail(p$TSB, nyrefmsy)), avg(tail(p$ESB, nyrefmsy)))
            })
        })
        refs$B0 <- collect(res, 1)
        refs$ESB0 <- collect(res, 2)
    }
    refs <- refs[!vapply(refs, is.null, logical(1))]

    ## replicates without a positive yield carry no information
    if(!is.null(refs$MSY)){
        bad <- !is.finite(refs$MSY) | refs$MSY <= 0
        for(j in seq_along(refs)) refs[[j]][bad] <- NA
    }

    refnms <- refall[refall %in% ref]
    dat$refdist <- refs[refnms]
    meds <- lapply(refs[refnms], function(x) apply(x, 2, avg, na.rm = TRUE))
    dat$ref <- as.data.frame(lapply(meds, function(m) m[dats$year]))
    dat$refyear <- dats$year

    if(plot) plot_iamse_refs(dat)

    return(dat)
}



#' Conditions for reference points and productivity
#'
#' @description Operating model inputs, one per set of conditions for which
#'   reference points or production curves are estimated, see
#'   [est_ref_levels()].
#' @param dat data list
#' @param timevarying one per distinct combination of the time-varying
#'   inputs over the years ([tv_combos()]), including any projection years
#'   they cover ([cond_years()], [add_future()])
#' @param get.final only the conditions of the last historical year
#' @return list with `dat` (list of data lists) and `year` (index into `dat`
#'   for each year: with `timevarying = TRUE` each year of [cond_years()],
#'   otherwise each historical year)
#' @keywords internal
ref_conditions <- function(dat, timevarying = TRUE, get.final = FALSE){
    tv <- tv_combos(dat)
    ny <- dat$ny
    ## the conditions of year y
    at.year <- function(y){
        d <- dat
        d$M <- dat$M[min(y, nrow(dat$M)), , drop = FALSE]
        pick <- function(l) if(is.list(l)) list(l[[min(y, length(l))]]) else l
        d$Msel <- pick(dat$Msel)
        d$sel <- pick(dat$sel)
        for(nm in c("weight", "weightF"))
            if(is.matrix(dat[[nm]]) && ncol(dat[[nm]]) > 1)
                d[[nm]] <- dat[[nm]][, min(y, ncol(dat[[nm]]))]
        for(nm in c("h", "R0", "recAlpha", "recBeta"))
            if(length(dat[[nm]]) > 1) d[[nm]] <- dat[[nm]][min(y, length(dat[[nm]]))]
        d
    }
    if(get.final){
        list(dat = list(at.year(ny)), year = rep(1L, ny))
    }else if(timevarying){
        list(dat = lapply(tv$first, at.year), year = tv$year)
    }else{
        ## average conditions over the years
        base <- ref_dat(dat, FALSE)
        yrs <- seq_len(ny)
        avgl <- function(l){
            if(!is.list(l) || length(l) == 1) return(l)
            x <- l[pmin(yrs, length(l))]
            list(Reduce(`+`, x) / length(x))
        }
        base$Msel <- avgl(dat$Msel)
        base$sel <- avgl(dat$sel)
        list(dat = list(base), year = rep(1L, ny))
    }
}


#' Does a settings list contain noise?
#' @param set settings list
#' @return logical
#' @keywords internal
has_noise <- function(set){
    any(vapply(c("time", "rep"), function(lev)
        any(vapply(set$noise[[lev]], noise_active, logical(1))),
        logical(1)))
}




#' Reference points for all years
#'
#' @description `dat$ref` has one row per historical year, and per
#'   projection year with given conditions ([add_future()]). Extends it to
#'   `nyall` years with the reference points of its last row.
#' @param refs data frame `dat$ref`
#' @param nyall number of years (historical and projection)
#' @return data frame with at least `nyall` rows
#' @keywords internal
extend_refs <- function(refs, nyall){
    n <- nrow(refs)
    if(n < nyall) refs <- refs[c(seq_len(n), rep(n, nyall - n)), , drop = FALSE]
    rownames(refs) <- NULL
    refs
}


#' @name zero_noise
#'
#' @title Set all noise standard deviations to zero
#'
#' @param set settings list
#'
#' @return `set` with every noise standard deviation set to zero (also the
#'   per-survey and per-age ones of `ImvA`, see [noise_spec()]).
#'
#' @keywords internal
zero_noise <- function(set){
    for(lev in c("time", "rep"))
        set$noise[[lev]] <- lapply(set$noise[[lev]], noise_off)
    set
}


#' Operating model inputs for the reference point simulations
#'
#' @description Makes time-varying weights, M, steepness and R0 time-invariant
#'     for the reference point simulations: their average over the historical
#'     period, or with `get.final = TRUE` their value in the last year.
#'
#' @param dat data list as returned by [check_dat()].
#' @param get.final logical; use the last year instead of the average.
#'
#' @return `dat` with time-invariant inputs.
#'
#' @keywords internal
ref_dat <- function(dat, get.final = FALSE){
    ## the historical years only: per-year inputs can reach into the
    ## projection (add_future())
    ny <- dat$ny
    hy <- function(n) seq_len(min(ny, n))
    if(get.final){
        if(inherits(dat$weight,"matrix")) dat$weight <- dat$weight[, min(ny, ncol(dat$weight))]
        if(inherits(dat$weightF,"matrix")) dat$weightF <- dat$weightF[, min(ny, ncol(dat$weightF))]
        dat$M <- matrix(dat$M[min(ny, nrow(dat$M)),], 1, dat$ns)
        dat$h <- dat$h[min(ny, length(dat$h))]
        dat$R0 <- dat$R0[min(ny, length(dat$R0))]
        for(nm in c("recAlpha", "recBeta"))
            if(length(dat[[nm]]) > 1) dat[[nm]] <- dat[[nm]][min(ny, length(dat[[nm]]))]
    }else{
        if(inherits(dat$weight,"matrix"))
            dat$weight <- rowMeans(dat$weight[, hy(ncol(dat$weight)), drop = FALSE])
        if(inherits(dat$weightF,"matrix"))
            dat$weightF <- rowMeans(dat$weightF[, hy(ncol(dat$weightF)), drop = FALSE])
        dat$M <- matrix(colMeans(dat$M[hy(nrow(dat$M)), , drop = FALSE]), 1, dat$ns)
        dat$h <- mean(dat$h[hy(length(dat$h))])
        dat$R0 <- mean(dat$R0[hy(length(dat$R0))])
        for(nm in c("recAlpha", "recBeta"))
            if(length(dat[[nm]]) > 1) dat[[nm]] <- mean(dat[[nm]][hy(length(dat[[nm]]))])
    }
    dat
}


#' Spawning output and yield per recruit
#'
#' @description `sbr()` computes the equilibrium spawning output or yield
#'   per recruit of the operating model under a constant fishing mortality:
#'   the same age-season dynamics as [init_pop()] and [sim_pop()], i.e. with
#'   seasons, the plus group, the spawning maturity (`dat$matw`, see
#'   [check_dat()]), fecundity, the mortality before spawning (`dat$pzbm`)
#'   the catch weight (`dat$weightF`) and the seasonal pattern of F
#'   (`dat$Fseason`).
#'
#' @details Recruitment is one fish per year, split over the seasons by
#'   `dat$spawning`. The spawning output per recruit is
#'   \eqn{\sum N w m f e^{-p_{zbm} Z}} at the start of each spawning season,
#'   averaged over the spawning seasons with the weights `dat$spawning`; the
#'   yield per recruit is the annual catch in weight. Without noise and with
#'   `dat$SR = "average"`, [sim_pop()] with `R0 = 1` converges to these
#'   values.
#'
#' @param FM Annual fishing mortality (fully selected); a vector gives one
#'   result per value.
#' @param dat Data list as returned by [check_dat()].
#' @param out `0` (default) for the spawning output per recruit, otherwise
#'   the yield per recruit.
#' @param year Conditions of this year (natural mortality, selectivity,
#'   weights). Default `NULL`: as in the reference point simulations,
#'   per-year weights, M, `h` and `R0` averaged over the historical years
#'   (see [est_ref_levels()]) and the first element of `dat$Msel` and
#'   `dat$sel`.
#'
#' @return The spawning output or yield per recruit, one value per element
#'   of `FM`.
#'
#' @examples
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' ## spawning potential ratio at F = 0.2
#' sbr(0.2, dat) / sbr(0, dat)
#' ## yield per recruit curve
#' fs <- seq(0, 1, 0.1)
#' plot(fs, sbr(fs, dat, out = 1), type = "l", xlab = "F", ylab = "YPR")
#'
#' @export
sbr <- function(FM, dat, out = 0, year = NULL) {
    ns <- dat$ns
    asmax <- dat$asmax
    indage0 <- dat$indage0
    spawning <- dat$spawning
    pick <- function(x, y) if(is.list(x)) x[[min(y, length(x))]] else x
    if(is.null(year)){
        d <- ref_dat(dat)
        y <- 1
    }else{
        if(length(year) != 1 || !is.finite(year) || year < 1)
            stop("'year' has to be a single year (1, 2, ...).")
        d <- dat
        y <- year
    }
    col <- function(x) if(is.matrix(x)) x[, min(y, ncol(x))] else x
    weight <- col(d$weight)
    weightF <- col(d$weightF)
    M <- d$M[min(y, nrow(d$M)), ]
    MAA <- M[as2c_of(dat)] * as_age_season(pick(d$Msel, y))
    sel <- as_age_season(pick(d$sel, y))
    mat <- spawn_mat(dat) * fecun_of(dat)
    pzbm <- if(is.null(dat$pzbm)) 0 else dat$pzbm
    if(any(!is.finite(c(MAA, sel, weight, mat))))
        stop("sbr() needs finite natural mortality, selectivity, weight and maturity at age.")
    ## relative F per calendar season (dat$Fseason)
    fsea <- fseason_of(dat)[as2c_of(dat)]
    one <- function(f){
        FAA <- f / ns * fsea * sel
        ZAA <- MAA + FAA
        N <- init_dist_r(MAA, FAA, ns, asmax, indage0, spawning, 1)
        phi <- yield <- 0
        for(s in 1:ns){
            if(spawning[s] > 0)
                phi <- phi + spawning[s] *
                    sum(N * weight * mat * exp(-pzbm * ZAA))
            N <- rec_naas(N, spawning[s], asmax, indage0)
            yield <- yield + sum(FAA / ZAA * N * (1 - exp(-ZAA)) * weightF)
            N <- age_naas(N * exp(-ZAA), asmax, indage0)
        }
        if(out == 0) phi / sum(spawning[spawning > 0]) else yield
    }
    sapply(FM, one)
}


#' Search for Fmsy with an upper bound that grows when needed
#'
#' @description Maximises `fn` over log F in `[log(fmin), log(upper)]`,
#'   starting with `upper = fmax`. While the maximum lies within 5% of the
#'   upper bound, the bound is raised four-fold, up to `fmax.limit`.
#' @param fn function of log F returning the long-term yield
#' @param fmax initial upper bound
#' @param fmax.limit largest upper bound
#' @param fmin lower bound
#' @return the result of [optimise()] on the log scale
#' @keywords internal
search_fmsy <- function(fn, fmax = 10, fmax.limit = 100, fmin = 0.001){
    upper <- max(fmax, 10 * fmin)
    fmax.limit <- max(fmax.limit, upper)
    ## a collapsed stock can give NaN: no yield
    fn0 <- fn
    fn <- function(x){
        v <- fn0(x)
        if(is.finite(v)) v else 0
    }
    repeat{
        opt <- stats::optimise(fn, log(c(fmin, upper)), maximum = TRUE)
        atbound <- opt$maximum > log(0.95 * upper)
        if(!atbound || upper >= fmax.limit) break
        upper <- min(4 * upper, fmax.limit)
    }
    opt
}
