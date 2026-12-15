#' Conditions of the operating model in the projection
#'
#' @description By default, the projection keeps the conditions of the last
#'   historical year: its natural mortality, selectivity, weight at age and
#'   stock-recruitment parameters, and its reference points. `add_future()`
#'   sets other conditions for the projection years, e.g. a scenario of
#'   increasing natural mortality or decreasing weight at age. Each given
#'   input is extended to `dat$ny + nyears` years; the years after that keep
#'   the conditions of the last of them.
#'
#'   Call it after [check_dat()] and before [est_ref_levels()]: the
#'   reference points are then estimated for the future conditions as well,
#'   and `dat$ref` gets a row for each projection year with its own
#'   conditions. [run_mse()] uses them in the projection, so that the rules
#'   that use the true reference points ([def_hcr_ref()], [def_hcr_escape()])
#'   and [est_metrics()] follow the changing conditions; the assessment-based
#'   rules estimate their own.
#'
#' @param dat data list, as returned by [check_dat()].
#' @param nyears number of projection years for which conditions are given.
#' @param M annual natural mortality (the average over the adults, see
#'   [check_dat()]): a single value, one value per future year, or a matrix
#'   with one row per future year and one column per season. Single values
#'   are split over the seasons like the M of the last historical year.
#' @param Mfac factor(s) on the natural mortality of the last historical
#'   year: a single value or one per future year. Not together with `M`.
#' @param Msel age pattern of natural mortality: one pattern (as an element
#'   of `dat$Msel`, a vector with one value per age-season group or an ages
#'   x seasons matrix) or a list with one per future year. Scaled
#'   so that its maturity-weighted mean is 1, so that `M` stays the average
#'   natural mortality of the adults.
#' @param sel selectivity at age: one pattern (as an element of `dat$sel`)
#'   or a list with one per future year.
#' @param weight,weightF stock and catch weight at age: a vector with one
#'   value per age-season group (as `dat$weight`) or a matrix with one column
#'   per future year.
#' @param Wfac factor(s) on the stock and catch weight at age of the last
#'   historical year: a single value or one per future year. Not together
#'   with `weight` or `weightF`.
#' @param h,R0 steepness and unfished recruitment: a single value or one per
#'   future year.
#'
#' @return `dat` with the per-year inputs extended to `dat$ny + nyears`
#'   years. Inputs that are not given keep the last historical year, or the
#'   future conditions of an earlier call, cut to `dat$ny + nyears` years.
#'   Reference points in `dat` are removed: estimate them again.
#'
#' @seealso [est_ref_levels()], [run_mse()], the article [Time-varying processes](https://tokami.github.io/iamse/articles/timevarying.html)
#'
#' @examples
#' \donttest{
#' data(stocklist)
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' ## natural mortality increases by 50% over 10 projection years
#' dat <- add_future(dat, nyears = 10, Mfac = seq(1.05, 1.5, length.out = 10))
#' set <- check_set()
#' dat <- est_ref_levels(dat, set, stochastic = FALSE)
#' dat$ref$Fmsy[c(dat$ny, dat$ny + 10)]
#' }
#'
#' @export
add_future <- function(dat, nyears, M = NULL, Mfac = NULL, Msel = NULL,
                       sel = NULL, weight = NULL, weightF = NULL, Wfac = NULL,
                       h = NULL, R0 = NULL){

    if(length(nyears) != 1 || !is.numeric(nyears) || !is.finite(nyears) ||
       nyears < 1 || nyears != round(nyears))
        stop("'nyears' has to be a single positive integer.")
    if(!is.null(M) && !is.null(Mfac)) stop("Give either 'M' or 'Mfac', not both.")
    if(!is.null(Wfac) && (!is.null(weight) || !is.null(weightF)))
        stop("Give either 'Wfac' or 'weight'/'weightF', not both.")
    ny <- dat$ny
    ns <- dat$ns
    asmax <- dat$asmax
    amax <- dat$amax + 1
    ## with growth-type groups the vectors at age are stacked over the
    ## groups; the values of one group are used for all
    nasg <- length(dat$as2a)
    ng <- nasg %/% asmax
    stack <- function(el) if(is.numeric(el) && length(el) == asmax && ng > 1)
                              rep(el, ng) else el
    nyc <- ny + nyears
    fut <- ny + seq_len(nyears)

    ## one value per future year
    per.year <- function(x, nm){
        x <- as.numeric(x)
        if(any(!is.finite(x)) || any(x < 0))
            stop("'", nm, "' has to be finite and non-negative.")
        if(length(x) == 1) return(rep(x, nyears))
        if(length(x) == nyears) return(x)
        stop("'", nm, "' has to be a single value or one per future year (",
             nyears, ").")
    }
    ## a list with one element per future year
    per.year.list <- function(x, nm){
        if(!is.list(x)) x <- list(x)
        ## as in check_dat(): vectors in age-season order (sim_pop() would
        ## read a matrix by season)
        x <- lapply(x, function(el) if(is.matrix(el) && nrow(el) == amax &&
                                       ncol(el) == ns) as.numeric(t(el)) else el)
        x <- lapply(x, stack)
        if(!(length(x) %in% c(1, nyears)))
            stop("'", nm, "' has to be a single pattern or a list with one per future year (",
                 nyears, ").")
        for(el in x){
            if(!is.numeric(el) || length(el) != nasg)
                stop("The elements of '", nm, "' have to be an age x season matrix ",
                     "or a vector with one value per age-season group (", asmax,
                     "), as the elements of dat$", nm, ".")
            if(any(!is.finite(el)) || any(el < 0))
                stop("'", nm, "' has to be finite and non-negative.")
        }
        rep_len(x, nyears)
    }
    ## the historical years of a per-year list, then the future ones
    hist.list <- function(l){
        if(!is.list(l)) l <- list(l)
        l[pmin(seq_len(ny), length(l))]
    }
    ## the historical years of a weight (vector or matrix), as a matrix
    hist.weight <- function(w){
        if(is.matrix(w)) return(w[, pmin(seq_len(ny), ncol(w)), drop = FALSE])
        matrix(w, length(w), ny)
    }
    last.weight <- function(w) if(is.matrix(w)) w[, min(ny, ncol(w))] else w
    ## a weight input for the future years, as a matrix
    fut.weight <- function(w, nm){
        if(is.matrix(w) && nrow(w) == asmax && ng > 1)
            w <- w[rep(seq_len(asmax), ng), , drop = FALSE]
        w <- stack(w)
        if(is.matrix(w)){
            if(nrow(w) != nasg || !(ncol(w) %in% c(1, nyears)))
                stop("'", nm, "' has to be a vector with one value per age-season group (",
                     asmax, ") or a matrix with one column per future year.")
            return(w[, rep_len(seq_len(ncol(w)), nyears), drop = FALSE])
        }
        if(length(w) != nasg)
            stop("'", nm, "' has to be a vector with one value per age-season group (",
                 asmax, ") or a matrix with one column per future year.")
        matrix(w, nasg, nyears)
    }

    ## natural mortality
    if(!is.null(M) || !is.null(Mfac)){
        Mh <- dat$M[pmin(seq_len(ny), nrow(dat$M)), , drop = FALSE]
        Mlast <- Mh[ny, ]
        if(!is.null(Mfac)){
            Mf <- outer(per.year(Mfac, "Mfac"), Mlast)
        }else if(is.matrix(M)){
            if(ncol(M) != ns || nrow(M) != nyears)
                stop("A matrix 'M' has to have one row per future year (", nyears,
                     ") and one column per season (", ns, ").")
            if(any(!is.finite(M)) || any(M < 0)) stop("'M' has to be finite and non-negative.")
            Mf <- M
        }else{
            ## split over the seasons like the last historical year
            pat <- if(sum(Mlast) > 0) Mlast / sum(Mlast) else rep(1 / ns, ns)
            Mf <- outer(per.year(M, "M"), pat)
        }
        dat$M <- rbind(Mh, matrix(Mf, nyears, ns))
        rownames(dat$M) <- NULL
    }

    ## age pattern of natural mortality
    if(!is.null(Msel)){
        Mself <- per.year.list(Msel, "Msel")
        Mself <- lapply(Mself, function(x){
            sc <- adult_mean(x, dat$mat)
            if(is.finite(sc) && sc > 0) x / sc else x
        })
        dat$Msel <- c(hist.list(dat$Msel), Mself)
    }

    ## selectivity
    if(!is.null(sel)){
        dat$sel <- c(hist.list(dat$sel), per.year.list(sel, "sel"))
    }

    ## weight at age
    if(!is.null(Wfac)){
        wf <- per.year(Wfac, "Wfac")
        weight <- sweep(matrix(last.weight(dat$weight), nasg, nyears), 2, wf, "*")
        weightF <- sweep(matrix(last.weight(dat$weightF), nasg, nyears), 2, wf, "*")
    }
    if(!is.null(weight))
        dat$weight <- cbind(hist.weight(dat$weight), fut.weight(weight, "weight"))
    if(!is.null(weightF))
        dat$weightF <- cbind(hist.weight(dat$weightF), fut.weight(weightF, "weightF"))

    ## stock-recruitment
    for(nm in c("h", "R0")){
        x <- get(nm)
        if(is.null(x)) next
        xh <- dat[[nm]][pmin(seq_len(ny), length(dat[[nm]]))]
        dat[[nm]] <- c(xh, per.year(x, nm))
    }
    if(!is.null(h) && any(dat$h[fut] <= 0.2 | dat$h[fut] > 1))
        stop("'h' has to be larger than 0.2 and at most 1.")

    ## the other per-year inputs keep their last historical year; cut those
    ## of earlier calls that reach further than this one
    if(is.null(M) && is.null(Mfac) && nrow(dat$M) > nyc)
        dat$M <- dat$M[seq_len(nyc), , drop = FALSE]
    for(nm in c("Msel", "sel"))
        if(is.list(dat[[nm]]) && length(dat[[nm]]) > nyc)
            dat[[nm]] <- dat[[nm]][seq_len(nyc)]
    for(nm in c("weight", "weightF"))
        if(is.matrix(dat[[nm]]) && ncol(dat[[nm]]) > nyc)
            dat[[nm]] <- dat[[nm]][, seq_len(nyc), drop = FALSE]
    for(nm in c("h", "R0"))
        if(length(dat[[nm]]) > nyc) dat[[nm]] <- dat[[nm]][seq_len(nyc)]

    ## reference points of the old conditions no longer apply
    if(!is.null(dat$ref)){
        dat$ref <- NULL
        dat$refdist <- NULL
        dat$refyear <- NULL
        message("add_future(): the reference points were removed; ",
                "estimate them again with est_ref_levels().")
    }
    dat
}
