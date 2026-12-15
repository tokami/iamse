#' Performance metrics of an MSE
#'
#' @description `est_metrics()` summarises the performance of every harvest
#'   control rule over the replicates of an MSE: catch, risk, variability,
#'   stock status and recovery, each over a period of the projection.
#'
#' @param mse MSE results, see [run_mse()]; for many purposes only the
#'   converged replicates (see [get_converged()]).
#' @param dat Data list with reference points (`dat$ref`), see
#'   [est_ref_levels()]. The risk metrics need `Blim` (`riskssb`: `SSBlim`),
#'   e.g. `dat$ref$Blim <- 0.2 * dat$ref$B0`.
#' @param set Settings list, see [check_set()]; not needed (the number of
#'   projection years follows from `mse`). Default `NULL`.
#' @param mets Character vector of metrics, `<quantity>` or
#'   `<quantity>_<period>`, or `"all"` (default: every quantity over all
#'   projection years). Quantities, per replicate over the years of the
#'   period:
#'   \describe{
#'     \item{`catch`}{Mean annual catch.}
#'     \item{`relcatch`}{Catch relative to the rule `ref.hcr` (by default
#'       `"refFmsy"`) in the same replicate: the ratio of the summed catches.}
#'     \item{`cmsy`}{Mean annual catch relative to MSY.}
#'     \item{`aavc`, `aavb`}{Average annual variation of the catch (of the
#'       total biomass): the sum of the absolute changes from one year to
#'       the next over the sum of the values.}
#'     \item{`risk`}{Probability that the total biomass is below
#'       \eqn{B_{lim}}, averaged over the years (ICES risk type 1).}
#'     \item{`risk2`}{Probability that the total biomass falls below
#'       \eqn{B_{lim}} at least once (ICES risk type 2).}
#'     \item{`risk3`}{The highest annual probability of being below
#'       \eqn{B_{lim}} (ICES risk type 3).}
#'     \item{`riskssb`}{As `risk` for the spawning biomass and `SSBlim`.}
#'     \item{`bbmsy`, `ffmsy`}{Median of \eqn{B/B_{MSY}}, \eqn{F/F_{MSY}}
#'       (total biomass, annual F).}
#'     \item{`trecov`}{Years until the total biomass first reaches
#'       \eqn{B_{MSY}}; the length of the period if it does not.}
#'     \item{`t2risk`}{Years until the annual risk falls below `risk.limit`
#'       (bootstrap over the replicates).}
#'     \item{`conv`}{Proportion of the assessments that converged.}
#'   }
#'   Periods (relative to the first projection year): none or `all` (the
#'   whole projection), `firstN`, `lastN` (the first or last `N` years),
#'   `yN` (year `N` only), `amax` (the first `dat$amax` years), `st`, `lt`
#'   (short and long term, see `gen.time`). E.g. `"catch_first5"`,
#'   `"risk3_last10"`, `"bbmsy_y20"`.
#' @param gen.time Generation time in years, for the periods `st` (first
#'   `2 * gen.time` years) and `lt` (last `2 * gen.time` years). Without it,
#'   the first 5 and the last 11 years. Default `NULL`.
#' @param nysim Number of projection years to evaluate (the first
#'   `nysim`). Default `NULL`: all.
#' @param kobe.probs Quantiles over the replicates reported for `bbmsy`,
#'   `ffmsy` and `trecov`. Default `c(0.25, 0.5, 0.75)`.
#' @param level Confidence level of the intervals. Default `0.95`.
#' @param interval `"ci"` (default): the confidence interval of the
#'   estimate, which narrows with more replicates; `"range"`: the central
#'   `level` range of the values of the replicates, i.e. the spread of the
#'   outcomes. For `catch`, `relcatch`, `cmsy`, `aavc`, `aavb`, `risk`,
#'   `risk2`, `riskssb` and `conv`.
#' @param ref.hcr Id of the rule that `relcatch` is relative to. Default
#'   `"refFmsy"`.
#' @param risk.limit Risk below which the stock counts as recovered in
#'   `t2risk`. Default `0.05`.
#'
#' @details The reference points are those stored with each replicate
#'   (`refs`, see [run_mse()]), otherwise `dat$ref`, by year.
#'
#'   Summaries over the replicates: `catch`, `relcatch`, `cmsy`, `aavc`,
#'   `aavb` by the Hodges-Lehmann estimate (pseudo-median) and its confidence
#'   interval (Wilcoxon signed-rank test); probabilities (`risk`, `risk2`,
#'   `riskssb`, `conv`) by the mean and the Wilson interval; `risk3` by the
#'   proportion in the year with the highest risk and its Wilson interval;
#'   `bbmsy`, `ffmsy`, `trecov` by the quantiles `kobe.probs`; `t2risk` by
#'   the median and the `level` range of 500 bootstrap samples. A rule
#'   without catch has `catch`, `relcatch`, `aavc` of 0.
#'
#' @return An object of class `"met"`: a list with one matrix per rule, with
#'   one row per metric and the columns `loCI`, `mu`, `upCI` (lower bound,
#'   estimate, upper bound), `se` (standard error of the mean over the
#'   replicates) and `n` (number of replicates). For `bbmsy`, `ffmsy`,
#'   `trecov` the three first columns are the quantiles `kobe.probs`. See
#'   [as.data.frame.met()], [plot_iamse_tradeoff()].
#'
#' @seealso [run_mse()], [get_converged()], [plot_iamse_tradeoff()],
#'   [est_cons_mets()]
#'
#' @examples
#' \dontrun{
#' dat$ref$Blim <- 0.2 * dat$ref$B0
#' mets <- est_metrics(res, dat, mets = c("catch", "risk", "risk3_first10",
#'                                        "aavc", "bbmsy_last5"))
#' mets
#' as.data.frame(mets)
#' }
#'
#' @importFrom stats wilcox.test median quantile qnorm sd
#'
#' @export
est_metrics <- function(mse, dat, set = NULL,
                        mets = "all",
                        gen.time = NULL,
                        nysim = NULL,
                        kobe.probs = c(0.25, 0.5, 0.75),
                        level = 0.95,
                        interval = c("ci", "range"),
                        ref.hcr = "refFmsy",
                        risk.limit = 0.05){

    interval <- match.arg(interval)
    if(is.null(dat$ref)) stop("dat has no reference points (dat$ref); see est_ref_levels().")
    mse <- mse[vapply(mse, length, integer(1)) > 0]
    if(length(mse) == 0) stop("'mse' has no replicates.")
    ny <- dat$ny
    nyall <- nrow(mse[[1]][[1]]$CW)
    nysim.all <- nyall - ny
    if(is.null(nysim)) nysim <- nysim.all
    if(nysim < 1 || nysim > nysim.all)
        stop("'nysim' has to be between 1 and ", nysim.all, ".")
    refs <- extend_refs(dat$ref, nyall)

    if(identical(mets, "all"))
        mets <- setdiff(names(metric_defs()),
                        c(if(is.null(refs$SSBlim)) "riskssb",
                          if(!ref.hcr %in% names(mse)) "relcatch",
                          if(!any(vapply(mse, function(m) !is.null(m[[1]]$tacs$conv),
                                         logical(1)))) "conv"))
    parsed <- lapply(mets, parse_metric)
    ok <- !vapply(parsed, is.null, logical(1))
    if(any(!ok))
        message("Unknown metric(s) dropped: ", paste(mets[!ok], collapse = ", "),
                ". See ?est_metrics.")
    mets <- mets[ok]; parsed <- parsed[ok]
    if(length(mets) == 0) stop("No known metric in 'mets'.")

    ctx <- list(ny = ny, nysim = nysim, amax = dat$amax, gen.time = gen.time,
                refs = refs, ref = mse[[ref.hcr]], kobe.probs = kobe.probs,
                level = level, interval = interval, risk.limit = risk.limit)
    ## stop early on missing references, once
    need <- unique(unlist(lapply(parsed, function(p) metric_defs()[[p$quantity]]$needs)))
    for(nd in need){
        if(nd == "ref.hcr"){
            if(is.null(ctx$ref))
                stop("'relcatch' needs the rule '", ref.hcr, "' in 'mse' (see 'ref.hcr').")
        }else if(is.null(refs[[nd]]) || all(is.na(refs[[nd]])))
            stop("dat$ref has no ", nd, ", needed by ",
                 paste(mets[vapply(parsed, function(p)
                     nd %in% metric_defs()[[p$quantity]]$needs, logical(1))],
                     collapse = ", "), ".")
    }

    res <- lapply(mse, function(msei){
        out <- t(vapply(parsed, function(p) est_metric(msei, p, ctx), numeric(5)))
        dimnames(out) <- list(mets, c("loCI", "mu", "upCI", "se", "n"))
        out
    })
    class(res) <- "met"
    res
}


## Definitions of the quantities: the value of one replicate over the years
## `yrs` (`fun`), its summary over the replicates (`summary`), and the
## reference points / rules it needs.
metric_defs <- function(){
    cw <- function(x) rowSums(x$CW)
    fb <- function(x) rowSums(x$FM)
    aav <- function(v){
        if(length(v) < 2) return(NA_real_)
        s <- sum(v[-1], na.rm = TRUE)
        if(s == 0) 0 else sum(abs(diff(v)), na.rm = TRUE) / s
    }
    list(
        catch = list(summary = "hl", fun = function(x, yrs, r, ctx) mean(cw(x)[yrs])),
        relcatch = list(summary = "hl", needs = "ref.hcr",
                        fun = function(x, yrs, r, ctx, xref){
                            s <- sum(cw(xref)[yrs])
                            if(s == 0) NA_real_ else sum(cw(x)[yrs]) / s
                        }),
        cmsy = list(summary = "hl", needs = "MSY",
                    fun = function(x, yrs, r, ctx) mean(cw(x)[yrs] / r$MSY[yrs])),
        aavc = list(summary = "hl", fun = function(x, yrs, r, ctx) aav(cw(x)[yrs])),
        aavb = list(summary = "hl", fun = function(x, yrs, r, ctx) aav(x$TSBfinal[yrs])),
        risk = list(summary = "prop", needs = "Blim",
                    fun = function(x, yrs, r, ctx) mean(x$TSBfinal[yrs] < r$Blim[yrs])),
        risk2 = list(summary = "prop", needs = "Blim",
                     fun = function(x, yrs, r, ctx) as.numeric(any(x$TSBfinal[yrs] < r$Blim[yrs]))),
        risk3 = list(summary = "max", needs = "Blim",
                     fun = function(x, yrs, r, ctx) as.numeric(x$TSBfinal[yrs] < r$Blim[yrs])),
        riskssb = list(summary = "prop", needs = "SSBlim",
                       fun = function(x, yrs, r, ctx) mean(x$SSBfinal[yrs] < r$SSBlim[yrs])),
        bbmsy = list(summary = "quant", needs = "Bmsy",
                     fun = function(x, yrs, r, ctx) stats::median(x$TSBfinal[yrs] / r$Bmsy[yrs])),
        ffmsy = list(summary = "quant", needs = "Fmsy",
                     fun = function(x, yrs, r, ctx) stats::median(fb(x)[yrs] / r$Fmsy[yrs])),
        trecov = list(summary = "quant", needs = "Bmsy",
                      fun = function(x, yrs, r, ctx){
                          i <- which(x$TSBfinal[yrs] >= r$Bmsy[yrs])
                          if(length(i) > 0) i[1] else length(yrs)
                      }),
        t2risk = list(summary = "boot", needs = "Blim",
                      fun = function(x, yrs, r, ctx) as.numeric(x$TSBfinal[yrs] < r$Blim[yrs])),
        conv = list(summary = "prop",
                    fun = function(x, yrs, r, ctx){
                        cv <- x$tacs$conv
                        if(is.null(cv) || length(cv) == 0) NA_real_ else mean(as.logical(cv), na.rm = TRUE)
                    })
    )
}


## "risk3_first10" -> list(quantity = "risk3", period = "first10")
parse_metric <- function(m){
    q <- sub("_.*$", "", m)
    period <- if(grepl("_", m)) sub("^[^_]*_", "", m) else "all"
    if(!q %in% names(metric_defs()) ||
       !grepl("^(all|first[1-9][0-9]*|last[1-9][0-9]*|y[1-9][0-9]*|amax|st|lt)$", period))
        return(NULL)
    list(quantity = q, period = period)
}


## absolute years of a period of the projection
metric_years <- function(period, ctx){
    ny <- ctx$ny; n <- ctx$nysim
    num <- function(prefix) as.integer(sub(prefix, "", period))
    rel <- switch(sub("[0-9]+$", "", period),
                  all = seq_len(n),
                  first = seq_len(num("first")),
                  last = seq.int(n - num("last") + 1, n),
                  y = num("y"),
                  amax = seq_len(ctx$amax),
                  st = seq_len(if(is.null(ctx$gen.time)) 5 else round(2 * ctx$gen.time)),
                  lt = {
                      k <- if(is.null(ctx$gen.time)) 11 else round(2 * ctx$gen.time)
                      seq.int(n - k + 1, n)
                  })
    if(length(rel) == 0 || min(rel) < 1 || max(rel) > n)
        stop("The period '", period, "' is outside the ", n, " projection years.",
             call. = FALSE)
    ny + rel
}


## one metric of one rule: c(loCI, mu, upCI, se, n)
est_metric <- function(msei, p, ctx){
    def <- metric_defs()[[p$quantity]]
    yrs <- metric_years(p$period, ctx)
    reps <- names(msei)
    if(is.null(reps) && !is.null(ctx$ref) && length(ctx$ref) == length(msei))
        reps <- names(ctx$ref)
    vals <- lapply(seq_along(msei), function(i){
        x <- msei[[i]]
        r <- if(!is.null(x$refs) && nrow(x$refs) >= max(yrs)) x$refs else ctx$refs
        if(identical(def$needs, "ref.hcr")){
            xref <- if(!is.null(reps) && !is.null(names(ctx$ref)))
                        ctx$ref[[reps[i]]] else ctx$ref[[i]]
            if(is.null(xref)) return(NA_real_)
            def$fun(x, yrs, r, ctx, xref)
        }else def$fun(x, yrs, r, ctx)
    })
    switch(def$summary,
           hl = sum_hl(unlist(vals), ctx),
           prop = sum_prop(unlist(vals), ctx),
           quant = sum_quant(unlist(vals), ctx),
           max = sum_max(do.call(rbind, vals), ctx),
           boot = sum_boot(do.call(rbind, vals), ctx))
}


## summaries over the replicates ------------------------------------------

se_of <- function(v) if(length(v) > 1) stats::sd(v) / sqrt(length(v)) else NA_real_

## the central `level` range of the replicates
range_of <- function(v, level){
    a <- (1 - level) / 2
    stats::quantile(v, c(a, 0.5, 1 - a), names = FALSE)
}

sum_hl <- function(v, ctx){
    v <- v[is.finite(v)]
    n <- length(v)
    if(n == 0) return(c(NA, NA, NA, NA, 0))
    if(ctx$interval == "range") return(c(range_of(v, ctx$level), se_of(v), n))
    if(length(unique(v)) == 1) return(c(v[1], v[1], v[1], 0, n))
    w <- tryCatch(suppressWarnings(stats::wilcox.test(v, conf.int = TRUE,
                                                      conf.level = ctx$level)),
                  error = function(e) NULL)
    if(is.null(w)) return(c(NA, stats::median(v), NA, se_of(v), n))
    c(w$conf.int[1], unname(w$estimate), w$conf.int[2], se_of(v), n)
}

## Wilson interval of a proportion; `x` may be fractional (mean of
## per-replicate proportions times n)
wilson <- function(p, n, level){
    z <- stats::qnorm(1 - (1 - level) / 2)
    centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    c(max(0, centre - half), min(1, centre + half))
}

sum_prop <- function(v, ctx){
    v <- v[is.finite(v)]
    n <- length(v)
    if(n == 0) return(c(NA, NA, NA, NA, 0))
    if(ctx$interval == "range") return(c(range_of(v, ctx$level), se_of(v), n))
    p <- mean(v)
    ci <- wilson(p, n, ctx$level)
    c(ci[1], p, ci[2], se_of(v), n)
}

sum_quant <- function(v, ctx){
    v <- v[is.finite(v)]
    if(length(v) == 0) return(c(NA, NA, NA, NA, 0))
    c(stats::quantile(v, ctx$kobe.probs, names = FALSE), se_of(v), length(v))
}

## m: replicates x years of 0/1; the year with the highest proportion
sum_max <- function(m, ctx){
    m <- m[stats::complete.cases(m), , drop = FALSE]
    n <- nrow(m)
    if(n == 0) return(c(NA, NA, NA, NA, 0))
    p <- colMeans(m)
    i <- which.max(p)
    ci <- wilson(p[i], n, ctx$level)
    c(ci[1], p[i], ci[2], NA, n)
}

## m: replicates x years of 0/1; years until the annual risk is below
## ctx$risk.limit, bootstrapped over the replicates
sum_boot <- function(m, ctx, nboot = 500){
    m <- m[stats::complete.cases(m), , drop = FALSE]
    n <- nrow(m)
    if(n == 0) return(c(NA, NA, NA, NA, 0))
    first.below <- function(mm){
        i <- which(colMeans(mm) < ctx$risk.limit)
        if(length(i) > 0) i[1] else NA_real_
    }
    b <- replicate(nboot, first.below(m[sample.int(n, n, replace = TRUE), , drop = FALSE]))
    if(all(is.na(b))) return(c(NA, NA, NA, NA, n))
    a <- (1 - ctx$level) / 2
    c(stats::quantile(b, c(a, 0.5, 1 - a), na.rm = TRUE, names = FALSE), NA, n)
}


## methods ---------------------------------------------------------------

#' Performance metrics as a data frame
#'
#' @description Converts the result of [est_metrics()] to a data frame with
#'   one row per rule and metric.
#' @param x An object of class `"met"`, see [est_metrics()].
#' @param row.names,optional Not used.
#' @param ... Not used.
#' @return A data frame with the columns `hcr`, `metric`, `loCI`, `mu`,
#'   `upCI`, `se` and `n`.
#' @export
as.data.frame.met <- function(x, row.names = NULL, optional = FALSE, ...){
    do.call(rbind, lapply(names(x), function(h){
        m <- x[[h]]
        data.frame(hcr = h, metric = rownames(m), m, row.names = NULL,
                   stringsAsFactors = FALSE)
    }))
}


#' @export
print.met <- function(x, digits = 3, ...){
    cat("Performance metrics of", length(x), "rule(s): estimate [lower, upper]\n\n")
    f <- function(v) vapply(v, function(z)
        if(is.na(z)) "NA" else format(signif(z, digits), trim = TRUE,
                                      scientific = abs(z) >= 1e7), "")
    tab <- sapply(x, function(m)
        paste0(f(m[, "mu"]), " [", f(m[, "loCI"]), ", ", f(m[, "upCI"]), "]"))
    tab <- matrix(tab, nrow = nrow(x[[1]]), dimnames = list(rownames(x[[1]]), names(x)))
    print(noquote(tab), right = TRUE)
    invisible(x)
}


#' Stability of the performance metrics with the number of replicates
#'
#' @description `est_cons_mets()` estimates the performance metrics from
#'   random subsets of the replicates, to check whether the number of
#'   replicates suffices for the metrics to be stable. All rules use the same
#'   replicates (they share the noise, see [run_mse()]).
#'
#' @param mse MSE results, see [run_mse()].
#' @param dat Data list with reference points, see [est_ref_levels()].
#' @param mets Metrics, see [est_metrics()]. Default `"all"`.
#' @param sampleSizes Proportions of the replicates to sample. Default
#'   `c(0.1, 0.25, 0.5, 0.75, 1)`.
#' @param ... Further arguments of [est_metrics()].
#'
#' @return A list with one element per sample size, each the output of
#'   [est_metrics()] for that subset.
#'
#' @export
est_cons_mets <- function(mse, dat, mets = "all",
                          sampleSizes = c(0.1, 0.25, 0.5, 0.75, 1), ...){
    nrep <- min(vapply(mse, length, integer(1)))
    lapply(sampleSizes, function(s){
        ind <- sort(sample.int(nrep, max(2, floor(s * nrep))))
        msei <- lapply(mse, function(m) m[ind])
        est_metrics(msei, dat = dat, mets = mets, ...)
    })
}


## axis label of a metric, e.g. "Risk (max. annual), last 10 years"
metric_label <- function(m){
    p <- parse_metric(m)
    if(is.null(p)) return(m)
    q <- c(catch = "Catch", relcatch = "Relative catch", cmsy = "Catch / MSY",
           aavc = "AAV of the catch", aavb = "AAV of the biomass",
           risk = "Risk", risk2 = "Risk (at least once)",
           risk3 = "Risk (max. annual)", riskssb = "Risk (SSB)",
           bbmsy = "B / Bmsy", ffmsy = "F / Fmsy", trecov = "Years to Bmsy",
           t2risk = "Years to low risk", conv = "Converged")[[p$quantity]]
    n <- sub("^[a-z]+", "", p$period)
    per <- switch(sub("[0-9]+$", "", p$period),
                  all = "", amax = ", first amax years",
                  st = ", short term", lt = ", long term",
                  first = paste0(", first ", n, " years"),
                  last = paste0(", last ", n, " years"),
                  y = paste0(", year ", n))
    paste0(q, per)
}
