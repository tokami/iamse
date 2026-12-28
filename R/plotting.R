## Plots of the MSE results
##
## All time-series plots share plot_iamse_ts(); plot_iamse_cw(), plot_iamse_b()
## and plot_iamse_f() are its catch, biomass and fishing-mortality versions
## with the arguments of earlier versions. Colours: see R/theme.R.


## the selected HCRs of an MSE result, keeping the names and the class
select_hcrs <- function(resMSE, hcrs){
    if(is.null(hcrs) || all(is.na(hcrs))) return(resMSE)
    nms <- if(is.numeric(hcrs)) names(resMSE)[hcrs] else hcrs
    miss <- setdiff(nms, names(resMSE))
    if(length(miss) > 0)
        stop("HCR(s) not in the results: ", paste(miss, collapse = ", "),
             ". Available: ", paste(names(resMSE), collapse = ", "))
    out <- resMSE[nms]
    class(out) <- c("list", "iamse")
    out
}

## reference point that a quantity is divided by on the relative scale
ts.ref <- c(CW = "MSY", TAC = "MSY", FM = "Fmsy", TSB = "Bmsy",
            SSB = "SSBmsy", ESB = "ESBmsy", R = NA)
ts.lab <- c(CW = "Catch", TAC = "TAC", FM = "Fishing mortality",
            TSB = "Total biomass", SSB = "Spawning biomass",
            ESB = "Exploitable biomass", R = "Recruitment")
ts.rlab <- c(CW = "Catch / MSY", TAC = "TAC / MSY", FM = "F / Fmsy",
             TSB = "B / Bmsy", SSB = "SSB / SSBmsy", ESB = "ESB / ESBmsy")

## one value per year and replicate: replicates x years
ts_values <- function(msei, quant, rel = FALSE, refs = NULL){
    one <- function(x){
        v <- switch(quant,
                    CW = rowSums(x$CW), FM = rowSums(x$FM),
                    TSB = x$TSBfinal, SSB = x$SSBfinal, ESB = x$ESBfinal,
                    TAC = x$TACs, R = rowSums(x$rec),
                    stop("Unknown quantity '", quant, "'. Use one of ",
                         paste(names(ts.lab), collapse = ", "), "."))
        if(rel){
            rn <- ts.ref[[quant]]
            if(is.na(rn)) stop("No reference point for '", quant, "'.")
            r <- if(!is.null(x$refs[[rn]])) x$refs[[rn]] else refs[[rn]]
            if(is.null(r)) stop("Reference point ", rn, " is missing.")
            r <- rep_len(c(r, rep(r[length(r)], max(0, length(v) - length(r)))),
                         length(v))
            v <- v / r
        }
        v
    }
    do.call(rbind, lapply(msei, one))
}

## quantiles over replicates for each year
ts_quantiles <- function(m, probs)
    apply(m, 2, stats::quantile, probs = probs, na.rm = TRUE, names = FALSE)


#' Time series of an MSE
#'
#' @description `plot_iamse_ts()` plots a quantity of the operating model over
#'   the historical period and the projection, for each harvest control rule:
#'   the median over replicates as a line and the central intervals given by
#'   `bands` as shaded bands. The historical period (the same for all rules)
#'   is drawn in the navy of the package logo on a light background.
#'   [plot_iamse_cw()], [plot_iamse_b()] and [plot_iamse_f()] are this function
#'   for catch, biomass and fishing mortality; [plot_iamse()] combines several
#'   of them.
#'
#'   Each rule keeps its colour (see [iamse_cols()]) when only some rules are
#'   plotted (`hcrs`). With up to four rules, the lines are labelled in the
#'   right margin instead of a legend.
#'
#' @param dat Data object as returned by [check_dat()], with reference points
#'   (see [est_ref_levels()]).
#' @param set Settings list used for the MSE ([check_set()]).
#' @param resMSE Result of [run_mse()].
#' @param quant Quantity to plot: `"TSB"` (total biomass, end of the year;
#'   default), `"SSB"`, `"ESB"` (spawning and exploitable biomass), `"CW"`
#'   (catch in weight), `"TAC"`, `"FM"` (annual fishing mortality) or `"R"`
#'   (recruitment).
#' @param rel Logical; relative to the reference point (catch / MSY, F /
#'   Fmsy, B / Bmsy, ...) of each replicate. Default `FALSE`.
#' @param hcrs Names or positions of the rules to plot. Default: all.
#' @param bands Widths of the central intervals over the replicates, e.g.
#'   `c(0.95, 0.5)` (default) for the 95% and 50% intervals. In the
#'   projection, the narrowest is a band and the wider ones are dotted lines,
#'   drawn for up to two rules only. `NULL` for none.
#' @param med Logical; draw the median. Default `TRUE`.
#' @param reps Numbers of replicates to draw as thin lines ("spaghetti").
#'   Default `NULL`, none.
#' @param ref Logical; draw the reference point (a line at 1 for `rel =
#'   TRUE`; Blim as well if `dat$ref$Blim` exists and `quant = "TSB"`).
#'   Default `TRUE`.
#' @param hist Logical; draw the historical period. Default `TRUE`.
#' @param direct.labels Logical; label the rules in the right margin. Default
#'   `NULL`: if there are at most four rules.
#' @param plot.legend Logical; draw a legend. Default `NULL`: if the rules are
#'   not labelled directly and there is more than one.
#' @param labs Labels of the rules. Default: their names.
#' @param cols Colours of all rules of `resMSE` (not only of `hcrs`). Default
#'   [iamse_cols()].
#' @param ylim,xlim Axis limits (x in calendar years, see `dat$startYear`).
#'   Default: from the data, y starting at 0.
#' @param xlab,ylab Axis labels.
#' @param xaxt,yaxt `"n"` suppresses the axis.
#' @param leg.pos,leg.ncol,leg.cex,leg.bg Position, columns, size and
#'   background of the legend.
#' @param main Title. Default none.
#'
#' @return Invisibly, a list with the medians (rules x years).
#'
#' @seealso [plot_iamse()], [plot_iamse_kobe()], [plot_iamse_boxplot()],
#'   [iamse_cols()]
#' @export
plot_iamse_ts <- function(dat, set, resMSE, quant = "TSB", rel = FALSE,
                         hcrs = NULL, bands = c(0.95, 0.5), med = TRUE,
                         reps = NULL, ref = TRUE, hist = TRUE,
                         direct.labels = NULL, plot.legend = NULL,
                         labs = NULL, cols = NULL, ylim = NULL, xlim = NULL,
                         xlab = "Year", ylab = NULL, xaxt = "s", yaxt = "s",
                         leg.pos = "topleft", leg.ncol = 1, leg.cex = 0.85,
                         leg.bg = NA, main = NULL){
    all <- names(resMSE)
    res <- select_hcrs(resMSE, hcrs)
    nms <- names(res)
    nh <- length(nms)
    colsA <- hcr_cols(all, nms, cols)
    ltys <- hcr_lty(all, nms)
    if(is.null(labs)) labs <- nms
    ny <- dat$ny
    nysim <- set$nysim
    nyall <- ny + nysim
    refs <- extend_refs(dat$ref, nyall)

    vals <- lapply(res, function(m) ts_values(m, quant, rel, refs)[, 1:nyall, drop = FALSE])
    bands <- sort(bands, decreasing = TRUE)
    probs <- unlist(lapply(bands, function(b) c((1 - b) / 2, 1 - (1 - b) / 2)))
    qs <- lapply(vals, function(m) ts_quantiles(m, c(0.5, probs)))

    if(is.null(ylab)) ylab <- if(rel) ts.rlab[[quant]] else ts.lab[[quant]]
    ## x: calendar years (dat$startYear)
    yoff <- year_off(dat)
    x <- seq_len(nyall) + yoff
    if(is.null(xlim)) xlim <- range(x)
    refline <- NULL
    if(ref){
        if(rel){
            refline <- list(list(y = rep(1, nyall), lab = sub(".* / ", "", ylab)))
        }else if(!is.na(ts.ref[quant]) && !is.null(refs[[ts.ref[[quant]]]])){
            refline <- list(list(y = refs[[ts.ref[[quant]]]][1:nyall],
                                 lab = ts.ref[[quant]]))
            if(quant == "TSB" && !is.null(refs$Blim))
                refline[[2]] <- list(y = refs$Blim[1:nyall], lab = "Blim")
        }
    }
    if(is.null(ylim)){
        ## the narrowest band and the medians set the scale: a wide outer
        ## interval of one rule must not squash all others
        ## (up to 2.5 times the highest median)
        nb <- length(bands)
        fin <- function(x) max(x[is.finite(x)], 0)
        tmed <- fin(c(unlist(lapply(qs, function(q) q[1, ])),
                      unlist(lapply(refline, `[[`, "y"))))
        tband <- fin(c(unlist(lapply(qs, function(q) q[if(nb) 2 * nb + 1 else 1, ])),
                       if(length(reps)) unlist(lapply(vals, function(m) m[reps, ]))))
        ylim <- c(0, 1.05 * max(tmed, min(tband, 2.5 * tmed)))
        if(!is.finite(ylim[2]) || ylim[2] == 0) ylim[2] <- 1
    }

    if(is.null(direct.labels)) direct.labels <- nh <= 4
    if(is.null(plot.legend)) plot.legend <- !direct.labels && nh > 1
    if(direct.labels){
        need <- max(graphics::strwidth(labs, units = "inches", cex = 0.8)) /
            graphics::par("csi") + 1.2
        op <- graphics::par(mar = replace(graphics::par("mar"), 4,
                                          max(graphics::par("mar")[4], need)))
        on.exit(graphics::par(op), add = TRUE)
    }

    empty_panel(xlim, ylim, xlab = xlab, ylab = ylab, xaxt = xaxt, yaxt = yaxt,
                main = main)
    usr <- graphics::par("usr")
    ink <- iamse_col("ink")
    xh <- 1:ny
    xs <- ny:nyall

    ## historical period: background and the (common) median
    if(hist){
        graphics::rect(usr[1], usr[3], ny + yoff, usr[4], col = iamse_col("hist"),
                       border = NA)
        graphics::abline(h = graphics::axTicks(2), col = "white", lwd = 1)
        q <- qs[[1]]
        if(length(bands))
            for(k in seq_along(bands))
                band(x[xh], q[2 * k, xh], q[2 * k + 1, xh],
                     grDevices::adjustcolor(ink, 0.10 + 0.08 * (k - 1)))
        if(med) graphics::lines(x[xh], q[1, xh], col = ink, lwd = 2)
    }
    graphics::abline(v = ny + yoff, col = iamse_col("muted"), lty = 3)
    graphics::text(ny + yoff, usr[4], "  projection", adj = c(0, 1.2),
                   col = iamse_col("muted"), cex = 0.75)

    ## reference points: step lines (they may vary over the years)
    for(r in refline){
        graphics::lines(x, r$y, type = "s", lty = 2,
                        col = iamse_col("ref"))
        graphics::text(x[1], r$y[1], r$lab, adj = c(0, -0.4), cex = 0.75,
                       col = iamse_col("muted"))
    }

    ## projection: bands, replicates, medians
    ## the narrowest interval is filled, wider ones are thin edge lines, so
    ## that the bands of several rules do not mix into a muddy colour
    for(i in seq_len(nh)){
        q <- qs[[i]]
        nb <- length(bands)
        if(nb){
            band(x[xs], q[2 * nb, xs], q[2 * nb + 1, xs],
                 grDevices::adjustcolor(colsA[i], if(nh > 1) 0.16 else 0.22))
            ## wider intervals only for one or two rules, else too busy
            for(k in seq_len(if(nh <= 2) nb - 1 else 0)){
                graphics::lines(x[xs], q[2 * k, xs], col = colsA[i], lwd = 0.8, lty = 3)
                graphics::lines(x[xs], q[2 * k + 1, xs], col = colsA[i], lwd = 0.8, lty = 3)
            }
        }
    }
    if(length(reps))
        for(i in seq_len(nh))
            for(r in reps[reps <= nrow(vals[[i]])])
                graphics::lines(x[xs], vals[[i]][r, xs], col = colsA[i], lwd = 0.7,
                                lty = 1)
    if(med)
        for(i in seq_len(nh))
            graphics::lines(x[xs], qs[[i]][1, xs], col = colsA[i], lwd = 2,
                            lty = ltys[i])

    if(direct.labels)
        margin_labels(vapply(qs, function(q) q[1, nyall], 0), labs, colsA)
    if(plot.legend)
        iamse_legend(leg.pos, labs, colsA, lty = ltys, ncol = leg.ncol,
                     cex = leg.cex, bg = leg.bg)

    invisible(list(median = do.call(rbind, lapply(qs, function(q) q[1, ]))))
}


#' Plot trade-offs between IAMSE performance metrics
#'
#' `plot_iamse_tradeoff()` produces a two-dimensional trade-off plot for
#' performance metrics summarising IAMSE management strategy evaluation
#' (MSE) results. Each point usually represents a harvest control rule (HCR),
#' positioned according to two selected metrics (e.g. average catch vs. risk
#' of falling below a biomass limit).
#'
#' The function takes the output from [est_metrics()] and plots one metric on
#' the x-axis and another on the y-axis, optionally with a legend identifying
#' the different HCRs.
#'
#' @param mets Data frame or list returned by [est_metrics()], containing
#'   performance metrics for each HCR (and possibly for each stock or scenario).
#'   The object must include columns with the names specified in `metrics`.
#' @param metrics Character vector of length two specifying the names of the
#'   metrics to plot on the x- and y-axes, respectively. Default is
#'   `c("catch", "risk")`. See [est_metrics()] for available metric
#'   names.
#' @param hcrs Optional character vector or numeric indices specifying which
#'   HCRs to include in the trade-off plot. If `NA` (default), all HCRs in
#'   `mets` are plotted.
#' @param plot.legend Logical; draw a legend identifying the plotted HCRs.
#'   Default `NULL`: if the points are not labelled (`point.labels`).
#' @param point.labels Logical; label each point with the name of its HCR.
#'   Default `NULL`: if there are at most four HCRs.
#' @param xlim Optional numeric vector of length two giving the x-axis limits.
#'   If `NULL` (default), limits are chosen automatically based on the selected
#'   metric. A single element may be `NA` to keep the automatic limit on that
#'   side only.
#' @param ylim As `xlim`, for the y axis.
#' @param labs Optional character vector (or list of expressions) giving the
#'   legend labels. If `NULL` (default), `names(mets)` are used.
#' @param cols Optional vector of colours, one per HCR of `mets` (also when
#'   only some are selected with `hcrs`), recycled if shorter. If `NULL`
#'   (default), [iamse_cols()].
#' @param pchs Optional vector of plotting symbols, one per HCR, recycled if
#'   shorter. Default `21` (filled circle with a white ring) for all.
#' @param alpha Opacity of the uncertainty boxes. Default `0.2`.
#' @param uncert.type How the uncertainty around each point is drawn:
#'   `"box"` (default) fills the rectangle spanned by the two metrics'
#'   intervals, `"cross"` draws the two intervals as crossing segments. May be
#'   a vector of length `nms` to mix the two, which is useful when one rule
#'   has a much wider interval than the rest.
#' @param cross.hcrs Optional character vector of HCR names to draw as crosses
#'   regardless of `uncert.type`.
#' @param connect Optional character vector, or list of such vectors, naming
#'   HCRs to be joined by a line in the order given. Use it to show how a
#'   trade-off moves along a series of rules, e.g. decreasing catch fractiles.
#' @param cols.connect Colour(s) of the connecting lines, recycled over
#'   `connect`. Default `"grey80"`.
#' @param shade Optional numeric vector of length two or three. The first two
#'   elements shade a range on the x axis (e.g. a rebuilding-time window);
#'   a third element adds a vertical reference line. Non-finite entries are
#'   ignored, so an undefined rebuilding time simply shades nothing.
#' @param xlab,ylab Axis labels. If `NULL` (default), the metric names are
#'   used.
#' @param yaxt,xaxt Axis type passed to [graphics::plot()], e.g. `"n"` to
#'   suppress the axis when several panels share it. Default `"s"`.
#' @param leg.pos,leg.ncol,leg.cex Position, number of columns and character
#'   expansion of the legend.
#'
#' @return This function is called for its side effect of producing a plot.
#'   Invisibly returns `NULL`.
#'
#' @export
plot_iamse_tradeoff <- function(mets, metrics = c("catch", "risk"),
                               hcrs=NA, plot.legend = NULL,
                               point.labels = NULL,
                               xlim = NULL, ylim = NULL,
                               labs = NULL, cols = NULL, pchs = NULL,
                               alpha = 0.2,
                               uncert.type = c("box", "cross"),
                               cross.hcrs = NULL,
                               connect = NULL, cols.connect = "#C9D1DC",
                               shade = NULL,
                               xlab = NULL, ylab = NULL,
                               yaxt = "s", xaxt = "s",
                               leg.pos = "topright", leg.ncol = 1,
                               leg.cex = 0.85){
    allnms <- names(mets)
    if(any(!is.na(hcrs))){
        metsnew <- vector("list",length(hcrs))
        for(i in 1:length(hcrs)){
            hcri <- hcrs[i]
            metsnew[[i]] <- mets[[hcri]]
        }
        names(metsnew) <- if(is.numeric(hcrs)) names(mets)[hcrs] else hcrs
        mets <- metsnew
    }
    ## vars
    nms <- length(mets)
    allmets <- rownames(mets[[1]])
    xvar <- metrics[2]
    yvar <- metrics[1]
    idx <- which(xvar == allmets)
    idy <- which(yvar == allmets)

    cols <- unname(hcr_cols(allnms, names(mets), cols))
    colsL <- sapply(cols, function(x) grDevices::adjustcolor(x, alpha))
    if(is.null(pchs)) pchs <- rep(21, nms) else pchs <- rep_len(pchs, nms)
    if(is.null(point.labels)) point.labels <- nms <= 4
    if(is.null(plot.legend)) plot.legend <- !point.labels

    ## how to draw the uncertainty of each HCR
    utype <- rep_len(match.arg(uncert.type, several.ok = TRUE), nms)
    if(!is.null(cross.hcrs)) utype[names(mets) %in% cross.hcrs] <- "cross"

    ## a misspelt or missing metric is an error, not an empty panel
    if(length(metrics) < 2)
        stop("'metrics' needs two metric names: c(y, x).")
    for(var in c(xvar, yvar)){
        if(is.na(var) || !var %in% allmets)
            stop("Metric '", var, "' is not in 'mets'. Available: ",
                 paste(allmets, collapse = ", "))
    }

    ## axis limits: automatic, with either end optionally fixed by the user.
    ## Confidence intervals of some metrics are infinite when there are few
    ## replicates, so only finite values are used to set the range.
    finitevals <- function(var){
        v <- unlist(lapply(mets, function(x) x[allmets == var, 1:3]))
        v[is.finite(v)]
    }
    autolim <- function(var) c(0.9, 1.1) * range(finitevals(var))

    ## A metric can be undefined for every HCR - a rebuilding time when no
    ## replicate ever fell below the reference level, for instance. Draw an
    ## annotated empty panel rather than aborting: the caller is usually part
    ## way through a multi-panel figure.
    for(var in c(xvar, yvar)){
        if(length(finitevals(var)) == 0){
            warning("None of the values of '", var, "' are finite; ",
                    "the panel is left empty.")
            plot(0, 0, type = "n", xlab = if(is.null(xlab)) metric_label(xvar) else xlab,
                 ylab = if(is.null(ylab)) metric_label(yvar) else ylab,
                 xaxt = "n", yaxt = "n", bty = "n")
            graphics::text(0, 0, paste0("'", var, "' undefined\nfor all HCRs"),
                           col = iamse_col("muted"))
            return(invisible(NULL))
        }
    }
    ## A user-supplied limit wins, except where it is not a usable number:
    ## NA means "keep the automatic limit on this side", and an infinite limit
    ## (which is what range() returns over a metric whose confidence interval
    ## is undefined) would otherwise kill the plot.
    fixlim <- function(auto, user, what){
        if(is.null(user)) return(auto)
        user <- rep_len(as.numeric(user), 2)
        if(any(is.infinite(user)))
            warning("Non-finite ", what, " supplied; using the automatic limit ",
                    "on that side instead.")
        c(if(is.finite(user[1])) user[1] else auto[1],
          if(is.finite(user[2])) user[2] else auto[2])
    }
    xlim <- fixlim(autolim(xvar), xlim, "xlim")
    ylim <- fixlim(autolim(yvar), ylim, "ylim")
    ## 'shade' often comes from rebuilding-time metrics, which are NA or
    ## infinite whenever a replicate never reaches the target. Coerce (it may
    ## arrive as a one-row data frame) and use only the finite entries, so that
    ## an undefined rebuilding time greys out nothing instead of making the
    ## axis limits non-finite.
    if(!is.null(shade)){
        shade <- as.numeric(unlist(shade))
        if(!any(is.finite(shade))){
            warning("'shade' has no finite values; nothing is shaded.")
            shade <- NULL
        }else{
            xlim <- range(c(xlim, shade[is.finite(shade)]))
        }
    }

    ## metric specific settings
    if(grepl("converged", xvar)) xlim <- c(0,100)
    if(grepl("converged", yvar)) ylim <- c(0,100)
    if(is.null(xlab)) xlab <- metric_label(xvar)
    if(is.null(ylab)) ylab <- metric_label(yvar)

    ## plot
    empty_panel(xlim, ylim, xlab = xlab, ylab = ylab, xaxt = xaxt, yaxt = yaxt)

    ## shaded range on the x axis (e.g. a rebuilding-time window)
    if(!is.null(shade)){
        if(length(shade) >= 2 && all(is.finite(shade[1:2])))
            polygon(c(shade[1], shade[2], shade[2], shade[1]),
                    c(rep(ylim[1] - abs(ylim[1]) - 1e6, 2),
                      rep(ylim[2] + abs(ylim[2]) + 1e6, 2)),
                    col = grDevices::adjustcolor(iamse_col("muted"), 0.15), border = NA)
        if(length(shade) >= 3 && is.finite(shade[3]))
            abline(v = shade[3], lty = 2, col = iamse_col("ref"))
    }

    ## metric specific lines
    refc <- iamse_col("ref")
    ## relative quantities at 1, risks at 5%
    one <- "^(relcatch|cmsy|bbmsy|ffmsy)(_|$)"
    risk <- "^risk[0-9a-z]*(_|$)"
    if(grepl(one, xvar)) abline(v = 1, lty = 2, col = refc)
    if(grepl(one, yvar)) abline(h = 1, lty = 2, col = refc)
    if(grepl(risk, xvar)) abline(v = 0.05, lty = 2, col = refc)
    if(grepl(risk, yvar)) abline(h = 0.05, lty = 2, col = refc)

    ## uncertainty
    for(i in 1:nms){
        xs <- mets[[i]][idx,1:3]
        ys <- mets[[i]][idy,1:3]
        if(utype[i] == "cross"){
            segments(x0 = xs[1], y0 = ys[2], x1 = xs[3], y1 = ys[2], col=cols[i], lwd=1.5)
            segments(x0 = xs[2], y0 = ys[1], x1 = xs[2], y1 = ys[3], col=cols[i], lwd=1.5)
        }else{
            polygon(c(xs[1],xs[3],xs[3],xs[1]),
                    c(ys[1],ys[1],ys[3],ys[3]),
                    col = colsL[i], border = NA)
        }
    }

    ## lines joining related HCRs
    if(length(connect) > 0){
        if(!inherits(connect,"list")) connect <- list(connect)
        cols.connect <- rep_len(cols.connect, length(connect))
        for(i in 1:length(connect)){
            sel <- mets[match(connect[[i]], names(mets), nomatch = 0)]
            if(length(sel) < 2) next
            lines(sapply(sel, function(x) x[idx,2]),
                  sapply(sel, function(x) x[idy,2]),
                  ty = "b", pch = NA, col = cols.connect[i])
        }
    }

    ## point estimates on top
    labs <- if(is.null(labs)) names(mets) else labs
    for(i in 1:nms){
        if(pchs[i] %in% 21:25){
            points(mets[[i]][idx,2], mets[[i]][idy,2], bg = cols[i],
                   col = "white", lwd = 1.5, pch = pchs[i], cex = 1.6)
        }else points(mets[[i]][idx,2], mets[[i]][idy,2],
                     col = cols[i], pch = pchs[i], cex = 1.5)
        if(point.labels)
            halo_text(mets[[i]][idx,2], mets[[i]][idy,2], labs[i], pos = 4,
                      offset = 0.7, cex = 0.8, xpd = TRUE)
    }

    if(plot.legend)
        iamse_legend(leg.pos, labs, cols, lwd = NA, lty = NA, pch = 16,
                     ncol = leg.ncol, cex = leg.cex, bg = "white", pt.cex = 1.3)
    invisible(NULL)
}



#' Plot IAMSE diagnostic / uncertainty quantities
#'
#' `plot_iamse_quant()` visualises selected diagnostic or uncertainty-related
#' quantities computed from an IAMSE management strategy evaluation. Typical
#' examples include the variability of biomass and fishing mortality relative
#' to reference points, or the variability of catch over time.
#'
#' The function extracts the specified quantities for each harvest control
#' rule (HCR) and produces a comparative plot (e.g. one panel per quantity or
#' grouped bars by HCR, depending on the internal implementation). Optional
#' horizontal reference lines can be added to facilitate interpretation.
#'
#' @param dat Data object as returned by [check_dat()], containing life-history
#'   and reference-point information used in the MSE.
#' @param set Settings list as returned by [check_set()] and modified for the
#'   MSE run (e.g. containing `nysim`, `nrep`, and `hcr`).
#' @param resMSE Result object returned by [run_mse()], containing simulated
#'   time series for each HCR and replicate.
#' @param hcrs Optional character vector or numeric indices specifying which
#'   HCRs to include in the plot. If `NULL` (default), all HCRs present in
#'   `set$hcr` (and `resMSE`) are used.
#' @param quants Character vector specifying the names of the quantities to
#'   plot. Defaults to `c("bpbmsy.sd", "fmfmsy.sd", "cp.sd")`, which typically
#'   correspond to the standard deviation of biomass relative to B\eqn{_{MSY}},
#'   fishing mortality relative to F\eqn{_{MSY}}, and catch performance (or a
#'   related quantity). The available names depend on how summary statistics
#'   were computed upstream.
#' @param hline Optional numeric value or vector giving horizontal reference
#'   line(s) to be added to the plot (e.g. a threshold or target level). If
#'   `NULL` (default), no reference lines are drawn.
#' @param plot.legend Logical; if `TRUE` (default), add a legend identifying
#'   the plotted HCRs.
#'
#' @return This function is called for its side effect of producing a plot.
#'   Invisibly returns `NULL`.
#'
#' @export
plot_iamse_quant <- function(dat, set, resMSE, hcrs=NULL,
                            quants = c("bpbmsy.sd","fmfmsy.sd","cp.sd"),
                          hline=NULL, plot.legend = TRUE) {

    if(is.null(hcrs)){
        hcr <- names(resMSE)
        spicthcr <- which("spict" == unlist(lapply(strsplit(hcr,"-"), "[[", 1)))
    }else spicthcr <- hcrs



    nspict <- length(spicthcr)
    nquants <- length(quants)
    quant1 <- quant2 <- quant3 <- quant4 <- list()
    for(i in 1:nspict){
        ind <- spicthcr[i]
        quant1[[i]] <- apply(do.call(rbind,lapply(resMSE[[ind]], function(x) x$tacs[[quants[1]]])), 2, mean, na.rm=TRUE)
        if(nquants > 1) quant2[[i]] <- apply(do.call(rbind,lapply(resMSE[[ind]], function(x) x$tacs[[quants[2]]])), 2, mean, na.rm=TRUE)
        if(nquants > 2) quant3[[i]] <- apply(do.call(rbind,lapply(resMSE[[ind]], function(x) x$tacs[[quants[3]]])), 2, mean, na.rm=TRUE)
        if(nquants > 3) quant4[[i]] <- apply(do.call(rbind,lapply(resMSE[[ind]], function(x) x$tacs[[quants[4]]])), 2, mean, na.rm=TRUE)
    }

    cols <- unname(hcr_cols(names(resMSE), names(resMSE)[spicthcr]))
    years <- 1:set$nysim

    opar <- iamse_par(mfrow=c(length(quants),1),mar=c(0.5,5,0.5,1), oma = c(4,0,0.5,0))
    on.exit(par(opar))
    ## BpBmsy
    xaxt <- ifelse(nquants==1,"s","n")
    xlab <- ifelse(nquants==1,"Time","")
    plot(years, quant1[[1]], ty='n',
         ylim=range(0,unlist(quant1)),
         ylab="", xlab = xlab, xaxt=xaxt)
    abline(h=0,lty=2)
    if(!is.null(hline)) abline(h=hline)
    for(i in 1:nspict) lines(years, quant1[[i]], col = cols[i], lwd=1.5)
    mtext(quants[1],2,3)
    ## legend
    legend("topright", legend=names(resMSE)[spicthcr],
           col=cols, bty="n", lwd=2,lty=1)
    box()
    ## FmFmsy
    xaxt <- ifelse(nquants==2,"s","n")
    xlab <- ifelse(nquants==2,"Time","")
    if(nquants > 1){
        plot(years, quant2[[1]], ty='n',
             ylim=range(0,unlist(quant2)),
             ylab="", xlab = xlab, xaxt=xaxt)
    abline(h=0,lty=2)
    if(!is.null(hline)) abline(h=hline)
    for(i in 1:nspict) lines(years, quant2[[i]], col = cols[i], lwd=1.5)
    mtext(quants[2],2,3)
    box()
    }
    ## Cp
    xaxt <- ifelse(nquants==3,"s","n")
    xlab <- ifelse(nquants==3,"Time","")
    if(nquants > 2){
        plot(years, quant3[[1]], ty='n',
             ylim=range(0,unlist(quant3)),
             ylab="", xlab = xlab, xaxt=xaxt)
    abline(h=0,lty=2)
    if(!is.null(hline)) abline(h=hline)
    for(i in 1:nspict) lines(years, quant3[[i]], col = cols[i], lwd=1.5)
    mtext(quants[3],2,3)
    }

    box()

}



## arguments of the catch, biomass and F plots of earlier versions
legacy_ts <- function(dat, set, resMSE, quant, trendline, uncert, med, hcrs,
                      ylim, plot.legend, labs, cols, yaxt, xaxt, leg.pos,
                      leg.ncol, leg.cex, leg.bg, ylab, xlab, ...){
    reps <- if(isTRUE(trendline)) 1 else if(is.numeric(trendline)) trendline else NULL
    plot_iamse_ts(dat, set, resMSE, quant = quant, hcrs = hcrs,
                 bands = if(uncert) c(0.95, 0.5) else NULL, med = med,
                 reps = reps, ylim = ylim, plot.legend = plot.legend,
                 labs = labs, cols = cols, yaxt = yaxt, xaxt = xaxt,
                 leg.pos = leg.pos, leg.ncol = leg.ncol, leg.cex = leg.cex,
                 leg.bg = leg.bg, ylab = ylab, xlab = xlab, ...)
}


#' Catch, biomass and fishing mortality of an MSE
#'
#' @description Time series of catch (`plot_iamse_cw()`), total biomass
#'   (`plot_iamse_b()`) and fishing mortality (`plot_iamse_f()`) for each
#'   harvest control rule: median and 95% and 50% intervals over replicates.
#'   They are [plot_iamse_ts()] with `quant = "CW"`, `"TSB"` and `"FM"`; see
#'   there for the further arguments (`...`), e.g. `rel = TRUE` for catch /
#'   MSY, B / Bmsy and F / Fmsy.
#'
#' @param dat,set,resMSE Data, settings and result of [run_mse()].
#' @param trendline `TRUE` or numbers of replicates to draw as thin lines.
#'   Default `FALSE`.
#' @param uncert Logical; draw the intervals. Default `TRUE`.
#' @param med Logical; draw the median. Default `TRUE`.
#' @param hcrs Names or positions of the rules to plot. Default: all.
#' @param ylim Limits of the y axis.
#' @param plot.legend Logical; legend. Default `NULL`, see [plot_iamse_ts()].
#' @param labs,cols Labels and colours of the rules.
#' @param yaxt,xaxt `"n"` suppresses the axis.
#' @param lty.trend Not used, kept for compatibility.
#' @param leg.pos,leg.ncol,leg.cex,leg.bg Legend position, columns, size and
#'   background.
#' @param ylab,xlab Axis labels.
#' @param ... Further arguments to [plot_iamse_ts()].
#'
#' @return Invisibly, the medians, see [plot_iamse_ts()].
#' @seealso [plot_iamse()], [plot_iamse_ts()]
#' @examples
#' \donttest{
#' data(stocklist)
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' set <- check_set()
#' set$nysim <- 10; set$nrep <- 10
#' set$noise$time$R <- c(0.5, 0.3, 1)
#' dat <- est_ref_levels(dat, set, stochastic = FALSE)
#' set$hcr <- list(def_hcr_ref(set. = set), def_hcr_ref(consF = "fmsy", set. = set))
#' res <- run_mse(dat, set, verbose = FALSE)
#' plot_iamse_b(dat, set, res)
#' plot_iamse_f(dat, set, res, rel = TRUE)
#' }
#' @name plot_iamse_cw
#' @export
plot_iamse_cw <- function(dat, set, resMSE,
                         trendline = FALSE, uncert = TRUE, med = TRUE,
                         hcrs = NA, ylim = NULL, plot.legend = NULL,
                         labs = NULL, cols = NULL,
                         yaxt = "s", xaxt = "s", lty.trend = 3,
                         leg.pos = "topleft", leg.ncol = 1,
                         leg.cex = 0.85, leg.bg = NA,
                         ylab = NULL, xlab = "Year", ...) {
    legacy_ts(dat, set, resMSE, "CW", trendline, uncert, med, hcrs, ylim,
              plot.legend, labs, cols, yaxt, xaxt, leg.pos, leg.ncol, leg.cex,
              leg.bg, ylab, xlab, ...)
}

#' @rdname plot_iamse_cw
#' @export
plot_iamse_b <- function(dat, set, resMSE,
                        trendline = FALSE, uncert = TRUE, med = TRUE,
                        hcrs = NA, ylim = NULL, plot.legend = NULL,
                        labs = NULL, cols = NULL,
                        yaxt = "s", xaxt = "s", lty.trend = 3,
                        leg.pos = "topleft", leg.ncol = 1,
                        leg.cex = 0.85, leg.bg = NA,
                        ylab = NULL, xlab = "Year", ...) {
    legacy_ts(dat, set, resMSE, "TSB", trendline, uncert, med, hcrs, ylim,
              plot.legend, labs, cols, yaxt, xaxt, leg.pos, leg.ncol, leg.cex,
              leg.bg, ylab, xlab, ...)
}

#' @rdname plot_iamse_cw
#' @export
plot_iamse_f <- function(dat, set, resMSE,
                        trendline = FALSE, uncert = TRUE, med = TRUE,
                        hcrs = NA, ylim = NULL, plot.legend = NULL,
                        labs = NULL, cols = NULL,
                        yaxt = "s", xaxt = "s", lty.trend = 3,
                        leg.pos = "topleft", leg.ncol = 1,
                        leg.cex = 0.85, leg.bg = NA,
                        ylab = NULL, xlab = "Year", ...) {
    legacy_ts(dat, set, resMSE, "FM", trendline, uncert, med, hcrs, ylim,
              plot.legend, labs, cols, yaxt, xaxt, leg.pos, leg.ncol, leg.cex,
              leg.bg, ylab, xlab, ...)
}


#' Overview of an MSE
#'
#' @description `plot_iamse()` draws several time series of an MSE one above
#'   the other with a common time axis and a single legend: by default
#'   fishing mortality, catch and total biomass, see [plot_iamse_ts()].
#'
#' @param dat,set,resMSE Data, settings and result of [run_mse()].
#' @param what Quantities, see `quant` in [plot_iamse_ts()]. Default
#'   `c("FM", "CW", "TSB")`.
#' @param rel Logical; relative to the reference points. Default `FALSE`.
#' @param hcrs Names or positions of the rules to plot. Default: all.
#' @param ... Further arguments to [plot_iamse_ts()], e.g. `bands` or `cols`.
#'
#' @return Invisibly `NULL`. The graphical parameters are restored.
#' @seealso [plot_iamse_ts()], [plot_iamse_kobe()], [plot_iamse_tradeoff()]
#' @examples
#' \donttest{
#' data(stocklist)
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' set <- check_set()
#' set$nysim <- 10; set$nrep <- 10
#' set$noise$time$R <- c(0.5, 0.3, 1)
#' dat <- est_ref_levels(dat, set, stochastic = FALSE)
#' set$hcr <- list(def_hcr_ref(set. = set),
#'                 def_hcr_ref(consF = "fmsy", set. = set),
#'                 def_hcr_ref(fracFmsy = 0.5, set. = set))
#' res <- run_mse(dat, set, verbose = FALSE)
#' plot_iamse(dat, set, res)
#' plot_iamse(dat, set, res, rel = TRUE)
#' }
#' @export
plot_iamse <- function(dat, set, resMSE, what = c("FM", "CW", "TSB"),
                      rel = FALSE, hcrs = NULL, ...){
    n <- length(what)
    res <- select_hcrs(resMSE, hcrs)
    nh <- length(res)
    ## legend above the panels: as many columns as fit the figure
    if(nh > 4){
        lw <- max(graphics::strwidth(names(res), units = "inches", cex = 0.85)) +
            0.4   ## line symbol and gap
        lcol <- max(1, min(nh, floor(0.95 * graphics::par("din")[1] / lw)))
        lrow <- ceiling(nh / lcol)
    }
    op <- iamse_par(mfrow = c(n, 1),
                    oma = c(3, 0, if(nh > 4) 0.6 + 1.25 * lrow else 0.5, 0),
                    mar = c(0.6, 4.2, 0.6, 1))
    on.exit(graphics::par(op))
    for(k in seq_len(n)){
        plot_iamse_ts(dat, set, resMSE, quant = what[k], rel = rel, hcrs = hcrs,
                     xlab = "", xaxt = if(k == n) "s" else "n",
                     plot.legend = FALSE, direct.labels = nh <= 4, ...)
    }
    graphics::mtext("Year", side = 1, line = 1.8, outer = TRUE,
                    col = iamse_col("ink"), cex = 0.8)
    if(nh > 4){
        all <- names(resMSE)
        graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0),
                      mar = c(0, 0, 0, 0), new = TRUE)
        graphics::plot.new()
        iamse_legend("top", names(res), hcr_cols(all, names(res)),
                     lty = hcr_lty(all, names(res)), ncol = lcol,
                     xpd = NA)
    }
    invisible(NULL)
}


#' Kobe plot of an MSE
#'
#' @description `plot_iamse_kobe()` shows the stock status, \eqn{B/B_{MSY}}
#'   against \eqn{F/F_{MSY}}: the median trajectory of each harvest control
#'   rule over the projection (a point marks its end) and, in navy, the
#'   historical period. The quadrants are tinted: overfished and subject to
#'   overfishing (top left), and neither (bottom right).
#'
#' @param dat,set,resMSE Data, settings and result of [run_mse()].
#' @param hcrs Names or positions of the rules to plot. Default: all.
#' @param hist Number of the last historical years to draw. Default `10`;
#'   `0` for none.
#' @param cols Colours of all rules. Default [iamse_cols()].
#' @param xlim,ylim Axis limits.
#' @param plot.legend Logical; legend. Default `TRUE`.
#' @param leg.pos Legend position. Default `"topright"`.
#'
#' @return Invisibly `NULL`.
#' @seealso [plot_iamse()], [plot_iamse_ts()]
#' @export
plot_iamse_kobe <- function(dat, set, resMSE, hcrs = NULL, hist = 10,
                           cols = NULL, xlim = NULL, ylim = NULL,
                           plot.legend = TRUE, leg.pos = "topright"){
    all <- names(resMSE)
    res <- select_hcrs(resMSE, hcrs)
    nms <- names(res)
    colsA <- hcr_cols(all, nms, cols)
    ny <- dat$ny
    nyall <- ny + set$nysim
    refs <- extend_refs(dat$ref, nyall)
    med <- function(m) apply(m[, 1:nyall, drop = FALSE], 2, stats::median, na.rm = TRUE)
    bb <- lapply(res, function(m) med(ts_values(m, "TSB", TRUE, refs)))
    ff <- lapply(res, function(m) med(ts_values(m, "FM", TRUE, refs)))
    yh <- if(hist > 0) max(1, ny - hist + 1):ny else integer(0)
    ys <- ny:nyall
    if(is.null(xlim)) xlim <- c(0, max(2, 1.05 * unlist(lapply(bb, `[`, c(yh, ys))), na.rm = TRUE))
    if(is.null(ylim)) ylim <- c(0, max(2, 1.05 * unlist(lapply(ff, `[`, c(yh, ys))), na.rm = TRUE))
    empty_panel(xlim, ylim, xlab = "B / Bmsy", ylab = "F / Fmsy", grid = FALSE)
    usr <- graphics::par("usr")
    tint <- function(x0, x1, y0, y1, col)
        graphics::rect(x0, y0, x1, y1, col = grDevices::adjustcolor(col, 0.12),
                       border = NA)
    tint(usr[1], 1, 1, usr[4], "#C0392B")           ## overfished, overfishing
    tint(1, usr[2], usr[3], 1, "#2E8B57")           ## neither
    tint(usr[1], 1, usr[3], 1, "#D4A017")
    tint(1, usr[2], 1, usr[4], "#D4A017")
    graphics::abline(v = 1, h = 1, col = iamse_col("ref"), lty = 2)
    ink <- iamse_col("ink")
    if(length(yh) > 1){
        graphics::lines(bb[[1]][yh], ff[[1]][yh], col = ink, lwd = 1.5)
        graphics::points(bb[[1]][yh[1]], ff[[1]][yh[1]], pch = 21, bg = "white",
                         col = ink, cex = 0.9)
    }
    for(i in seq_along(nms)){
        graphics::lines(bb[[i]][ys], ff[[i]][ys], col = colsA[i], lwd = 2)
        n <- length(ys)
        graphics::points(bb[[i]][ys[n]], ff[[i]][ys[n]], pch = 21, bg = colsA[i],
                         col = "white", lwd = 1.5, cex = 1.5)
    }
    if(plot.legend)
        iamse_legend(leg.pos, c(if(length(yh) > 1) "history", nms),
                     c(if(length(yh) > 1) ink, colsA), bg = "white")
    invisible(NULL)
}


#' Distributions over replicates
#'
#' @description `plot_iamse_boxplot()` compares the harvest control rules by
#'   the distribution over replicates of a quantity averaged over years, by
#'   default over the projection: one box per rule (median, quartiles,
#'   whiskers to 1.5 times the interquartile range).
#'
#' @param dat,set,resMSE Data, settings and result of [run_mse()].
#' @param quant Quantity, see [plot_iamse_ts()]. Default `"CW"`.
#' @param rel Logical; relative to the reference points. Default `FALSE`.
#' @param years Years to average over. Default: the projection.
#' @param stat Function that summarises the years of a replicate. Default
#'   [mean()].
#' @param hcrs Names or positions of the rules to plot. Default: all.
#' @param cols Colours of all rules. Default [iamse_cols()].
#' @param ylab,ylim,main Axis label, limits and title.
#' @param horizontal Logical; horizontal boxes. Default `FALSE`.
#'
#' @return Invisibly, the values (replicates x rules).
#' @seealso [plot_iamse_ts()], [est_metrics()]
#' @export
plot_iamse_boxplot <- function(dat, set, resMSE, quant = "CW", rel = FALSE,
                              years = NULL, stat = mean, hcrs = NULL,
                              cols = NULL, ylab = NULL, ylim = NULL,
                              main = NULL, horizontal = FALSE){
    all <- names(resMSE)
    res <- select_hcrs(resMSE, hcrs)
    nms <- names(res)
    colsA <- hcr_cols(all, nms, cols)
    ny <- dat$ny
    nyall <- ny + set$nysim
    if(is.null(years)) years <- (ny + 1):nyall
    refs <- extend_refs(dat$ref, nyall)
    vals <- lapply(res, function(m)
        apply(ts_values(m, quant, rel, refs)[, years, drop = FALSE], 1, stat, na.rm = TRUE))
    if(is.null(ylab)) ylab <- if(rel) ts.rlab[[quant]] else ts.lab[[quant]]
    if(is.null(ylim)) ylim <- c(0, 1.05 * max(unlist(vals), na.rm = TRUE))
    nh <- length(nms)
    lim <- c(0.4, nh + 0.6)
    if(horizontal){
        op <- graphics::par(mar = replace(graphics::par("mar"), 2,
                                          max(graphics::par("mar")[2],
                                              max(nchar(nms)) * 0.5 + 1)))
        on.exit(graphics::par(op))
        graphics::plot(NA, xlim = ylim, ylim = lim, xlab = ylab, ylab = "",
                       yaxt = "n", bty = "n", main = main)
        graphics::abline(v = graphics::axTicks(1), col = iamse_col("grid"))
        graphics::axis(2, at = seq_len(nh), labels = nms, lwd = 0)
    }else{
        empty_panel(lim, ylim, ylab = ylab, xaxt = "n", main = main)
        graphics::axis(1, at = seq_len(nh), labels = nms, lwd = 0,
                       col.axis = iamse_col("ink"))
    }
    if(rel) if(horizontal) graphics::abline(v = 1, lty = 2, col = iamse_col("ref")) else
                graphics::abline(h = 1, lty = 2, col = iamse_col("ref"))
    graphics::boxplot(vals, at = seq_len(nh), add = TRUE, axes = FALSE,
                      horizontal = horizontal, boxwex = 0.5, staplewex = 0,
                      col = grDevices::adjustcolor(colsA, 0.25), border = colsA,
                      medcol = colsA, medlwd = 2.5, whisklty = 1, outpch = 16,
                      outcex = 0.6, outcol = grDevices::adjustcolor(colsA, 0.6))
    invisible(do.call(cbind, vals))
}


#' Reference points
#'
#' @description `plot_iamse_refs()` shows the reference points estimated by
#'   [est_ref_levels()] over the historical years, and the projection years
#'   with given conditions ([add_future()]; after the dashed line): one panel per reference
#'   level, a line for the reference point of each year (they change with
#'   time-varying processes) and, for stochastic reference points, a band for
#'   the 80% interval over the replicates.
#'
#' @param dat Data with reference points ([est_ref_levels()]).
#' @param refs Reference levels to plot. Default: `Fmsy`, `MSY`, `Bmsy` and
#'   `B0`, as far as estimated.
#' @param col Colour. Default the first colour of [iamse_cols()].
#'
#' @return Invisibly `NULL`. The graphical parameters are restored.
#' @seealso [est_ref_levels()], [plot_iamse_prod()]
#' @export
plot_iamse_refs <- function(dat, refs = c("Fmsy", "MSY", "Bmsy", "B0"),
                           col = iamse_cols(1)){
    if(is.null(dat$ref)) stop("No reference points in dat, see est_ref_levels().")
    refs <- intersect(refs, names(dat$ref))
    n <- length(refs)
    op <- iamse_par(mfrow = grDevices::n2mfrow(n))
    on.exit(graphics::par(op))
    ny <- nrow(dat$ref)
    yr <- if(is.null(dat$refyear)) rep(1, ny) else dat$refyear
    yoff <- year_off(dat)
    for(r in refs){
        y <- dat$ref[[r]]
        dist <- dat$refdist[[r]]
        lo <- up <- NULL
        if(!is.null(dist) && nrow(dist) > 1){
            q <- apply(dist, 2, stats::quantile, probs = c(0.1, 0.9), na.rm = TRUE)
            lo <- q[1, yr]; up <- q[2, yr]
        }
        ylim <- c(0, 1.08 * max(c(y, up), na.rm = TRUE))
        x <- seq_len(ny) + yoff
        empty_panel(range(x), ylim, xlab = "Year", ylab = r)
        if(!is.null(lo)) band(x, lo, up, grDevices::adjustcolor(col, 0.2))
        ## conditions given for the projection (add_future())
        if(!is.null(dat$ny) && ny > dat$ny)
            graphics::abline(v = dat$ny + 0.5 + yoff, lty = 2, col = iamse_col("ref"))
        graphics::lines(x, y, type = "s", col = col, lwd = 2)
    }
    invisible(NULL)
}


#' Life history of the operating model
#'
#' @description `plot_iamse_lh()` shows the processes at age of the operating
#'   model: natural mortality (annual rate), selectivity, maturity and weight,
#'   against the age of each age-season group. With time-varying processes,
#'   one line for each of `years` (by default the first year and the years in
#'   which a process changes).
#'
#' @param dat Data object as returned by [check_dat()].
#' @param years Years to show. Default: the first year and each year in
#'   which natural mortality, its age pattern, selectivity or weight change
#'   (at most eight).
#' @param cols Colours of the years. Default [iamse_cols()].
#'
#' @return Invisibly `NULL`. The graphical parameters are restored.
#' @seealso [check_dat()], [plot_iamse_refs()]
#' @export
plot_iamse_lh <- function(dat, years = NULL, cols = NULL){
    ny <- dat$ny
    ns <- dat$ns
    age <- as_age_season(dat$ages)
    ag <- length(age)
    pick <- function(x, y){
        if(is.list(x)) x <- x[[min(y, length(x))]]
        if(is.matrix(x) && ncol(x) == ny && nrow(x) %% ag == 0)
            return(gtg_mean(x[, y], ag))
        ## with growth-type groups: the mean over the groups
        gtg_mean(as_age_season(x), ag)
    }
    Mrow <- function(y) dat$M[min(y, nrow(dat$M)), as2c_of(dat)[seq_len(ag)]] * ns
    proc <- function(y) list(M = Mrow(y) * pick(dat$Msel, y),
                             Selectivity = pick(dat$sel, y),
                             Maturity = pick(dat$mat, y),
                             Weight = pick(dat$weight, y))
    if(is.null(years)){
        key <- vapply(seq_len(ny), function(y)
            paste(format(unlist(proc(y)), digits = 8), collapse = "_"), "")
        years <- which(!duplicated(key))
        if(length(years) > 8) years <- years[seq_len(8)]
    }
    pr <- lapply(years, proc)
    colsY <- if(is.null(cols)) iamse_cols(length(years)) else rep_len(cols, length(years))
    op <- iamse_par(mfrow = c(2, 2))
    on.exit(graphics::par(op))
    labs <- c(M = "Natural mortality (annual)", Selectivity = "Selectivity",
              Maturity = "Maturity", Weight = "Weight")
    for(k in names(labs)){
        v <- lapply(pr, `[[`, k)
        empty_panel(range(age), c(0, 1.05 * max(unlist(v), na.rm = TRUE)),
                    xlab = "Age", ylab = labs[[k]])
        for(i in seq_along(v))
            graphics::lines(age, v[[i]], col = colsY[i], lwd = 2)
        if(k == "M" && length(years) > 1)
            iamse_legend("topright", paste("year", years + year_off(dat)), colsY)
    }
    invisible(NULL)
}


#' Production curves
#'
#' @description `plot_iamse_prod()` draws the production curves estimated by
#'   [est_productivity()]: surplus production against total biomass, the
#'   median and, for stochastic curves, the interval over replicates. One
#'   curve for each combination of time-varying processes, labelled by its
#'   years; a point marks MSY and a cross \eqn{B_{lim}}.
#'
#' @param prod Result of [est_productivity()].
#' @param cols Colours of the curves. Default [iamse_cols()].
#' @param labs Labels of the curves. Default: their years.
#' @param leg.pos Legend position. Default `"topright"`.
#'
#' @return Invisibly `NULL`.
#' @seealso [est_productivity()]
#' @export
plot_iamse_prod <- function(prod, cols = NULL, labs = NULL, leg.pos = "topright"){
    meds <- prod$meds
    n <- length(meds)
    lo <- prod$lo; up <- prod$up
    colsC <- if(is.null(cols)) iamse_cols(n) else rep_len(cols, n)
    if(is.null(labs)){
        labs <- vapply(seq_len(n), function(i){
            y <- which(prod$year == i) + if(is.null(prod$yoff)) 0 else prod$yoff
            if(length(y) == 0) "" else if(length(y) == 1 || all(diff(y) == 1))
                paste0("years ", min(y), if(length(y) > 1) paste0("-", max(y)))
            else paste("years", paste(range(y), collapse = "-"), "(not all)")
        }, "")
    }
    st <- isTRUE(prod$stochastic)
    rows <- function(i){
        ok <- is.finite(meds[[i]]$TSB) & is.finite(meds[[i]]$SP) & meds[[i]]$SP >= 0
        if(st) ok <- ok & is.finite(lo[[i]]$SP) & is.finite(up[[i]]$SP)
        which(ok)
    }
    xs <- unlist(lapply(seq_len(n), function(i) meds[[i]]$TSB[rows(i)]))
    ys <- unlist(lapply(seq_len(n), function(i)
        c(meds[[i]]$SP[rows(i)], if(st) up[[i]]$SP[rows(i)])))
    empty_panel(c(0, 1.04 * max(xs)), c(0, 1.08 * max(ys)),
                xlab = "Total biomass", ylab = "Surplus production")
    for(i in seq_len(n)){
        r <- rows(i)
        d <- meds[[i]][r, ]
        ## interval of the surplus production at each F, at the median biomass
        if(st) band(d$TSB, pmax(lo[[i]]$SP[r], 0), up[[i]]$SP[r],
                    grDevices::adjustcolor(colsC[i], 0.18))
        graphics::lines(d$TSB, d$SP, col = colsC[i], lwd = 2)
        j <- which.max(d$SP)
        graphics::points(d$TSB[j], d$SP[j], pch = 21, bg = colsC[i], col = "white",
                         lwd = 1.5, cex = 1.4)
        if(!is.null(prod$blim) && is.finite(prod$blim[i]))
            graphics::points(prod$blim[i], stats::approx(d$TSB, d$SP, prod$blim[i],
                                                         ties = mean)$y,
                             pch = 4, col = colsC[i], lwd = 2)
    }
    if(n > 1) iamse_legend(leg.pos, labs, colsC)
    invisible(NULL)
}
