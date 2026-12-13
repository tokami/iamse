#' Plot catch time series from an IAMSE MSE
#'
#' `plotiamse.cw()` produces time-series plots of catch (typically catch in
#' weight) for each harvest control rule (HCR) evaluated in an IAMSE
#' management strategy evaluation. The function aggregates results across
#' replicates and can display median trajectories, uncertainty envelopes, and
#' optional smoothed trend lines.
#'
#' By default, one line per HCR is drawn, and uncertainty across stochastic
#' replicates is indicated (for example, by plotting quantile bands; the exact
#' representation depends on the internal implementation). The function uses
#' base R graphics.
#'
#' @param dat Data object as returned by [check.dat()], containing life-history
#'   and reference-point information used in the MSE.
#' @param set Settings list as returned by [check.set()] and modified for the
#'   MSE run (e.g. containing `nysim`, `nrep`, and `hcr`).
#' @param resMSE Result object returned by [run.mse()], containing simulated
#'   time series for each HCR and replicate.
#' @param trendline Logical; if `TRUE`, draw a smoothed trend or additional
#'   line highlighting the general trajectory of catch over time (e.g. using
#'   a smoother or running mean). Default is `TRUE`.
#' @param uncert Logical; if `TRUE`, display uncertainty across replicates,
#'   typically in the form of quantile bands or envelopes around the median.
#'   Default is `TRUE`.
#' @param med Logical; if `TRUE`, draw the median catch trajectory across
#'   replicates for each HCR. If `FALSE`, only uncertainty or other summaries
#'   are shown, depending on the internal implementation. Default is `TRUE`.
#' @param hcrs Optional character vector or indices specifying which HCRs to
#'   plot. If `NA` (default), all HCRs present in `set$hcr` (and `resMSE`) are
#'   plotted.
#' @param ylim Optional numeric vector of length two giving the y-axis limits.
#'   If `NULL` (default), limits are chosen automatically to encompass the
#'   plotted catch values.
#' @param plot.legend Logical; if `TRUE` (default), add a legend identifying
#'   the plotted HCRs.
#' @param labs Optional character vector (or list of expressions) of length
#'   `nms` giving the legend labels. If `NULL` (default), the HCR names in
#'   `set$hcr` are used.
#' @param cols Optional vector of colours, one per plotted HCR, recycled if
#'   shorter. If `NULL` (default), [grDevices::rainbow()] is used.
#' @param yaxt,xaxt Axis type passed to [graphics::plot()], e.g. `"n"` to
#'   suppress the axis when several panels share it. Default `"s"`.
#' @param lty.trend Line type of the single-replicate trend line drawn when
#'   `trendline` is not `FALSE`. Default `3` (dotted), so that it is
#'   distinguishable from the median.
#' @param leg.pos,leg.ncol,leg.cex Position, number of columns and character
#'   expansion of the legend.
#' @param leg.bg Legend background colour. If `NA` (default) the legend is
#'   drawn without a box; give a colour (e.g. `"white"`) to draw a filled box.
#' @param ylab Character string specifying the y-axis label. Default is
#'   `"Catch"`.
#' @param xlab Character string specifying the x-axis label. Default is an
#'   empty string `""`. Often set to `"Year"` or similar by the user.
#'
#' @return This function is called for its side effect of producing a plot.
#'   Invisibly returns `NULL`.
#'
#' @export
plotiamse.cw <- function(dat, set, resMSE,
                         trendline=TRUE, uncert = TRUE, med = TRUE,
                         hcrs=NA, ylim = NULL, plot.legend = TRUE,
                         labs = NULL, cols = NULL,
                         yaxt = "s", xaxt = "s", lty.trend = 3,
                         leg.pos = "topright", leg.ncol = 1,
                         leg.cex = 1, leg.bg = NA,
                         ylab="Catch", xlab = "") {
    if(any(!is.na(hcrs))){
        resMSEnew <- vector("list",length(hcrs))
        for(i in 1:length(hcrs)){
            hcri <- hcrs[i]
            resMSEnew[[i]] <- resMSE[[hcri]]
        }
        ## keep the names and the class: summary() below is the S3 generic and
        ## only dispatches to summary.iamse() for an object of class "iamse"
        ## HCRs may be selected by position: label them by name all the same
        hcrnms <- if(is.numeric(hcrs)) names(resMSE)[hcrs] else hcrs
        names(resMSEnew) <- hcrnms
        class(resMSEnew) <- c("list", "iamse")
        resMSE <- resMSEnew
        set$hcr <- hcrnms
    }
    ## summary (median, 95% CIs)
    res <- summary(resMSE)
    ## vars
    nms <- length(resMSE)
    xhist <- seq(1,dat$ny,1)
    xsim <- seq(dat$ny,dat$ny+set$nysim,1)
    idxsim <- (dat$ny):(dat$ny+set$nysim)
    idxhist <- 1:dat$ny
    xall <- 1:(dat$ny+set$nysim)
    if(is.null(ylim)) ylim <- c(0.8,1.2) * range(lapply(res,function(x) x$CW))
    if(is.null(cols)) cols <- grDevices::rainbow(nms) else cols <- rep_len(cols, nms)
    ## historic
    i <- 1 ## historic pattern the same between mss
    llhist <- res[[i]]$CW[1,idxhist]
    ulhist <- res[[i]]$CW[3,idxhist]
    medhist <- res[[i]]$CW[2,idxhist]
    if(!is.null(dat$ref$MSY)) msy <- dat$ref$MSY
    llmsy <- NA##tmp[1]
    ulmsy <- NA##tmp[2]
    ## plot
    plot(xhist, medhist,
         xlim = c(0, dat$ny+set$nysim),
         ylim = ylim,
         ty='n', lwd=2,
         yaxt = yaxt, xaxt = xaxt,
         ylab=ylab, xlab = xlab)
    polygon(x = c((dat$ny-(dat$nyC-1)):dat$ny,rev((dat$ny-(dat$nyC-1)):dat$ny)),
            y = c(rep(ylim[1]-1e4,dat$nyC),rep(1.5*ylim[2],dat$nyC)),
            border=NA, col="grey95")
    polygon(x = c(xhist,rev(xhist)), y = c(llhist,rev(ulhist)),
            border=NA, col=rgb(t(col2rgb("grey30"))/255,alpha=0.2))
    lines(xhist, medhist, lwd=2)
    polygon(x = c(-2,rep(1.2*max(xall),2),-2), y = c(rep(llmsy,2),rep(ulmsy,2)),
            border=NA, col=rgb(t(col2rgb("grey40"))/255,alpha=0.2))
    if(!is.null(dat$ref$MSY)) abline(h=msy,lty=2)
    abline(h=0,lty=2)
    ## projection
    if(uncert){
        for(i in 1:nms){
            llsim <- res[[i]]$CW[1,idxsim]
            ulsim <- res[[i]]$CW[3,idxsim]
            polygon(x = c(xsim,rev(xsim)), y = c(llsim,rev(ulsim)),
                    border=NA, col=rgb(t(col2rgb(cols[i]))/255,alpha=0.2))
        }
    }
    for(i in 1:nms){
        medsim <- res[[i]]$CW[2,idxsim]
        if(med) lines(xsim, medsim, lwd=2, col=cols[i])
        if(is.numeric(trendline)){
            for(j in 1:length(trendline))
                lines(xsim, apply(resMSE[[i]][[trendline[j]]]$CW,1,sum)[idxsim],
                      col=cols[i], lty = lty.trend)
        }else if(trendline)
            lines(xsim, apply(resMSE[[i]][[1]]$CW,1,sum)[idxsim],
                  col=cols[i], lty = lty.trend)
    }
    abline(v=dat$ny, col="grey60",lwd=2)
    abline(v=max(which(dat$FM==0)), col="grey60",lwd=2,lty=2)
    if(plot.legend)
        legend(leg.pos, legend = if(is.null(labs)) set$hcr else labs,
               col=cols, lwd=2, lty=1, ncol = leg.ncol, cex = leg.cex,
               bty = if(is.na(leg.bg)) "n" else "o", bg = leg.bg)
    ## title("Catch")
    box(lwd = 1.5)
}


#' Plot biomass time series from an IAMSE MSE
#'
#' `plotiamse.b()` produces time-series plots of total biomass for each
#' harvest control rule (HCR) evaluated in an IAMSE management strategy
#' evaluation. The function aggregates results across replicates and can
#' display median trajectories, uncertainty envelopes, and optional smoothed
#' trend lines.
#'
#' By default, one line per HCR is drawn, and uncertainty across stochastic
#' replicates is indicated (for example, by plotting quantile bands; the exact
#' representation depends on the internal implementation). The function uses
#' base R graphics.
#'
#' @param dat Data object as returned by [check.dat()], containing life-history
#'   and reference-point information used in the MSE.
#' @param set Settings list as returned by [check.set()] and modified for the
#'   MSE run (e.g. containing `nysim`, `nrep`, and `hcr`).
#' @param resMSE Result object returned by [run.mse()], containing simulated
#'   time series for each HCR and replicate.
#' @param trendline Logical; if `TRUE`, draw a smoothed trend or additional
#'   line highlighting the general trajectory of biomass over time (e.g. using
#'   a smoother or running mean). Default is `TRUE`.
#' @param uncert Logical; if `TRUE`, display uncertainty across replicates,
#'   typically in the form of quantile bands or envelopes around the median.
#'   Default is `TRUE`.
#' @param med Logical; if `TRUE`, draw the median biomass trajectory across
#'   replicates for each HCR. If `FALSE`, only uncertainty or other summaries
#'   are shown, depending on the internal implementation. Default is `TRUE`.
#' @param hcrs Optional character vector or indices specifying which HCRs to
#'   plot. If `NA` (default), all HCRs present in `set$hcr` (and `resMSE`) are
#'   plotted.
#' @param ylim Optional numeric vector of length two giving the y-axis limits.
#'   If `NULL` (default), limits are chosen automatically to encompass the
#'   plotted biomass values.
#' @param plot.legend Logical; if `TRUE` (default), add a legend identifying
#'   the plotted HCRs.
#' @param labs Optional character vector (or list of expressions) of length
#'   `nms` giving the legend labels. If `NULL` (default), the HCR names in
#'   `set$hcr` are used.
#' @param cols Optional vector of colours, one per plotted HCR, recycled if
#'   shorter. If `NULL` (default), [grDevices::rainbow()] is used.
#' @param yaxt,xaxt Axis type passed to [graphics::plot()], e.g. `"n"` to
#'   suppress the axis when several panels share it. Default `"s"`.
#' @param lty.trend Line type of the single-replicate trend line drawn when
#'   `trendline` is not `FALSE`. Default `3` (dotted), so that it is
#'   distinguishable from the median.
#' @param leg.pos,leg.ncol,leg.cex Position, number of columns and character
#'   expansion of the legend.
#' @param leg.bg Legend background colour. If `NA` (default) the legend is
#'   drawn without a box; give a colour (e.g. `"white"`) to draw a filled box.
#' @param ylab Character string specifying the y-axis label. Default is
#'   `"Total biomass"`.
#' @param xlab Character string specifying the x-axis label. Default is an
#'   empty string `""`. Often set to `"Year"` or similar by the user.
#'
#' @return This function is called for its side effect of producing a plot.
#'   Invisibly returns `NULL`.
#'
#' @export
plotiamse.b <- function(dat, set, resMSE,
                        trendline=TRUE, uncert = TRUE, med = TRUE,
                        hcrs=NA, ylim = NULL, plot.legend = TRUE,
                        labs = NULL, cols = NULL,
                        yaxt = "s", xaxt = "s", lty.trend = 3,
                        leg.pos = "topright", leg.ncol = 1,
                        leg.cex = 1, leg.bg = NA,
                        ylab="Total biomass", xlab = "") {
    if(any(!is.na(hcrs))){
        resMSEnew <- vector("list",length(hcrs))
        for(i in 1:length(hcrs)){
            hcri <- hcrs[i]
            resMSEnew[[i]] <- resMSE[[hcri]]
        }
        ## keep the names and the class: summary() below is the S3 generic and
        ## only dispatches to summary.iamse() for an object of class "iamse"
        ## HCRs may be selected by position: label them by name all the same
        hcrnms <- if(is.numeric(hcrs)) names(resMSE)[hcrs] else hcrs
        names(resMSEnew) <- hcrnms
        class(resMSEnew) <- c("list", "iamse")
        resMSE <- resMSEnew
        set$hcr <- hcrnms
    }
    ## summary (median, 95% CIs)
    res <- summary(resMSE)
    ## vars
    nms <- length(resMSE)
    xhist <- seq(1,dat$ny,1)
    xsim <- seq(dat$ny,dat$ny+set$nysim,1)
    idxsim <- (dat$ny):(dat$ny+set$nysim)
    idxhist <- 1:dat$ny
    xall <- 1:(dat$ny+set$nysim)
    if(is.null(ylim)) ylim <- c(0,1.2) * range(lapply(res,function(x) x$TSBfinal))
    if(is.null(cols)) cols <- grDevices::rainbow(nms) else cols <- rep_len(cols, nms)
    ## historic
    i <- 1 ## historic pattern the same between mss
    llhist <- res[[i]]$TSBfinal[1,idxhist]
    ulhist <- res[[i]]$TSBfinal[3,idxhist]
    medhist <- res[[i]]$TSBfinal[2,idxhist]
    if(!is.null(dat$ref$Bmsy)) bmsy <- dat$ref$Bmsy
    llbmsy <- NA ##tmp[1]
    ulbmsy <- NA ##tmp[2]
    ## plot
    plot(xhist, medhist,
         xlim = c(0, dat$ny+set$nysim),
         ylim = ylim,
         ty='n', lwd=2,
         yaxt = yaxt, xaxt = xaxt,
         ylab=ylab, xlab = xlab)
    polygon(x = c((dat$ny-(dat$nyC-1)):dat$ny,rev((dat$ny-(dat$nyC-1)):dat$ny)),
            y = c(rep(-1e8,dat$nyC),rep(1.5*ylim[2],dat$nyC)),
            border=NA, col="grey95")
    polygon(x = c(xhist,rev(xhist)), y = c(llhist,rev(ulhist)),
            border=NA, col=rgb(t(col2rgb("grey30"))/255,alpha=0.2))
    lines(xhist, medhist, lwd=2)
    polygon(x = c(-2,rep(1.2*max(xall),2),-2), y = c(rep(llbmsy,2),rep(ulbmsy,2)),
            border=NA, col=rgb(t(col2rgb("grey40"))/255,alpha=0.2))
    abline(h=0,lty=2)
    if(!is.null(dat$ref$Bmsy)) abline(h=bmsy,lty=2)
    if(!is.null(dat$ref$B0)) abline(h=dat$ref$B0,lty=2)
    ## projection
    if(uncert){
        for(i in 1:nms){
            llsim <- res[[i]]$TSBfinal[1,idxsim]
            ulsim <- res[[i]]$TSBfinal[3,idxsim]
            polygon(x = c(xsim,rev(xsim)), y = c(llsim,rev(ulsim)),
                    border=NA, col=rgb(t(col2rgb(cols[i]))/255,alpha=0.2))
        }
    }
    for(i in 1:nms){
        medsim <- res[[i]]$TSBfinal[2,idxsim]
        if(med) lines(xsim, medsim, lwd=2, col=cols[i])
        if(is.numeric(trendline)){
            for(j in 1:length(trendline))
                lines(xsim, resMSE[[i]][[trendline[j]]]$TSBfinal[idxsim],
                      col=cols[i], lty = lty.trend)
        }else if(trendline)
            lines(xsim, resMSE[[i]][[1]]$TSBfinal[idxsim],
                  col=cols[i], lty = lty.trend)
    }
    abline(v=dat$ny, col="grey60",lwd=2)
    abline(v=max(which(dat$FM==0)), col="grey60",lwd=2,lty=2)
    if(plot.legend)
        legend(leg.pos, legend = if(is.null(labs)) set$hcr else labs,
               col=cols, lwd=2, lty=1, ncol = leg.ncol, cex = leg.cex,
               bty = if(is.na(leg.bg)) "n" else "o", bg = leg.bg)
    ## title("Biomass")
    box(lwd = 1.5)
}


#' Plot fishing mortality time series from an IAMSE MSE
#'
#' `plotiamse.f()` produces time-series plots of fishing mortality for each
#' harvest control rule (HCR) evaluated in an IAMSE management strategy
#' evaluation. The function aggregates results across replicates and can
#' display median trajectories, uncertainty envelopes, and optional smoothed
#' trend lines.
#'
#' By default, one line per HCR is drawn, and uncertainty across stochastic
#' replicates is indicated (for example, by plotting quantile bands; the exact
#' representation depends on the internal implementation). The function uses
#' base R graphics.
#'
#' @param dat Data object as returned by [check.dat()], containing life-history
#'   and reference-point information used in the MSE.
#' @param set Settings list as returned by [check.set()] and modified for the
#'   MSE run (e.g. containing `nysim`, `nrep`, and `hcr`).
#' @param resMSE Result object returned by [run.mse()], containing simulated
#'   time series for each HCR and replicate.
#' @param trendline Logical; if `TRUE`, draw a smoothed trend or additional
#'   line highlighting the general trajectory of fishing mortality over time
#'   (e.g. using a smoother or running mean). Default is `TRUE`.
#' @param uncert Logical; if `TRUE`, display uncertainty across replicates,
#'   typically in the form of quantile bands or envelopes around the median.
#'   Default is `TRUE`.
#' @param med Logical; if `TRUE`, draw the median fishing mortality trajectory
#'   across replicates for each HCR. If `FALSE`, only uncertainty or other
#'   summaries are shown, depending on the internal implementation. Default is
#'   `TRUE`.
#' @param hcrs Optional character vector or indices specifying which HCRs to
#'   plot. If `NA` (default), all HCRs present in `set$hcr` (and `resMSE`) are
#'   plotted.
#' @param ylim Optional numeric vector of length two giving the y-axis limits.
#'   If `NULL` (default), limits are chosen automatically to encompass the
#'   plotted fishing mortality values.
#' @param plot.legend Logical; if `TRUE` (default), add a legend identifying
#'   the plotted HCRs.
#' @param labs Optional character vector (or list of expressions) of length
#'   `nms` giving the legend labels. If `NULL` (default), the HCR names in
#'   `set$hcr` are used.
#' @param cols Optional vector of colours, one per plotted HCR, recycled if
#'   shorter. If `NULL` (default), [grDevices::rainbow()] is used.
#' @param yaxt,xaxt Axis type passed to [graphics::plot()], e.g. `"n"` to
#'   suppress the axis when several panels share it. Default `"s"`.
#' @param lty.trend Line type of the single-replicate trend line drawn when
#'   `trendline` is not `FALSE`. Default `3` (dotted), so that it is
#'   distinguishable from the median.
#' @param leg.pos,leg.ncol,leg.cex Position, number of columns and character
#'   expansion of the legend.
#' @param leg.bg Legend background colour. If `NA` (default) the legend is
#'   drawn without a box; give a colour (e.g. `"white"`) to draw a filled box.
#' @param ylab Character string specifying the y-axis label. Default is
#'   `"Fishing mortality"`.
#' @param xlab Character string specifying the x-axis label. Default is an
#'   empty string `""`. Often set to `"Year"` or similar by the user.
#'
#' @return This function is called for its side effect of producing a plot.
#'   Invisibly returns `NULL`.
#'
#' @export
plotiamse.f <- function(dat, set, resMSE,
                        trendline=TRUE, uncert = TRUE, med = TRUE,
                        hcrs=NA, ylim=NULL, plot.legend = TRUE,
                        labs = NULL, cols = NULL,
                        yaxt = "s", xaxt = "s", lty.trend = 3,
                        leg.pos = "topright", leg.ncol = 1,
                        leg.cex = 1, leg.bg = NA,
                        ylab="Fishing mortality", xlab = "") {
    if(any(!is.na(hcrs))){
        resMSEnew <- vector("list",length(hcrs))
        for(i in 1:length(hcrs)){
            hcri <- hcrs[i]
            resMSEnew[[i]] <- resMSE[[hcri]]
        }
        ## keep the names and the class: summary() below is the S3 generic and
        ## only dispatches to summary.iamse() for an object of class "iamse"
        ## HCRs may be selected by position: label them by name all the same
        hcrnms <- if(is.numeric(hcrs)) names(resMSE)[hcrs] else hcrs
        names(resMSEnew) <- hcrnms
        class(resMSEnew) <- c("list", "iamse")
        resMSE <- resMSEnew
        set$hcr <- hcrnms
    }
    ## summary (median, 95% CIs)
    res <- summary(resMSE)

    ## vars
    nms <- length(resMSE)
    xhist <- seq(1,dat$ny,1)
    xsim <- seq(dat$ny,dat$ny+set$nysim,1)
    idxsim <- (dat$ny):(dat$ny+set$nysim)
    idxhist <- 1:dat$ny
    xall <- 1:(dat$ny+set$nysim)
    if(is.null(ylim)) ylim <- c(0.8,1.2) * range(lapply(res,function(x) x$FM))
    if(is.null(cols)) cols <- grDevices::rainbow(nms) else cols <- rep_len(cols, nms)
    ## historic
    i <- 1 ## historic pattern the same between mss
    llhist <- res[[i]]$FM[1,idxhist]
    ulhist <- res[[i]]$FM[3,idxhist]
    medhist <- res[[i]]$FM[2,idxhist]
    if(!is.null(dat$ref$Fmsy)) fmsy <- dat$ref$Fmsy
    llfmsy <- NA ## tmp[1]
    ulfmsy <- NA ##tmp[2]
    ## plot
    plot(xhist, medhist,
         xlim = c(0, dat$ny+set$nysim),
         ylim = ylim,
         ty='n', lwd=2,
         yaxt = yaxt, xaxt = xaxt,
         ylab=ylab, xlab = xlab)
    polygon(x = c((dat$ny-(dat$nyC-1)):dat$ny,rev((dat$ny-(dat$nyC-1)):dat$ny)),
            y = c(rep(ylim[1]-10,dat$nyC),rep(1.5*ylim[2],dat$nyC)),
            border=NA, col="grey95")
    polygon(x = c(xhist,rev(xhist)), y = c(llhist,rev(ulhist)),
            border=NA, col=rgb(t(col2rgb("grey30"))/255,alpha=0.2))
    lines(xhist, medhist, lwd=2)
    polygon(x = c(-2,rep(1.2*max(xall),2),-2), y = c(rep(llfmsy,2),rep(ulfmsy,2)),
            border=NA, col=rgb(t(col2rgb("grey40"))/255,alpha=0.2))
    if(!is.null(dat$ref$Fmsy)) abline(h=fmsy,lty=2)
    abline(h=0,lty=2)
    ## projection
    if(uncert){
        for(i in 1:nms){
            llsim <- res[[i]]$FM[1,idxsim]
            ulsim <- res[[i]]$FM[3,idxsim]
            polygon(x = c(xsim,rev(xsim)), y = c(llsim,rev(ulsim)),
                    border=NA, col=rgb(t(col2rgb(cols[i]))/255,alpha=0.2))
        }
    }
    for(i in 1:nms){
        medsim <- res[[i]]$FM[2,idxsim]
        if(med) lines(xsim, medsim, lwd=2, col=cols[i])
        if(is.numeric(trendline)){
            for(j in 1:length(trendline))
                lines(xsim, apply(resMSE[[i]][[trendline[j]]]$FM,1,sum)[idxsim],
                      col=cols[i], lty = lty.trend)
        }else if(trendline)
            lines(xsim, apply(resMSE[[i]][[1]]$FM,1,sum)[idxsim],
                  col=cols[i], lty = lty.trend)
    }
    abline(v=dat$ny, col="grey60",lwd=2)
    abline(v=max(which(dat$FM==0)), col="grey60",lwd=2,lty=2)
    if(plot.legend)
        legend(leg.pos, legend = if(is.null(labs)) set$hcr else labs,
               col=cols, lwd=2, lty=1, ncol = leg.ncol, cex = leg.cex,
               bty = if(is.na(leg.bg)) "n" else "o", bg = leg.bg)
    ## title("Fishing mortality")
    box(lwd = 1.5)
}



#' Plot trade-offs between IAMSE performance metrics
#'
#' `plotiamse.tradeoff()` produces a two-dimensional trade-off plot for
#' performance metrics summarising IAMSE management strategy evaluation
#' (MSE) results. Each point usually represents a harvest control rule (HCR),
#' positioned according to two selected metrics (e.g. average catch vs. risk
#' of falling below a biomass limit).
#'
#' The function takes the output from [est.metrics()] and plots one metric on
#' the x-axis and another on the y-axis, optionally with a legend identifying
#' the different HCRs.
#'
#' @param mets Data frame or list returned by [est.metrics()], containing
#'   performance metrics for each HCR (and possibly for each stock or scenario).
#'   The object must include columns with the names specified in `metrics`.
#' @param metrics Character vector of length two specifying the names of the
#'   metrics to plot on the x- and y-axes, respectively. Default is
#'   `c("avRelCatch", "PBBlim")`. See [est.metrics()] for available metric
#'   names.
#' @param hcrs Optional character vector or numeric indices specifying which
#'   HCRs to include in the trade-off plot. If `NA` (default), all HCRs in
#'   `mets` are plotted.
#' @param plot.legend Logical; if `TRUE` (default), draw a legend identifying
#'   the plotted HCRs.
#' @param xlim Optional numeric vector of length two giving the x-axis limits.
#'   If `NULL` (default), limits are chosen automatically based on the selected
#'   metric. A single element may be `NA` to keep the automatic limit on that
#'   side only.
#' @param ylim As `xlim`, for the y axis.
#' @param labs Optional character vector (or list of expressions) giving the
#'   legend labels. If `NULL` (default), `names(mets)` are used.
#' @param cols Optional vector of colours, one per HCR, recycled if shorter.
#'   If `NULL` (default), [grDevices::rainbow()] is used.
#' @param pchs Optional vector of plotting symbols, one per HCR, recycled if
#'   shorter. Default `16` for all.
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
plotiamse.tradeoff <- function(mets, metrics = c("avRelCatch","PBBlim"),
                               hcrs=NA, plot.legend = TRUE,
                               xlim = NULL, ylim = NULL,
                               labs = NULL, cols = NULL, pchs = NULL,
                               alpha = 0.2,
                               uncert.type = c("box", "cross"),
                               cross.hcrs = NULL,
                               connect = NULL, cols.connect = "grey80",
                               shade = NULL,
                               xlab = NULL, ylab = NULL,
                               yaxt = "s", xaxt = "s",
                               leg.pos = "topright", leg.ncol = 1,
                               leg.cex = 1){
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

    if(is.null(cols)) cols <- grDevices::rainbow(nms) else cols <- rep_len(cols, nms)
    colsL <- sapply(cols, function(x) grDevices::adjustcolor(x, alpha))
    if(is.null(pchs)) pchs <- rep(16, nms) else pchs <- rep_len(pchs, nms)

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
            plot(0, 0, type = "n", xlab = if(is.null(xlab)) xvar else xlab,
                 ylab = if(is.null(ylab)) yvar else ylab,
                 xaxt = "n", yaxt = "n")
            graphics::text(0, 0, paste0("'", var, "' undefined\nfor all HCRs"),
                           col = "grey40")
            graphics::box(lwd = 1.5)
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
    if(is.null(xlab)) xlab <- xvar
    if(is.null(ylab)) ylab <- yvar

    ## plot
    plot(xlim, ylim,
         xlim = xlim,
         ylim = ylim,
         ty='n', lwd=2,
         yaxt = yaxt, xaxt = xaxt,
         xlab=xlab,
         ylab=ylab)

    ## shaded range on the x axis (e.g. a rebuilding-time window)
    if(!is.null(shade)){
        if(length(shade) >= 2 && all(is.finite(shade[1:2])))
            polygon(c(shade[1], shade[2], shade[2], shade[1]),
                    c(rep(ylim[1] - abs(ylim[1]) - 1e6, 2),
                      rep(ylim[2] + abs(ylim[2]) + 1e6, 2)),
                    col = grDevices::adjustcolor("gray70", 0.4), border = NA)
        if(length(shade) >= 3 && is.finite(shade[3]))
            abline(v = shade[3], lty = 2, col = "gray60")
    }

    ## metric specific lines
    if(grepl("RelCatch|BBmsy", xvar)) abline(v=1,lty=2)
    if(grepl("RelCatch|BBmsy", yvar)) abline(h=1,lty=2)
    if(grepl("PBBlim", xvar)) abline(v=0.05,lty=2)
    if(grepl("PBBlim", yvar)) abline(h=0.05,lty=2)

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
    for(i in 1:nms){
        points(mets[[i]][idx,2], mets[[i]][idy,2],
               col=cols[i], pch=pchs[i], cex=1.5)
    }

    if(plot.legend)
        legend(leg.pos, legend = if(is.null(labs)) names(mets) else labs,
               col=cols, lwd=2, lty=1, pch = pchs, pt.cex = 1.4,
               x.intersp = 1, ncol = leg.ncol, cex = leg.cex,
               bg = "white")
    box(lwd = 1.5)
}


#' Plot IAMSE diagnostic / uncertainty quantities
#'
#' `plotiamse.quant()` visualises selected diagnostic or uncertainty-related
#' quantities computed from an IAMSE management strategy evaluation. Typical
#' examples include the variability of biomass and fishing mortality relative
#' to reference points, or the variability of catch over time.
#'
#' The function extracts the specified quantities for each harvest control
#' rule (HCR) and produces a comparative plot (e.g. one panel per quantity or
#' grouped bars by HCR, depending on the internal implementation). Optional
#' horizontal reference lines can be added to facilitate interpretation.
#'
#' @param dat Data object as returned by [check.dat()], containing life-history
#'   and reference-point information used in the MSE.
#' @param set Settings list as returned by [check.set()] and modified for the
#'   MSE run (e.g. containing `nysim`, `nrep`, and `hcr`).
#' @param resMSE Result object returned by [run.mse()], containing simulated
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
plotiamse.quant <- function(dat, set, resMSE, hcrs=NULL,
                            quants = c("bpbmsy.sd","fmfmsy.sd","cp.sd"),
                          hline=NULL, plot.legend = TRUE) {

    if(is.null(hcrs)){
        hcr <- set$hcr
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

    cols <- rainbow(nspict)
    years <- 1:set$nysim

    opar <- par(mfrow=c(length(quants),1),mar=c(0,5,2,2), oma = c(5,0,0,0))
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
    legend("topright", legend=names(set$hcr)[spicthcr],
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


#' plotiamse.prod
#'
#' @param prod info
#' @param cols info
#'
#' @export
plotiamse.prod <- function(prod, cols = NULL) {
    meds <- prod$meds
    means <- prod$means
    lo <- prod$lo
    up <- prod$up
    alltv <- length(prod$meds)
    if(is.null(cols))
        cols <- rep(c("darkred","dodgerblue","darkgreen","darkorange","purple","gray","black","goldenrod"),100)
    plot(meds[[1]]$TSB, meds[[1]]$SP, ty = 'n',
         ylim = range(sapply(meds,function(x) x$SP),
                      sapply(lo,function(x) x$SP),
                      sapply(up,function(x) x$SP), na.rm =TRUE),
         xlim = range(sapply(meds,function(x) x$TSB),
                      sapply(lo,function(x) x$TSB),
                      sapply(up,function(x) x$TSB), na.rm =TRUE),
         xlab = "TSB", ylab = "SP")
    for(i in 1:alltv){
        if(i <= 3){
            polygon(c(lo[[i]]$TSB, rev(up[[i]]$TSB)), c(lo[[i]]$SP, rev(up[[i]]$SP)), border = NA,
                    col = rgb(t(col2rgb(cols[i])/255), alpha = 0.2))
        }
        lines(meds[[i]]$TSB, meds[[i]]$SP, col=cols[i], lwd=2)
    }
}
