## Colours and the common style of the iamse plots
##
## The colours are those of the package logo, darkened where needed so that
## lines and points are legible on white and the first three remain distinct
## under red-green colour vision deficiency (checked with the OKLab-based
## validator of the plotting guidelines): blue, orange, green, rose, plum,
## gold, sky, wine. The logo's navy is the colour of text, axes and the
## historical period.


#' Colours of the iamse plots
#'
#' @description `iamse.cols()` returns the categorical palette of the
#'   package, derived from the colours of its logo: blue, orange, green, rose,
#'   plum, gold, sky and wine, in that order. The order is fixed: the first
#'   three colours remain distinguishable for readers with red-green colour
#'   vision deficiency, also when any two of them are next to each other, so
#'   compare up to three rules where it matters, or use the `hcrs` argument
#'   of the plotting functions. Beyond eight rules, the colours repeat and the
#'   plotting functions switch to dashed lines.
#'
#'   `iamse.col()` returns the colours of other plot elements: `"ink"`
#'   (text, axes, the historical period; the navy of the logo), `"muted"`
#'   (secondary text), `"grid"`, `"hist"` (shading of the historical
#'   period), `"ref"` (reference points).
#'
#' @param n Number of colours. Default: all eight.
#' @param alpha Opacity between 0 and 1. Default `1`.
#' @param what Name of the plot element, see Description.
#'
#' @return A character vector of colours.
#'
#' @examples
#' iamse.cols(3)
#' barplot(rep(1, 8), col = iamse.cols(), border = NA, axes = FALSE)
#' iamse.col("ink")
#'
#' @export
iamse.cols <- function(n = 8, alpha = 1){
    pal <- c(blue = "#0769A2", orange = "#DD7614", green = "#076E23",
             rose = "#C94362", plum = "#7449A9", gold = "#CDA608",
             sky = "#5CACEA", wine = "#922943")
    cols <- rep_len(pal, n)
    if(alpha < 1) cols <- grDevices::adjustcolor(cols, alpha.f = alpha)
    unname(cols)
}


#' @rdname iamse.cols
#' @export
iamse.col <- function(what = c("ink", "muted", "grid", "hist", "ref")){
    what <- match.arg(what)
    switch(what,
           ink = "#0B2545",     ## navy of the logo
           muted = "#5B6B80",
           grid = "#E3E7ED",
           hist = "#F1F3F6",
           ref = "#5B6B80")
}


## Colours of the HCRs: follow the rule, not its position in a subset, so
## that a rule keeps its colour when others are left out of a plot
hcr.cols <- function(all, shown = all, cols = NULL){
    n <- length(all)
    if(is.null(cols)){
        cols <- iamse.cols(n)
    }else cols <- rep_len(cols, n)
    names(cols) <- all
    cols[shown]
}

## line types: solid up to eight rules, then dashed for the repeated colours
hcr.lty <- function(all, shown = all){
    lty <- ifelse(seq_along(all) > 8, 2, 1)
    names(lty) <- all
    lty[shown]
}


#' Graphical parameters of the iamse plots
#'
#' @description Sets [graphics::par()] to the style of the package plots:
#'   horizontal axis labels, short ticks, axis lines in the navy of the logo,
#'   and narrow margins. Returns the previous settings, so that
#'   `op <- iamse.par(); ...; par(op)` restores them.
#'
#' @param ... Further arguments to [graphics::par()], e.g. `mfrow`.
#'
#' @return The previous graphical parameters, invisibly.
#'
#' @examples
#' op <- iamse.par(mfrow = c(1, 2))
#' plot(1:10, col = iamse.cols(1), pch = 16)
#' plot(10:1, col = iamse.cols(2)[2], pch = 16)
#' par(op)
#'
#' @export
iamse.par <- function(...){
    ink <- iamse.col("ink")
    graphics::par(las = 1, tcl = -0.25, mgp = c(2.4, 0.5, 0),
                  mar = c(3.6, 4.2, 1.2, 1), col.axis = ink, col.lab = ink,
                  fg = ink, cex.axis = 0.85, ...)
}


## an empty panel in the package style: light horizontal grid lines, axes
## without the box
empty.panel <- function(xlim, ylim, xlab = "", ylab = "", xaxt = "s",
                        yaxt = "s", log = "", grid = TRUE, ...){
    ink <- iamse.col("ink")
    graphics::plot(NA, xlim = xlim, ylim = ylim, ann = FALSE,
                   xaxt = "n", yaxt = "n", bty = "n", log = log, ...)
    usr <- graphics::par("usr")
    yt <- graphics::axTicks(2)
    if(grid) graphics::abline(h = yt, col = iamse.col("grid"), lwd = 1)
    ## the axes carry their own style, also without iamse.par()
    ax <- function(side, at = NULL, labels = TRUE)
        graphics::axis(side, at = at, labels = labels, col = ink, col.ticks = ink,
                       col.axis = ink, lwd = 0, lwd.ticks = 1, las = 1,
                       tcl = -0.25, mgp = c(2.4, 0.5, 0), cex.axis = 0.85)
    if(xaxt != "n") ax(1)
    ylabs <- axis.labels(yt)
    if(yaxt != "n") ax(2, at = yt, labels = ylabs)
    wl <- if(yaxt != "n") max(graphics::strwidth(ylabs, units = "inches", cex = 0.85)) /
                              graphics::par("csi") else 0
    graphics::title(xlab = xlab, line = 2.1, col.lab = ink, cex.lab = 0.95)
    graphics::title(ylab = ylab, line = max(1.6, wl + 1.1), col.lab = ink,
                    cex.lab = 0.95)
    ## a baseline and a left axis line, nothing on the other sides
    graphics::segments(usr[1], usr[3], usr[2], usr[3], col = ink, xpd = TRUE)
    graphics::segments(usr[1], usr[3], usr[1], usr[4], col = ink, xpd = TRUE)
    invisible(NULL)
}

## compact axis labels: 1200000 -> 1.2M
axis.labels <- function(x){
    ax <- max(abs(x), na.rm = TRUE)
    if(!is.finite(ax) || ax < 1e4) return(format(x, trim = TRUE, scientific = FALSE,
                                                 drop0trailing = TRUE))
    div <- if(ax >= 1e9) 1e9 else if(ax >= 1e6) 1e6 else 1e3
    suf <- c("k", "M", "G")[match(div, c(1e3, 1e6, 1e9))]
    out <- paste0(format(x / div, trim = TRUE, drop0trailing = TRUE), suf)
    out[x == 0] <- "0"
    out
}

## band between two lines
band <- function(x, lo, up, col){
    ok <- is.finite(lo) & is.finite(up)
    if(sum(ok) < 2) return(invisible(NULL))
    graphics::polygon(c(x[ok], rev(x[ok])), c(lo[ok], rev(up[ok])),
                      col = col, border = NA)
}

## labels in the right margin at the given heights, moved apart so that they
## do not overlap
margin.labels <- function(y, labels, cols, cex = 0.8){
    ok <- is.finite(y)
    if(!any(ok)) return(invisible(NULL))
    y <- y[ok]; labels <- labels[ok]; cols <- cols[ok]
    usr <- graphics::par("usr")
    h <- graphics::strheight("M", cex = cex) * 1.25
    o <- order(y)
    yy <- pmin(pmax(y[o], usr[3]), usr[4])
    for(i in seq_along(yy)[-1]) yy[i] <- max(yy[i], yy[i - 1] + h)
    over <- yy[length(yy)] - usr[4]
    if(over > 0) yy <- yy - over
    for(i in rev(seq_along(yy))[-1]) yy[i] <- min(yy[i], yy[i + 1] - h)
    graphics::text(usr[2] + 0.01 * diff(usr[1:2]), yy, labels[o], col = cols[o],
                   adj = c(0, 0.5), xpd = TRUE, cex = cex)
}

## legend in the package style
iamse.legend <- function(pos, legend, col, lwd = 2, lty = 1, pch = NA,
                         ncol = 1, cex = 0.85, bg = NA, ...){
    graphics::legend(pos, legend = legend, col = col, lwd = lwd, lty = lty,
                     pch = pch, ncol = ncol, cex = cex, seg.len = 1.6,
                     text.col = iamse.col("ink"), inset = 0.01,
                     bty = if(is.na(bg)) "n" else "o", bg = bg,
                     box.col = if(is.na(bg)) NA else iamse.col("grid"), ...)
}

## text with a white halo, readable on top of lines
halo.text <- function(x, y, labels, col = iamse.col("ink"), cex = 0.8, ...){
    d <- graphics::strheight("M", cex = cex) * 0.08
    dx <- graphics::strwidth("M", cex = cex) * 0.08
    for(a in seq(0, 2 * pi, length.out = 9)[-9])
        graphics::text(x + dx * cos(a), y + d * sin(a), labels, col = "white",
                       cex = cex, ...)
    graphics::text(x, y, labels, col = col, cex = cex, ...)
}
