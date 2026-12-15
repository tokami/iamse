#' Parameterise a stock from FishBase
#'
#' @description `fishbase_stock()` looks up a species in FishBase with the
#'   package \pkg{rfishbase} and returns the life-history inputs of an iamse
#'   stock: growth, length-weight relationship, maturity, maximum age,
#'   natural mortality and, with several seasons, the spawning season.
#'   Parameters that FishBase does not have are derived from empirical
#'   relationships, and the fishery selectivity, which FishBase cannot know,
#'   is assumed to equal maturity. Pass the result to [check_dat()].
#'
#'   \pkg{rfishbase} is not installed with iamse; install it with
#'   `install.packages("rfishbase")`.
#'
#' @details Each value comes from the first available source:
#' \describe{
#'   \item{`Linf`, `K`}{Median over the growth studies in FishBase
#'     (`popgrowth`; total length if available), on the log scale; otherwise
#'     the FishBase estimate of `K` and `Linf` from its asymptotic weight
#'     `Winf` and the length-weight relationship; otherwise `Linf` from the
#'     maximum length (Froese and Binohlan 2000).}
#'   \item{`t0`}{Median over the growth studies; otherwise Pauly's (1979)
#'     relationship \eqn{\log_{10}(-t_0) = -0.3922 - 0.2752 \log_{10}
#'     L_\infty - 1.038 \log_{10} K}.}
#'   \item{`lwa`, `lwb`}{The FishBase (Bayesian) estimate of the
#'     length-weight relationship (cm, g); otherwise the median over the
#'     length-weight studies.}
#'   \item{`Lm50`, `Lm95`}{`Lm50`: median length at first maturity over the
#'     maturity studies (females and unsexed preferred), otherwise from the
#'     growth studies, otherwise Froese and Binohlan (2000),
#'     \eqn{\log_{10} L_m = 0.8979 \log_{10} L_\infty - 0.0782}.
#'     `Lm95 = 1.1 Lm50` (assumption).}
#'   \item{`amax`}{The maximum age of FishBase, rounded up: the observed
#'     longevity in the wild, otherwise the median maximum age of the growth
#'     studies, otherwise the (modelled) estimate; a message reports sources
#'     that differ by a factor of 2 or more. Without any, the age at 95% of
#'     `Linf`, \eqn{t_0 + 3 / K}.}
#'   \item{`M`}{Then et al. (2015) from the maximum age,
#'     \eqn{M = 4.899 t_{max}^{-0.916}}, or, if the maximum age was not in
#'     FishBase, from growth, \eqn{M = 4.118 K^{0.73} L_\infty^{-0.33}}. In
#'     iamse a single `M` is the average natural mortality of the adults
#'     (see [check_dat()]).}
#'   \item{`spawning`}{With `ns > 1`, the proportion of the spawning months
#'     in each season over the spawning records of FishBase; otherwise all
#'     in the first season.}
#'   \item{`Ls50`, `Ls95`}{Equal to `Lm50`, `Lm95` (assumption), unless
#'     given.}
#' }
#' Lengths are total lengths in cm as far as FishBase reports them so. The
#' stock-recruitment relationship, steepness, unfished recruitment, the CV of
#' length at age and the fishing history are the defaults of [check_dat()];
#' give them in `...` to change them. Medians over studies pool stocks and
#' regions: for a particular stock, replace them with local estimates.
#'
#' @param species Scientific name of the species, e.g. `"Gadus morhua"`.
#' @param ns Number of seasons per year. Default `1`.
#' @param ny Number of historical years. Default `35`.
#' @param Ls50,Ls95 Lengths at 50% and 95% selectivity of the fishery.
#'   Default: the maturity parameters.
#' @param ... Further elements of the stock, e.g. `h`, `R0`, `CVlen`, or
#'   values that replace the FishBase ones (`Linf = 110`). Parameters that
#'   are derived from others (`t0`, `Lm50`, `amax`, `M`) use the given ones.
#' @param verbose Logical; print the parameters and their sources. Default
#'   `TRUE`.
#'
#' @return A list of inputs for [check_dat()], with an attribute `"sources"`:
#'   a data frame with the value and the source of each parameter.
#'
#' @references
#' Froese, R., Binohlan, C. (2000). Empirical relationships to estimate
#' asymptotic length, length at first maturity and length at maximum yield
#' per recruit in fishes. Journal of Fish Biology 56, 758-773.
#'
#' Pauly, D. (1979). Gill size and temperature as governing factors in fish
#' growth: a generalization of von Bertalanffy's growth formula. Berichte des
#' Instituts fur Meereskunde an der Universitat Kiel 63.
#'
#' Then, A.Y., Hoenig, J.M., Hall, N.G., Hewitt, D.A. (2015). Evaluating the
#' predictive performance of empirical estimators of natural mortality rate
#' using information on over 200 fish species. ICES Journal of Marine Science
#' 72, 82-92.
#'
#' @examples
#' \dontrun{
#' ## requires rfishbase and access to the FishBase data
#' cod <- fishbase_stock("Gadus morhua", ns = 4, Ls50 = 40, Ls95 = 50)
#' attr(cod, "sources")
#' dat <- check_dat(cod)
#' plot_iamse_lh(dat)
#' }
#'
#' @export
fishbase_stock <- function(species, ns = 1, ny = 35, Ls50 = NULL, Ls95 = NULL,
                           ..., verbose = TRUE){
    if(!fb_available())
        stop("fishbase_stock() needs the package 'rfishbase'. Install it with ",
             "install.packages(\"rfishbase\").", call. = FALSE)
    if(!is.character(species) || length(species) != 1 || is.na(species))
        stop("'species' has to be a single scientific name, e.g. \"Gadus morhua\".")
    name <- suppressMessages(suppressWarnings(
        tryCatch(rfishbase::validate_names(species), error = function(e) NA)))
    name <- name[!is.na(name)]
    if(length(name) == 0)
        stop("'", species, "' was not found in FishBase. Check the spelling of ",
             "the scientific name (rfishbase::common_to_sci() finds it from a ",
             "common name).", call. = FALSE)
    name <- name[1]
    get.tab <- function(fun){
        tab <- suppressMessages(suppressWarnings(tryCatch(
            getExportedValue("rfishbase", fun)(name),
            error = function(e) NULL)))
        if(is.null(tab) || nrow(tab) == 0) return(NULL)
        as.data.frame(tab)
    }
    tabs <- lapply(c(popgrowth = "popgrowth", length_weight = "length_weight",
                     maturity = "maturity", estimate = "estimate",
                     species = "species", spawning = "spawning"), get.tab)
    if(all(vapply(tabs, is.null, logical(1))))
        stop("No data for '", name, "' could be loaded from FishBase. Check ",
             "the internet connection or the rfishbase setup.", call. = FALSE)
    dat <- fb_params(tabs, name, ns = ns, ny = ny, Ls50 = Ls50, Ls95 = Ls95,
                     extra = list(...))
    if(verbose){
        src <- attr(dat, "sources")
        src$value <- format(signif(src$value, 4), drop0trailing = TRUE,
                            scientific = FALSE)
        writeLines(paste0("Stock parameters for ", name, ":"))
        print(src, row.names = FALSE, right = FALSE)
    }
    dat
}


#' Whether rfishbase can be loaded
#' @return Logical.
#' @keywords internal
fb_available <- function() requireNamespace("rfishbase", quietly = TRUE)


#' Stock parameters from FishBase tables
#'
#' @description The computations of [fishbase_stock()] on the tables it
#'   loads, so that they can be tested without FishBase.
#' @param tabs named list of data frames (`popgrowth`, `length_weight`,
#'   `maturity`, `estimate`, `species`, `spawning`; missing ones `NULL`).
#' @param name scientific name.
#' @param ns,ny,Ls50,Ls95 see [fishbase_stock()].
#' @param extra list of user values (the `...` of [fishbase_stock()]).
#' @return see [fishbase_stock()].
#' @keywords internal
fb_params <- function(tabs, name, ns = 1, ny = 35, Ls50 = NULL, Ls95 = NULL,
                      extra = list()){
    src <- data.frame(parameter = character(0), value = numeric(0),
                      source = character(0), stringsAsFactors = FALSE)
    out <- list()
    set.par <- function(par, value, source){
        if(!is.null(extra[[par]])){
            value <- extra[[par]]
            source <- "given"
        }
        out[[par]] <<- value
        src[nrow(src) + 1, ] <<- list(par, value[1], source)
        value
    }
    ## the finite, positive values of a column (optionally of some rows)
    col <- function(tab, nm, rows = NULL){
        if(is.null(tab) || !nm %in% names(tab)) return(numeric(0))
        x <- suppressWarnings(as.numeric(tab[[nm]]))
        if(!is.null(rows)) x <- x[rows]
        x[is.finite(x) & x > 0]
    }
    first <- function(...){
        for(x in list(...)) if(length(x) > 0 && is.finite(x[1])) return(x[1])
        NA_real_
    }
    gmed <- function(x) exp(stats::median(log(x)))
    nstud <- function(n, what) paste0("median of ", n, " ", what,
                                      if(n == 1) " study" else " studies")
    est <- tabs$estimate
    if(!is.null(est)) est <- est[1, , drop = FALSE]

    ## growth: popgrowth studies with Loo and K, total length preferred
    pg <- tabs$popgrowth
    gr <- NULL
    if(!is.null(pg) && all(c("Loo", "K") %in% names(pg))){
        ok <- is.finite(suppressWarnings(as.numeric(pg$Loo))) &
            is.finite(suppressWarnings(as.numeric(pg$K))) &
            suppressWarnings(as.numeric(pg$Loo)) > 0 &
            suppressWarnings(as.numeric(pg$K)) > 0
        if("Type" %in% names(pg) && any(ok & pg$Type %in% "TL"))
            ok <- ok & pg$Type %in% "TL"
        if(any(ok)) gr <- pg[ok, , drop = FALSE]
    }
    if(!is.null(gr)){
        Linf <- set.par("Linf", gmed(as.numeric(gr$Loo)),
                        nstud(nrow(gr), "growth"))
        K <- set.par("K", gmed(as.numeric(gr$K)), nstud(nrow(gr), "growth"))
    }else{
        a.e <- first(col(est, "a")); b.e <- first(col(est, "b"))
        Winf <- first(col(est, "Winf"))
        Lmax <- first(col(est, "MaxLengthTL"), col(tabs$species, "Length"))
        if(is.finite(Winf) && is.finite(a.e) && is.finite(b.e)){
            Linf <- set.par("Linf", (Winf / a.e)^(1 / b.e),
                            "FishBase estimate (from Winf and a, b)")
        }else if(is.finite(Lmax)){
            Linf <- set.par("Linf", 10^(0.044 + 0.9841 * log10(Lmax)),
                            "from max. length (Froese & Binohlan 2000)")
        }else Linf <- set.par("Linf", NA_real_, "not available")
        K <- set.par("K", first(col(est, "K")), "FishBase estimate")
    }
    if(!is.finite(Linf) || !is.finite(K))
        stop("FishBase has no growth parameters for '", name,
             "'. Give them, e.g. fishbase_stock(\"", name,
             "\", Linf = 50, K = 0.3).", call. = FALSE)

    t0s <- if(!is.null(gr) && "to" %in% names(gr))
               suppressWarnings(as.numeric(gr$to)) else numeric(0)
    t0s <- t0s[is.finite(t0s) & t0s < 1]
    if(length(t0s) > 0){
        t0 <- set.par("t0", stats::median(t0s), nstud(length(t0s), "growth"))
    }else{
        t0 <- set.par("t0", -10^(-0.3922 - 0.2752 * log10(Linf) - 1.038 * log10(K)),
                      "Pauly (1979)")
    }

    ## length-weight relationship (cm, g)
    a.e <- first(col(est, "a")); b.e <- first(col(est, "b"))
    lw <- tabs$length_weight
    if(is.finite(a.e) && is.finite(b.e)){
        set.par("lwa", a.e, "FishBase estimate")
        set.par("lwb", b.e, "FishBase estimate")
    }else if(length(col(lw, "a")) > 0 && length(col(lw, "b")) > 0){
        ok <- is.finite(suppressWarnings(as.numeric(lw$a))) &
            is.finite(suppressWarnings(as.numeric(lw$b)))
        if("Type" %in% names(lw) && any(ok & lw$Type %in% "TL"))
            ok <- ok & lw$Type %in% "TL"
        set.par("lwa", gmed(as.numeric(lw$a[ok])), nstud(sum(ok), "length-weight"))
        set.par("lwb", stats::median(as.numeric(lw$b[ok])),
                nstud(sum(ok), "length-weight"))
    }else{
        set.par("lwa", 0.01, "assumption")
        set.par("lwb", 3, "assumption (isometric growth)")
    }

    ## maturity
    mt <- tabs$maturity
    Lms <- numeric(0)
    if(!is.null(mt) && "Lm" %in% names(mt)){
        lm <- suppressWarnings(as.numeric(mt$Lm))
        ok <- is.finite(lm) & lm > 0 & lm < Linf
        if("Type1" %in% names(mt) && any(ok & mt$Type1 %in% "TL"))
            ok <- ok & (mt$Type1 %in% "TL" | is.na(mt$Type1))
        if("Sex" %in% names(mt) && any(ok & mt$Sex %in% c("female", "unsexed")))
            ok <- ok & mt$Sex %in% c("female", "unsexed")
        Lms <- lm[ok]
    }
    if(length(Lms) > 0){
        Lm50 <- set.par("Lm50", stats::median(Lms), nstud(length(Lms), "maturity"))
    }else{
        lmg <- col(pg, "Lm")
        lmg <- lmg[lmg < Linf]
        if(length(lmg) > 0){
            Lm50 <- set.par("Lm50", stats::median(lmg), nstud(length(lmg), "growth"))
        }else{
            Lm50 <- set.par("Lm50", 10^(0.8979 * log10(Linf) - 0.0782),
                            "Froese & Binohlan (2000)")
        }
    }
    Lm95 <- set.par("Lm95", min(1.1 * Lm50, 0.99 * Linf), "assumption: 1.1 Lm50")

    ## maximum age and natural mortality
    ## the observed longevity first: the AgeMax of the estimates table is
    ## modelled and can be far off (sprat: 21 years, observed 6)
    ages <- c(wild = first(col(tabs$species, "LongevityWild")),
              growth = if(length(col(pg, "tmax")) > 0)
                           stats::median(col(pg, "tmax")) else NA_real_,
              estimate = first(col(est, "AgeMax")))
    tmax <- unname(first(ages[is.finite(ages)]))
    fa <- ages[is.finite(ages)]
    tsrc <- c(wild = "FishBase longevity in the wild",
              growth = "FishBase max. age, median of the growth studies",
              estimate = "FishBase max. age (estimate)")[names(fa)[1]]
    if(is.null(extra$amax) && length(fa) > 1 && max(fa) >= 2 * min(fa))
        message("The maximum ages of FishBase for ", name, " differ: ",
                paste0(names(fa), " ", fa, collapse = ", "), ". Using ",
                tmax, " (", tsrc, "); give 'amax' (and 'M') to override.")
    if(is.null(extra$amax) && is.finite(tmax)){
        amax <- set.par("amax", ceiling(tmax), tsrc)
        M <- set.par("M", 4.899 * tmax^(-0.916), "Then et al. (2015), max. age")
    }else{
        amax <- set.par("amax", ceiling(t0 + 3 / K), "age at 95% Linf (t0 + 3/K)")
        if(!is.null(extra$amax)) tmax <- extra$amax
        M <- if(is.finite(tmax) && !is.null(extra$amax))
                 set.par("M", 4.899 * tmax^(-0.916), "Then et al. (2015), max. age")
             else set.par("M", 4.118 * K^0.73 * Linf^(-0.33),
                          "Then et al. (2015), growth")
    }

    ## spawning season
    months <- c("Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct",
                "Nov","Dec")
    sp <- tabs$spawning
    if(ns > 1){
        spawn <- NULL
        if(!is.null(sp) && all(months %in% names(sp))){
            m <- sapply(months, function(x){
                v <- suppressWarnings(as.numeric(sp[[x]]))
                sum(is.finite(v) & v > 0)
            })
            if(sum(m) > 0){
                season <- floor((seq_len(12) - 0.5) / 12 * ns) + 1
                spawn <- as.numeric(tapply(m, factor(season, levels = 1:ns), sum))
                spawn[is.na(spawn)] <- 0
                spawn <- spawn / sum(spawn)
                spsrc <- paste0("spawning months of ", nrow(sp),
                                if(nrow(sp) == 1) " record" else " records")
            }
        }
        if(is.null(spawn)){
            spawn <- c(1, rep(0, ns - 1))
            spsrc <- "no spawning months in FishBase: season 1"
        }
        out$spawning <- if(!is.null(extra$spawning)) extra$spawning else spawn
        for(s in seq_len(ns))
            src[nrow(src) + 1, ] <- list(paste0("spawning[", s, "]"),
                                         out$spawning[s],
                                         if(!is.null(extra$spawning)) "given" else spsrc)
    }

    ## selectivity
    Ls50 <- if(is.null(Ls50)) Lm50 else Ls50
    Ls95 <- if(is.null(Ls95)) Lm95 else Ls95
    if(Ls95 <= Ls50) stop("'Ls95' has to be larger than 'Ls50'.", call. = FALSE)
    set.par("Ls50", Ls50, if(identical(Ls50, Lm50)) "assumption: = Lm50" else "given")
    set.par("Ls95", Ls95, if(identical(Ls95, Lm95)) "assumption: = Lm95" else "given")

    dat <- c(list(species = name, ny = ny, ns = ns), out)
    dat <- utils::modifyList(dat, extra[setdiff(names(extra), names(dat))])
    attr(dat, "sources") <- src
    dat
}
