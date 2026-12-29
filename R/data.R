#' Check and complete the life-history data
#'
#' @description `check_dat()` validates the life-history and stock data of
#'   the operating model and completes them: missing inputs get defaults, and
#'   the per-age-season quantities (length, weight, maturity, selectivity and
#'   natural mortality at age, the age-season indices) are derived from the
#'   parameters given. Run it once before [check_set()] and
#'   [est_ref_levels()], and again after changing `dat`.
#'
#' @details Main inputs (defaults in parentheses):
#' \describe{
#'   \item{`ny`, `ns`, `amax`}{Number of historical years (35), seasons per
#'     year (1) and the maximum age (10); ages 0 to `amax`, the last being a
#'     plus group.}
#'   \item{`startYear`}{Calendar year of the first historical year (1). Only
#'     a label: the years of the observations (row names of `obs$obsCA` &
#'     co., `obs$timeC`, `obs$timeI`, `obs$timeE`) and the time axes of the
#'     plots are calendar years, `startYear + y - 1` for year `y`; everything
#'     inside iamse counts years from 1. Set by the conditioning functions
#'     to the first year of the assessment that the history matches.}
#'   \item{`Linf`, `K`, `t0`}{Von Bertalanffy growth. Missing ones default
#'     to 100, 0.1 and -0.1 (all three unless `weight` at age is given, which
#'     makes a stock without length), and length at age, the
#'     probability of length at age (`plba`, with `CVlen`, default 0.1, and
#'     `binwidth`, default 1) and the length-based processes below are
#'     derived.}
#'   \item{`lwa`, `lwb` (`lwaF`, `lwbF`)}{Length-weight relationship of the
#'     stock (of the catch); alternatively `weight` (`weightF`) at age.
#'     Default 0.01 and 3 (weight in g, length in cm); `lwaF`, `lwbF`
#'     default to `lwa`, `lwb`. See "Averages over length" below.}
#'   \item{`Lm50`, `Lm95`}{Length at 50% and 95% maturity; alternatively
#'     `mat` at age. With growth parameters and neither given, as in
#'     [fishbase_stock()]: `Lm50` from `Linf` (Froese and Binohlan 2000),
#'     \eqn{\log_{10} L_m = 0.8979 \log_{10} L_\infty - 0.0782}, and
#'     `Lm95 = 1.1 Lm50` (at most `0.99 Linf`), also if only `Lm50` is
#'     given. Not if `mat` or `sel` is given at age.}
#'   \item{`Ls50`, `Ls95`}{Length at 50% and 95% selectivity of the
#'     fishery (default: the maturity parameters); alternatively `sel` at
#'     age.}
#'   \item{`M`, `Msel`}{Natural mortality, see below.}
#'   \item{`MLinf`}{Which Linf enters the Gislason natural mortality with
#'     growth-type groups: `"group"` (default), each group's own Linf;
#'     `"population"`, the Linf of the stock (`dat$Linf`). See below.}
#'   \item{`gtgNodes`}{How the growth-type groups split the normal
#'     distribution of Linf: `"midpoint"` (default; a normal length
#'     distribution within each group) or `"slice"` (each group is its
#'     equal-probability slice of the distribution of Linf, with the exact
#'     length distribution of the slice, so that the groups together give
#'     exactly the normal distribution, tails included) or `"smooth"` (as
#'     `"slice"`, but the numbers at Linf are interpolated between the
#'     groups instead of a step at the slice bounds: each group is spread
#'     over its neighbours' slices by a hat function of the probability, so
#'     that the compositions are not lumpy where survival differs between
#'     neighbouring groups), see [gtg_groups()] and [len_dist()].}
#'   \item{`spawnSD`}{Standard deviation of the birth date within a cohort,
#'     in years (0): a fish born earlier is older and longer. Widens the
#'     length distribution of the young fish (by about the growth rate times
#'     `spawnSD`); the fish stay in their age-season group.}
#'   \item{`Mstep`}{The Gislason natural mortality of a time step:
#'     `"mid"` (default) at the length in the middle of the step, `"mean"`
#'     averaged along the growth within the step (8 points), as a continuous
#'     M would act. Matters for small fish, whose M changes fast with length,
#'     and for long time steps.}
#'   \item{`FM`, `depl`}{Historical fishing mortality, see below, and the
#'     target depletion of [est_depletion()] (0.5).}
#'   \item{`Fseason`}{Relative fishing mortality per calendar season in the
#'     projection (`ns` values, normalised to a mean of 1; default all 1).
#'     The F that takes a TAC, or the F of an F or escapement rule, is
#'     multiplied by it in each season, so a TAC is caught with this
#'     seasonal pattern and an annual F stays the sum over the seasons. The
#'     reference points ([est_ref_levels()], [sbr()], [est_productivity()])
#'     use the same pattern, so Fmsy is the annual F of a fishery with this
#'     pattern. The historical F is `dat$FM` as given.}
#'   \item{`SR`, `h`, `R0`}{Stock-recruitment function (`"bevholt"`), see
#'     [rec_func()], steepness (0.74) and unfished recruitment (1e6); `bp`,
#'     `recAlpha`, `recBeta`, `recGamma` (0) parameterise the other
#'     functions.}
#'   \item{`spawning`}{Proportion of the recruitment per season (all in
#'     season 1); normalised to sum to 1. The age-season groups count the
#'     seasons since birth; `dat$as2c` is the calendar season of each group
#'     for the main spawning season (the largest element), see Seasons
#'     below.}
#'   \item{`pzbm`}{Proportion of the total mortality before spawning (0).}
#'   \item{`surveyTimes`, `surveyBeforeAssessment`, `selI`, `q`, `beta`}{One
#'     element per survey: the time of the survey within the year
#'     (`c(1/12, 7/12)`; the survey's lengths are those at this time,
#'     `dat$plbaI`), whether it is available to the assessment of the
#'     same year (`c(TRUE, FALSE)`), its selectivity (that of the fishery),
#'     catchability (0.005) and hyperstability, \eqn{I = q B^\beta} (1).}
#'   \item{`nyC`, `nyI`, `nyE`, `catchSeasons`, `effortSeasons`}{Number of
#'     historical years with catch, index and effort observations (`ny`,
#'     `ny`, none) and whether catches and effort are observed per season
#'     (1: annual).}
#'   \item{`fixProcs`}{If `TRUE`, `weight`, `weightF`, `mat`, `matw`, `sel`
#'     and `Msel` are kept as they are when `check_dat()` is run again
#'     (`FALSE`).}
#' }
#'
#'   Natural mortality: a single value of `dat$M` is the annual
#'   natural mortality averaged over the adults, i.e. the maturity-weighted
#'   mean over the age-season groups. Its distribution over ages is given by
#'   `dat$Msel`, by default Gislason's (2010) size-dependent natural
#'   mortality, which is scaled so that its adult average is 1 (unless
#'   `dat$fixProcs`). Without `dat$M`, the Gislason natural mortality at age
#'   is used as it is and `dat$M` is its adult average. A matrix `dat$M`
#'   (years x seasons) gives the adult average per season.
#'
#'   Gislason et al. (2010) predict
#'   \eqn{M = e^{0.55} L^{-1.61} L_\infty^{1.44} K}. With growth-type groups
#'   (`dat$ngtg > 1`), `dat$MLinf = "group"` (default) uses each group's own
#'   Linf: a fast grower is longer at a given age, which lowers its M, but
#'   has the larger Linf, which raises it, so M depends almost only on age
#'   (\eqn{\propto L_{\infty,g}^{-0.17}}). `dat$MLinf = "population"` uses
#'   the stock's Linf for all groups: M depends only on length, so at a given
#'   age the fast growers die more slowly and the survivors of a cohort shift
#'   towards them (natural mortality from size-dependent predation). The two
#'   are the same with one group. Length-based assessments may assume either
#'   (e.g. TropFishR2's `m_gislason(by = "length")` is the population form),
#'   and estimates of low F are sensitive to the difference.
#'
#'   Inputs at age: `mat`, `weight`, `weightF`, the elements of `sel`,
#'   `Msel` and `selI` can be given as a matrix with one row per age (0 to
#'   `amax`) and one column per season, as a vector with one value per
#'   age-season group (`amax * ns`, age-season order: age 0 season 1, age 0
#'   season 2, ...) or as one value per age (used in all seasons). They are
#'   stored as vectors in age-season order (`sel`, `Msel`, `selI` as lists
#'   of them; `weight`, `weightF` as a matrix with one column per year if
#'   they vary over time). A single `sel` (not a list) is scaled to a
#'   maximum of 1. Without growth parameters and `Msel`, natural mortality
#'   is the same at all ages; `Msel` is scaled to an adult average of 1 as
#'   above, also when given at age.
#'
#'   Seasons: the columns of `dat$FM` and `dat$M` are calendar seasons
#'   (season 1 starts the year). The age-season groups are counted from
#'   birth, and each takes the F and M of the calendar season it is in when
#'   its cohort is born in the main spawning season (`dat$as2c`). With one
#'   spawning season this is exact for any season; with spawning in several
#'   seasons, the cohorts born in the other seasons get the F and M of the
#'   main one's calendar (an approximation).
#'
#'   Historical fishing mortality: without `dat$FM`, the fishing history of a
#'   developing fishery, peaking at the natural mortality of the exploited
#'   ages. [est_depletion()] rescales it to a given depletion. A vector of
#'   length `ny` is the annual F, spread evenly over the seasons; otherwise
#'   `dat$FM` is a years x seasons matrix.
#'
#'   Averages over length: within an age-season group, length is normal with
#'   mean `LA` and CV `CVlen`, and every process derived from length is
#'   averaged over these lengths, including products of processes:
#'   `weight` is the mean weight of the group (not the weight at its mean
#'   length, which is about \eqn{3 CV^2} lower); `weightF` is the mean
#'   weight of the caught fish, \eqn{E[s w] / E[s]} with the selectivity at
#'   length (per year if `Ls50`, `Ls95` vary); and `matw`, the spawning
#'   maturity, is the biomass-weighted maturity \eqn{E[w m] / E[w]}, so that
#'   `weight * matw` is the mean spawning biomass of a fish of the group.
#'   All spawning biomasses use `matw`; `mat` stays the proportion mature
#'   (used for the observations and to scale `M`). Without length-based
#'   maturity, `matw` is `mat`. The survey biomass index uses `weightF`
#'   if the survey has the selectivity of the fishery of the year (the
#'   default of `selI`), and `weight` if it has a selectivity of its own:
#'   `selI` is at age, so the survey is assumed not to select within an
#'   age-season group.
#'
#'   Fecundity: `dat$fecun` is the relative fecundity per unit of mature
#'   biomass (default 1), a single value, one value per age (0 to `amax`) or per
#'   age-season group (`amax * ns`). The spawning output that drives
#'   recruitment is \eqn{\sum N w m f e^{-p_{zbm} Z}}; the reported spawning
#'   biomass (SSB) does not include it. With Beverton-Holt recruitment
#'   parameterised by steepness, only the pattern over ages matters; with
#'   `dat$recAlpha`, `dat$recBeta` or `dat$bp`, these refer to the spawning
#'   output.
#'
#' @param dat List with the life-history and stock data; `NULL` (default)
#'   gives a generic stock with all defaults. See Details.
#' @param verbose Logical; print messages about the defaults that are used.
#'   Default `TRUE`.
#'
#' @return The completed data list `dat`.
#'
#' @seealso [check_set()], [est_ref_levels()], [stocklist] for example
#'   stocks.
#'
#' @examples
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' c(ny = dat$ny, ns = dat$ns, amax = dat$amax)
#'
#' @export
check_dat <- function(dat = NULL, verbose = TRUE){
    if(is.null(dat)) dat <- list()

    ## Do not change processes (sel, mat, weight, weightF) when re-running check_dat()
    if(is.null(dat$fixProcs)) dat$fixProcs <- FALSE


    ## Number of historic years
    ##------------------
    if(!any(names(dat) == "ny")){
        dat$ny <- 35
    }
    ny <- dat$ny

    ## Number of seasons
    ##------------------
    if(!any(names(dat) == "ns")){
        dat$ns <- 1
    }
    ns <- dat$ns
    nt <- ny * ns

    ## ages
    ##------------------
    if(!any(names(dat) == "amax")) dat$amax <- 10 ## stop("Maximum age missing: amax")
    amax <- dat$amax + 1
    asmax <- amax * ns
    dat$asmax <- asmax
    ages <- 0:(amax-1)
    ## OLD: ages <- t(t(matrix(rep(ages,ns),ncol=ns,nrow=amax)) + seq(0, 1-1/ns, 1/ns))
    ds05 <- 1/ns/2
    ages <- t(t(matrix(rep(0:(amax-1),each = ns),ncol=ns,nrow=amax, byrow=TRUE)) + seq(ds05, 1-ds05, length.out=ns))
    dat$ages <- ages

    agesAll <- matrix(rep(0:(amax-1),each = ns*ns),ncol=ns,nrow=asmax, byrow=TRUE) +
        matrix(rep(seq(ds05,1-ds05,length.out=ns),ns),ncol=ns,nrow=asmax, byrow=TRUE) +
        matrix(rep(ds05,ns*asmax),ncol=ns,nrow=asmax, byrow=TRUE) *
        matrix(rep(seq(0,(2*ns-1),2),amax),ncol=ns,nrow=asmax)

    dat$yvec <- rep(1:ny, each = ns)
    dat$svec <- rep(1:ns, ny)
    dat$s1vec <- seq(1, nt, ns)
    dat$s1avec <- seq(1, asmax, ns)

    ## growth-type groups: the vectors at age are stacked over the groups
    if(is.null(dat$ngtg)) dat$ngtg <- 1
    ngtg <- dat$ngtg
    if(!is.numeric(ngtg) || length(ngtg) != 1 || ngtg < 1 || ngtg != round(ngtg))
        stop("dat$ngtg (number of growth-type groups) has to be a positive integer.")
    dat$as2a <- rep(rep(1:amax, each = ns), ngtg)
    dat$as2s <- rep(rep(1:ns, amax), ngtg)
    ## the calendar season of each age-season group, for the (main) spawning
    ## season: the columns of dat$FM and dat$M are calendar seasons
    dat$as2c <- cal_season(dat$as2s, ns, dat$spawning)


    ## Parameterisation on life history parameters
    ##------------------
    if(!any(names(dat) == "Linf")){
        dat$Linf <- NULL
    }else Linf <- dat$Linf
    if(!any(names(dat) == "K")){
        dat$K <- NULL
    }else K <- dat$K
    if(!any(names(dat) == "t0")){
        dat$t0 <- NULL
    }else t0 <- dat$t0
    ## a stock without growth parameters and without weight at age
    ## (e.g. check_dat(NULL)) gets the default growth
    if(all(is.null(dat$Linf), is.null(dat$K), is.null(dat$t0)) &&
       !any(names(dat) == "weight")){
        dat$Linf <- 100
        if(verbose) writeLines("Growth parameters missing: dat$Linf, dat$K, dat$t0. Setting them to the defaults 100, 0.1 and -0.1.")
    }
    if(is.null(dat$Linf) && any(!is.null(dat$K), !is.null(dat$t0))) dat$Linf <- 100 ## stop("dat$Linf not provided.")
    if(is.null(dat$K) && any(!is.null(dat$Linf), !is.null(dat$t0))) dat$K <- 0.1 ## stop("dat$K not provided.")
    if(is.null(dat$t0) && any(!is.null(dat$Linf), !is.null(dat$K))) dat$t0 <- -0.1 ## stop("dat$t0 not provided.")
    Linf <- dat$Linf; K <- dat$K; t0 <- dat$t0
    if(!any(is.null(dat$t0), is.null(dat$Linf), is.null(dat$K))){
        LA <- dat$Linf * (1 - exp(-dat$K * (as.vector(t(ages)) - dat$t0)))
    }else{
        LA <- NULL
    }
    if(is.null(dat$CVlen) && !is.null(LA)) dat$CVlen <- 0.1
    ## spread of the birth date within a cohort (years), see len_dist()
    if(is.null(dat$spawnSD)) dat$spawnSD <- 0
    if(!(is.numeric(dat$spawnSD) && length(dat$spawnSD) == 1 &&
         is.finite(dat$spawnSD) && dat$spawnSD >= 0))
        stop("dat$spawnSD (sd of the birth date within a cohort, in years) has to be ",
             "a non-negative number.", call. = FALSE)
    if(ngtg > 1){
        if(is.null(LA))
            stop("Growth-type groups (dat$ngtg > 1) need the growth parameters ",
                 "dat$Linf, dat$K and dat$t0.")
        if(is.null(dat$gtgNodes)) dat$gtgNodes <- "midpoint"
        if(!(length(dat$gtgNodes) == 1 && dat$gtgNodes %in% c("midpoint", "slice", "smooth")))
            stop("dat$gtgNodes must be \"midpoint\", \"slice\" or \"smooth\".", call. = FALSE)
        gg <- gtg_groups(ngtg, dat$CVlen, dat$gtgNodes)
        ## group by group: Linf of group g = Linf * (1 + CVlen * z_g)
        LA <- as.vector(outer(LA, gg$mult))
        Linf <- rep(dat$Linf * gg$mult, each = asmax)
        dat$Linfgtg <- dat$Linf * gg$mult
        dat$CVgtg <- gg$cvw
    }
    dat$LA <- LA
    if(!any(names(dat) == "binwidth")){
        if(is.null(LA)){
            dat$binwidth <- NULL
        }else dat$binwidth <- 1
    }
    binwidth <- dat$binwidth

    ## age-length key
    if(!is.null(LA)){
        ## up to 4 SD above Linf, so that the averages over the length
        ## classes are not truncated for the old fish (it used to end at
        ## 1.2 * Linf, which cut ~9% of the oldest fish at CVlen = 0.15)
        lmax <- dat$Linf * max(1.2, 1 + 4 * dat$CVlen)
        if(ngtg > 1) lmax <- max(lmax, max(dat$Linfgtg * (1 + 4 * gg$cvw)))
        mids <- seq((binwidth/2), lmax, by = binwidth)
        dat$mids <- mids
        ## the length distribution of the age-season groups (R/lendist.R):
        ## growth-type groups (exact slices with gtgNodes = "slice"), spread
        ## of the birth date; plba_of(off) at an offset of age (years)
        ld <- len_dist(as.vector(t(ages)), dat$Linf, dat$K, dat$t0, dat$CVlen, ngtg,
                       if(ngtg > 1) dat$gtgNodes else "midpoint", dat$spawnSD,
                       mids, binwidth)
        plba_of <- function(off = 0) len_dist_plba(ld, off)
        lmom <- function(b) len_dist_moment(ld, b)
        plba <- plba_of(0)
    }else plba <- NULL
    dat$plba <- plba

    ## length-age key
    if(!is.null(LA)){
        nA   <- nrow(plba)
        nL   <- ncol(plba)

        ## Prior on ages P(age = a); uniform as default
        p_age <- rep(1 / nA, nA)

        ## Multiply P(l|a) by prior P(a)
        tmp <- plba * p_age  ## recycling over rows: tmp[a,l] = plba[a,l] * p_age[a]

        ## Denominator: for each length bin l, sum over ages
        den <- colSums(tmp)  ## length nL

        ## Avoid division by zero
        den[den == 0] <- 1

        ## Now get P(age|length) for each length bin
        pabl_AL <- sweep(tmp, 2, den, "/")  ## still age × length

        ## Store as length × age (more natural for length–age key)
        pabl <- t(pabl_AL)  ## dim: nL × nA

    }else pabl <- NULL
    dat$pabl <- pabl

    ## weight at age
    ##------------------
    if(!any(names(dat) == "lwa")){
        lwa <- NULL
    }else lwa <- dat$lwa
    if(!any(names(dat) == "lwb")){
        lwb <- NULL
    }else lwb <- dat$lwb
    if(is.null(lwa) && !is.null(lwb)) stop("Length-weight coefficient missing: dat$lwa")
    if(is.null(lwb) && !is.null(lwa)) stop("Length-weight exponent missing: dat$lwb")
    if(is.null(lwa) && !is.null(LA) && !any(names(dat) == "weight")){
        lwa <- dat$lwa <- 0.01
        lwb <- dat$lwb <- 3
        if(verbose) writeLines("Length-weight relationship missing: dat$lwa, dat$lwb. Setting them to 0.01 and 3 (weight in g, length in cm).")
    }
    if(is.null(LA) && !is.null(lwa) && verbose) writeLines("Parameters of the length-weight relationship not used because growth parameters for the age-length key not provided.")
    ## the mean weight of an age-season group, not the weight at its mean
    ## length (which is ~3% lower at CVlen = 0.1, see len_moment())
    if(any(is.null(LA),is.null(lwb),is.null(lwa))){
        if(!any(names(dat) == "weight")) dat$weight <- NA
    }else if(!dat$fixProcs || is.null(dat$weight)){
        if(length(lwa) == 1 && length(lwb) == 1){
            dat$weight <- lwa * lmom(lwb)
        }else if((length(lwa) == 1 && length(lwb) == ny) ||
                 (length(lwa) == ny && length(lwb) == 1) ||
                 (length(lwa) == ny && length(lwb) == ny)){
            lwa <- rep_len(lwa, ny); lwb <- rep_len(lwb, ny)
            dat$weight <- sapply(1:dat$ny, function(x) lwa[x] * lmom(lwb[x]))
        }else stop("Length of lwa and lwb is neither 1 nor ny. Don't know what to do.")
    }
    ## at age: a vector in age-season order, or one column per year
    dat$weight <- at_age_weight(dat$weight, amax, ns, "weight", ngtg)


    ## weight at age (fishery)
    ##------------------
    if(!any(names(dat) == "lwaF")){
        lwaF <- NULL
    }else lwaF <- dat$lwaF
    if(!any(names(dat) == "lwbF")){
        lwbF <- NULL
    }else lwbF <- dat$lwbF
    if(is.null(lwaF) && !is.null(lwbF)) stop("Length-weight coefficient for catch weight-at-age missing: dat$lwaF")
    if(is.null(lwbF) && !is.null(lwaF)) stop("Length-weight exponent for catch weight-at-age missing: dat$lwbF")
    if(is.null(lwaF) && !is.null(lwa)){
        lwaF <- lwa
        if(verbose) writeLines("Length-weight coefficient for catch weight-at-age missing: dat$lwaF. Setting dat$lwaF equal to stock length-weight coefficient: dat$lwa")
    }
    if(is.null(lwbF) && !is.null(lwb)){
        lwbF <- lwb
        if(verbose) writeLines("Length-weight exponent for catch weight-at-age missing: dat$lwbF. Setting dat$lwbF equal to stock length-weight exponent: dat$lwb")
    }
    dat$lwaF <- lwaF
    dat$lwbF <- lwbF
    ## mean weight of the group here; the larger size of the caught fish is
    ## added below, once the selectivity is known
    weightF.lw <- FALSE
    if(any(is.null(LA),is.null(lwbF),is.null(lwaF))){
        if(!any(names(dat) == "weightF")) dat$weightF <- NA
    }else if(!dat$fixProcs || is.null(dat$weightF)){
        weightF.lw <- TRUE
        if(length(lwaF) == 1 && length(lwbF) == 1){
            dat$weightF <- lwaF * lmom(lwbF)
        }else if((length(lwaF) == 1 && length(lwbF) == ny) ||
                 (length(lwaF) == ny && length(lwbF) == 1) ||
                 (length(lwaF) == ny && length(lwbF) == ny)){
            lwaF <- rep_len(lwaF, ny); lwbF <- rep_len(lwbF, ny)
            dat$weightF <- sapply(1:dat$ny, function(x) lwaF[x] * lmom(lwbF[x]))
        }else stop("Length of lwaF and lwbF is neither 1 nor ny. Don't know what to do.")
    }
    dat$weightF <- at_age_weight(dat$weightF, amax, ns, "weightF", ngtg)


    ## maturity
    ##------------------
    if(!any(names(dat) == "Lm50")){
        Lm50 <- NULL
    }else Lm50 <- dat$Lm50
    if(!any(names(dat) == "Lm95")){
        Lm95 <- NULL
    }else Lm95 <- dat$Lm95
    if(is.null(Lm50) && !is.null(Lm95)) stop("Length at 50% maturity missing: dat$Lm50")
    ## defaults as in fishbase_stock(): Lm50 from Linf (Froese and Binohlan
    ## 2000), Lm95 = 1.1 Lm50
    if(is.null(Lm50) && !is.null(LA) && !any(names(dat) %in% c("mat", "sel"))){
        Lm50 <- 10^(0.8979 * log10(max(dat$Linf)) - 0.0782)
        dat$Lm50 <- Lm50
        if(verbose) writeLines(paste0("Length at 50% maturity missing: dat$Lm50. Setting it from Linf (Froese and Binohlan 2000): ",
                                      signif(Lm50, 3), "."))
    }
    if(is.null(Lm95) && !is.null(Lm50)){
        Lm95 <- if(is.null(dat$Linf)) 1.1 * Lm50 else min(1.1 * Lm50, 0.99 * max(dat$Linf))
        dat$Lm95 <- Lm95
        if(verbose) writeLines(paste0("Length at 95% maturity missing: dat$Lm95. Setting it to 1.1 * dat$Lm50: ",
                                      signif(Lm95, 3), "."))
    }
    if(any(is.null(LA),is.null(Lm50),is.null(Lm95))){
        if(!any(names(dat) == "mat")) dat$mat <- NA
    }else if(!dat$fixProcs) dat$mat <- get_mat(Lm50, Lm95, mids, plba)
    dat$mat <- at_age_vec(dat$mat, amax, ns, "mat", ngtg)


    ## selectivity
    ##------------------
    if(!any(names(dat) == "Ls50")){
        Ls50 <- NULL
    }else Ls50 <- dat$Ls50
    if(!any(names(dat) == "Ls95")){
        Ls95 <- NULL
    }else Ls95 <- dat$Ls95
    if(is.null(Ls50) && !is.null(Ls95)) stop("Length at 50% selectivity missing: dat$Ls50")
    if(is.null(Ls95) && !is.null(Ls50)) stop("Length at 95% selectivity missing: dat$Ls95")
    if(is.null(Ls50) && !is.null(Lm50)){
        Ls50 <- Lm50
        if(verbose) writeLines("Length at 50% selectivity missing: dat$Ls50. Setting dat$Ls50 equal to maturity parameter: dat$Lm50.")
    }
    if(is.null(Ls95) && !is.null(Lm95)){
        Ls95 <- Lm95
        if(verbose) writeLines("Length at 95% selectivity missing: dat$Ls95. Setting dat$Ls95 equal to maturity parameter: dat$Lm95.")
    }
    if(any(is.null(LA),is.null(Ls50),is.null(Ls95))){
        if(!any(names(dat) == "sel")) dat$sel <- list(NA)
    }else if(!dat$fixProcs) dat$sel <- get_sel(Ls50, Ls95, mids, plba)

    ## a list of vectors in age-season order, one per year (or one for all)
    if(!is.list(dat$sel)){
        dat$sel <- at_age_vec(dat$sel, amax, ns, "sel", ngtg)
        if(any(is.finite(dat$sel))) dat$sel <- dat$sel / max(dat$sel, na.rm = TRUE)
    }
    dat$sel <- at_age_list(dat$sel, amax, ns, "sel", ngtg)
    if(length(dat$sel) < ny && length(dat$sel) != 1) stop("Selectivity at age ('dat$sel') has incorrect dimensions. dat$sel has to be a matrix with dimensions: maximum age + 1 (age 0) x the number of seasons (rows x columns), or a list of such matrices with one element per year (at least dat$ny)!")


    ## averages over the lengths within the age-season groups
    ##------------------
    ## A product of length-dependent processes has to be averaged as a
    ## product: the caught fish are larger than the average fish of their
    ## group, and the mature fish are the heavier ones.
    ## Catch weight = mean weight of the caught fish, E[s w] / E[s], when the
    ## selectivity is derived from Ls50, Ls95 (one factor per element of
    ## dat$sel, i.e. per year if it varies).
    sel.lw <- !is.null(LA) && !is.null(Ls50) && !is.null(Ls95) && !dat$fixProcs
    if(weightF.lw && sel.lw){
        nsel <- max(length(Ls50), length(Ls95))
        Ls50v <- rep_len(Ls50, nsel); Ls95v <- rep_len(Ls95, nsel)
        lwbFv <- rep_len(lwbF, ny)
        fac <- function(y){
            i <- min(y, nsel)
            selL <- logistic_len(mids, Ls50v[i], Ls95v[i])
            len_cov_factor(plba, selL, mids ^ lwbFv[y])
        }
        if(nsel == 1 && !is.matrix(dat$weightF) && length(unique(lwbFv)) == 1){
            dat$weightF <- dat$weightF * fac(1)
        }else{
            wF <- dat$weightF
            if(!is.matrix(wF)) wF <- matrix(wF, length(wF), ny)
            dat$weightF <- sapply(1:ny, function(y) wF[, y] * fac(y))
        }
    }
    ## Spawning maturity: the biomass-weighted maturity E[w m] / E[w], so that
    ## N * weight * matw is the spawning biomass. All spawning biomasses use
    ## it (see spawn_mat()); dat$mat stays the proportion mature (M scaling,
    ## observations).
    if(!is.null(LA) && !is.null(Lm50) && !is.null(Lm95) && !is.null(lwb) &&
       (!dat$fixProcs || is.null(dat$matw))){
        matL <- logistic_len(mids, Lm50, Lm95)
        matw <- len_cov_factor(plba, mids ^ mean(lwb), matL) *
            as.numeric(plba %*% matL)
        ## where the group has no mass on the length classes
        bad <- !is.finite(matw)
        matw[bad] <- dat$mat[bad]
        dat$matw <- matw
    }else if(!dat$fixProcs || is.null(dat$matw)){
        ## a vector in age-season order: sim_pop() (C++) would read a matrix
        ## column by column, i.e. by season
        dat$matw <- dat$mat
    }


    ## fecundity
    ##------------------
    ## relative fecundity per unit of mature biomass, per age-season group
    dat$fecun <- fec_vec(dat$fecun, dat$as2a)


    ## natural mortality at length (relative)
    ##------------------
    ## A single value of M is the average natural mortality of the adults:
    ## Msel is scaled so that its maturity-weighted mean over the age-season
    ## groups is 1 (see adult_mean()). Without M, the Gislason (2010) M at
    ## length is used as it is, and M is its adult average.
    ## Without growth parameters and Msel, M is the same at all ages.
    Mgislason <- NULL
    ## Linf in the Gislason M: each growth-type group's own (default) or the
    ## stock's (M depends only on length)
    if(is.null(dat$MLinf)) dat$MLinf <- "group"
    if(!(length(dat$MLinf) == 1 && dat$MLinf %in% c("group", "population")))
        stop("dat$MLinf must be \"group\" or \"population\".", call. = FALSE)
    LinfM <- if(dat$MLinf == "population") dat$Linf else Linf
    ## the Gislason M of a time step: at the length in the middle of the step
    ## (default) or averaged along the growth within the step ("mean", on
    ## n_sub points), so that the survival over the step is that of the mean
    ## M experienced, also when M changes fast with length (small fish)
    if(is.null(dat$Mstep)) dat$Mstep <- "mid"
    if(!(length(dat$Mstep) == 1 && dat$Mstep %in% c("mid", "mean")))
        stop("dat$Mstep must be \"mid\" or \"mean\".", call. = FALSE)
    ## M = exp(0.55) K Linf^1.44 max(L, 10)^-1.61 (Gislason et al. 2010; M
    ## constant below 10 cm, as get_msel()), averaged over the continuous
    ## length distribution of each group (len_dist_moment(), by quadrature),
    ## not over the length classes: a young group's length spread is below
    ## one class, and with M at the class midpoints neighbouring groups got
    ## the same M (plateaus and steps in their survival, lumpy compositions)
    gis_at <- function(o) list(exp(0.55) * K * LinfM^1.44 *
                               len_dist_moment(ld, -1.61, off = o, lmin = 10))
    gislason <- function(){
        if(dat$Mstep == "mid") return(gis_at(0))
        n_sub <- 8
        off <- ((seq_len(n_sub) - 0.5) / n_sub - 0.5) / ns
        acc <- 0
        for(o in off) acc <- acc + gis_at(o)[[1]] / n_sub
        list(acc)
    }
    if(!any(names(dat) == "Msel")){
        if(is.null(LA)){
            dat$Msel <- list(rep(1, asmax * ngtg))
        }else{
            if(verbose) writeLines("No natural mortality at age provided. Setting M-at-age based on the Gislason's (2010) empirical formula.")
            Mgislason <- gislason()
            dat$Msel <- Mgislason
        }
    }
    ## a list of vectors in age-season order, one per year (or one for all)
    dat$Msel <- at_age_list(dat$Msel, amax, ns, "Msel", ngtg)
    if(length(dat$Msel) < ny && length(dat$Msel) != 1) stop("Natural mortality at age (dat$Msel) has incorrect dimensions. dat$Msel has to be a matrix with dimensions: maximum age + 1 (age 0) x the number of seasons (rows x columns), or a list of such matrices with one element per year (at least dat$ny)!")
    if(!dat$fixProcs){
        ## one scaling for all years, so that changes over time remain
        Msc <- adult_mean(dat$Msel[[1]], dat$mat)
        if(is.finite(Msc) && Msc > 0)
            dat$Msel <- lapply(dat$Msel, function(x) x / Msc)
    }

    ## natural mortality over time
    ##------------------
    if(is.null(LA)){
        if(!any(names(dat) == "M")){
            dat$M <- matrix(NA, nrow = ny, ncol = ns)
        }else if(length(dat$M) == 1 && !dat$fixProcs){
            dat$M <- matrix(rep(dat$M,ny)/ns, nrow = ny, ncol = ns, byrow=TRUE)
        }else if(is.matrix(dat$M) && nrow(dat$M) < ny){
            if(verbose) writeLines("dat$M has fewer rows than years (dat$ny). Extending the M matrix with M of the last provided year.")
            dat$M <- pad_m(dat$M, ny, ns)
        }
    }else{
        if(!any(names(dat) == "M")){
            if(verbose) writeLines("No natural mortality provided. Setting time-invariant M corresponding to annual M based Gislason's formula and growth parameters.")
            if(is.null(Mgislason))
                Mgislason <- gislason()
            Mad <- adult_mean(Mgislason[[1]], dat$mat)
            dat$M <- matrix(Mad / ns, nrow = ny, ncol = ns)
        }else if(length(dat$M) == 1 && !dat$fixProcs){
            dat$M <- matrix(rep(dat$M,ny)/ns, nrow = ny, ncol = ns, byrow=TRUE)
        }else if(is.matrix(dat$M) && ncol(dat$M) == ns && nrow(dat$M) < ny){
            ## as in the age-based branch: repeat the last year
            if(verbose) writeLines("dat$M has fewer rows than years (dat$ny). Extending the M matrix with M of the last provided year.")
            dat$M <- pad_m(dat$M, ny, ns)
        }else if(length(dat$M) > 1 &&
                 (!is.matrix(dat$M) || ncol(dat$M) != ns || nrow(dat$M) < ny)){
            stop(paste0("Intra-annual natural mortality ('dat$M') has dimensions ",
                        paste0(dim(dat$M),collapse=" x "),
                        ". It should either be a single numeric or correspond to a matrix with dimensions: dat$ny x dat$ns."))
        }
    }


    ## historic fishing mortality
    ##------------------
    timeseries <- c(seq(1970,2015,5), 2019)
    eff <- c(0.1, 0.2, 0.35, 0.55, 0.7, 0.8, 0.9, 0.97, 1.0, 1.0, 0.9)
    effrel <- eff/max(eff)
    mod <- stats::smooth.spline(x=timeseries, y=effrel)
    ## The default effort shape peaks at 1. It is scaled so that F peaks at
    ## the natural mortality of the exploited ages (F = M, a common proxy for
    ## Fmsy), so that the default history neither leaves the stock unfished
    ## nor drives a slow-growing stock extinct. Use est_depletion() to scale it
    ## to a given depletion instead.
    Fdefault <- function(){
        msel <- if(is.list(dat$Msel)) dat$Msel[[1]] else dat$Msel
        sel <- if(is.list(dat$sel)) dat$sel[[1]] else dat$sel
        msel <- as_age_season(msel)
        sel <- as_age_season(sel)
        if(length(msel) != length(sel)) return(1)
        if(any(is.na(msel))) msel[] <- 1
        if(any(is.na(sel))) sel[] <- 1
        Ms <- if(is.matrix(dat$M)) dat$M[ny, ] else rep(dat$M[1] / ns, ns)
        ## annual natural mortality rate of each age-season group
        Mg <- Ms[rep_len(dat$as2c, length(msel))] * ns * msel
        res <- sum(Mg * sel) / sum(sel)
        ## M not (yet) known, e.g. for age-based input: unscaled shape
        if(length(res) != 1 || !is.finite(res) || res <= 0) res <- 1
        res
    }
    if(!any(names(dat) == "FM")){
        tmp <- stats::predict(mod, x = seq(1970, 2019, length.out = ny))$y * Fdefault()
        dat$FM <- matrix(rep(tmp / ns, each = ns), nrow = ny, ncol = ns, byrow = TRUE)
    }else if(is.null(dim(dat$FM)) && length(dat$FM) == ny){
        ## annual F, spread evenly over the seasons
        dat$FM <- matrix(rep(dat$FM / ns, each = ns), nrow = ny, ncol = ns, byrow = TRUE)
    }else if(is.null(dim(dat$FM)) || any(dim(dat$FM) != c(ny,ns))){
        ## a vector of another length than ny has no dim: any(NULL != .)
        ## would be FALSE and keep it
        writeLines("dat$FM does not have the correct dimensions. dat$FM has to be a vector of length ny (annual F) or a matrix with dimensions: number of years x the number of seasons (rows x columns). Overwriting FM with default values.")
        tmp <- stats::predict(mod, x = seq(1970, 2019, length.out = ny))$y * Fdefault()
        dat$FM <- matrix(rep(tmp / ns, each = ns), nrow = ny, ncol = ns, byrow = TRUE)
    }


    ## Seasonal pattern of F in the projection (mean 1)
    dat$Fseason <- fseason_of(dat)

    ## Depletion level final year
    ##------------------
    if(!"depl" %in% names(dat)){
        dat$depl <- 0.5
    }

    ## Depletion relative to
    ##------------------
    if(!"depl.quant" %in% names(dat)){
        dat$depl.quant <- "Bmsy"  ## est_depletion() does not support B0
    }

    ## Depletion level with probability
    ##------------------
    if(!"depl.prob" %in% names(dat)){
        dat$depl.prob <- 0.5
    }

    ## initial pop size
    ##------------------
    if(!"initN" %in% names(dat)){
        dat$initN <- rep(0, amax)
    }

    ## Fishing
    ##------------------
    if(!"initF" %in% names(dat)){
        dat$initF <- 0.2
    }

    ## recruitment
    ##------------------
    if(!"SR" %in% names(dat)){
        dat$SR <- "bevholt"
    }
    if(length(dat$SR) != 1 || !dat$SR %in% sr_funs)
        stop("dat$SR has to be one of: ", paste(sr_funs, collapse = ", "), ".")
    if(dat$SR == "bevholt2" && any(c(length(dat$recAlpha), length(dat$recBeta)) == 0))
        stop("dat$SR = \"bevholt2\" needs dat$recAlpha and dat$recBeta: R = S / (recAlpha + recBeta * S).")
    if(!"h" %in% names(dat)){
        dat$h <- 0.74              ## mean of Thorson 2018
    }
    if(!"R0" %in% names(dat)){
        dat$R0 <- 1e6
    }
    if(!"bp" %in% names(dat)){
        dat$bp <- 0
    }
    if(!"recBeta" %in% names(dat)){
        dat$recBeta <- 0
    }
    if(!"recGamma" %in% names(dat)){
        dat$recGamma <- 0  ## measure of the radius of curvature near the breakpoint (as gamma -> 0 = sharp bent like hockey-stick)
    }
    if(!"recAlpha" %in% names(dat)){
        dat$recAlpha <- 0
    }
    if(!"recBeta" %in% names(dat)){
        dat$recBeta <- 0
    }
    if(is.null(dat$spawning)){
        if(ns == 1){
            dat$spawning <- 1
        }else{
            dat$spawning <- c(1, rep(0, ns-1))
        }
    }else if(length(dat$spawning) != ns){
        writeLines("The length of 'dat$spawning' is not equal to number of seasons (dat$ns). Assuming spawning in first season.")
        if(ns == 1){
            dat$spawning <- 1
        }else{
            dat$spawning <- c(1, rep(0, ns-1))
        }
    }
    dat$spawning <- dat$spawning / sum(dat$spawning)
    if(!"age0" %in% names(dat)){
        dat$age0 <- 0
    }
    dat$indage0 <- which.min(abs(t(ages) - 1/ns/2 - dat$age0))

    ## pzbm
    ##------------------
    if(!"pzbm" %in% names(dat)){
        dat$pzbm <- 0
    }


    ## Survey information
    ##------------------
    ## North Sea - IBITS: the majority of countries have only carried
    ## out a survey twice a year; a first quarter survey (January-February) and a
    ## third quarter survey (August-September)
    if(is.null(dat$surveyTimes)) dat$surveyTimes <- c(1/12, 7/12)
    nsurv <- length(dat$surveyTimes)

    if(is.null(dat$surveyBeforeAssessment)) dat$surveyBeforeAssessment <- c(TRUE, FALSE)

    ## the length distribution at the time of each survey: the age-season
    ## groups have the age of the middle of their time step, the fish in a
    ## survey that of the survey date (NULL: at the middle, dat$plba; see
    ## survey_plba())
    dat$plbaI <- NULL
    if(!is.null(LA) && all(is.finite(dat$surveyTimes)))
        dat$plbaI <- lapply(dat$surveyTimes, function(t){
            off <- survey_offset(t, ns)
            if(abs(off) < 1e-10) NULL else plba_of(off)
        })

    ## survey selectivities and timings
    if(is.null(dat$selI)){
        dat$selI <- list()
        for(i in 1:nsurv){
            dat$selI[[i]] <- dat$sel[[1]]
        }
    }
    dat$selI <- at_age_list(dat$selI, amax, ns, "selI", ngtg)

    ## catchability
    if(!any(names(dat) == "q")) dat$q <- 0.005
    if(!any(names(dat) == "beta")) dat$beta <- 1  ## survey hyperstability: I = q * B^beta (beta < 1: hyperstable)

    ## effort coefficient
    if(!any(names(dat) == "qE")) dat$qE <- 5e2

    if(is.null(dat$nyC)) dat$nyC <- ny
    if(is.null(dat$nyI)) dat$nyI <- rep(ny, nsurv)
    if(is.null(dat$nyE)) dat$nyE <- NA
    ## observation periods longer than the history: a data problem, so a
    ## warning regardless of verbose (init_pop() would cap them silently)
    for(nm in c("nyC", "nyI", "nyE")){
        v <- dat[[nm]]
        if(is.numeric(v) && any(v > ny, na.rm = TRUE)){
            warning("dat$", nm, " (", paste(v, collapse = ", "),
                    ") is larger than the historical period (dat$ny = ", ny,
                    "). Setting it to dat$ny.", call. = FALSE)
            dat[[nm]] <- pmin(v, ny)
        }
    }

    ## Calendar year of the first historical year (a label)
    if(is.null(dat$startYear)) dat$startYear <- 1
    if(!(length(dat$startYear) == 1 && is.finite(dat$startYear) &&
         dat$startYear == round(dat$startYear)))
        stop("dat$startYear has to be one whole number (a calendar year).", call. = FALSE)

    ## Seasonal catch observations
    if(is.null(dat$catchSeasons)) dat$catchSeasons <- 1

    ## Seasonal effort observations
    if(is.null(dat$effortSeasons)) dat$effortSeasons <- 1

    ## return
    return(dat)
}
