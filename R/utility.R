#' Drop the parts of an MSE result that the analysis does not need
#'
#' @description Removes the per-replicate observation series, random
#'   deviations and reference-level table from a [run_mse()] result. These make
#'   up the great majority of the object but are not read by [est_metrics()],
#'   [est_cons_mets()], [summary()], [get_converged()] or any of the
#'   `plot_iamse_*` functions, so dropping them on load makes a full analysis
#'   fit in memory.
#'
#' @details A result of 50 replicates x 18 harvest control rules over a
#'   96-year projection occupies roughly 770 MB of memory; thinned it is about
#'   45 MB, so ten such chunks go from about 7.7 GB to 1.3 GB. Reference levels
#'   for the metrics come from `dat$ref`, not from the replicates, so nothing
#'   downstream changes.
#'
#'   Thinning cannot be undone: each replicate's observations (`obs`), random
#'   deviations (`errs`) and reference levels (`refs`) are gone, so a thinned
#'   object can no longer be used to re-run or diagnose an individual
#'   replicate. Keep the unthinned result on disk if that may be needed.
#'
#'   The fields kept are the biomass, catch, recruitment and fishing mortality
#'   series (`TSB`, `SSB`, `ESB`, `CW`, `FM`, `rec`), their end-of-year values
#'   (`TSBfinal`, `SSBfinal`, `ESBfinal`), the TACs (`TACs`, `TACprev`), the
#'   advice table (`tacs`) and the terminal numbers and fishing mortality at
#'   age (`lastNAA`, `lastFAA`).
#'
#' @param x An object returned by [run_mse()] or [combine_res_mse()].
#' @param keep Optional character vector of field names to keep instead of the
#'   default set. Names that a replicate does not have are ignored.
#'
#' @return `x` with each replicate reduced to `keep`, class and names retained.
#'
#' @seealso [combine_res_mse()], [run_mse()]
#'
#' @export
thin_res_mse <- function(x, keep = NULL){

    if(is.null(keep))
        keep <- c("TSB", "SSB", "ESB", "CW", "FM", "rec",
                  "TSBfinal", "SSBfinal", "ESBfinal",
                  "TACs", "TACprev", "tacs", "lastNAA", "lastFAA")

    cls <- class(x)
    nms <- names(x)
    x <- lapply(x, function(hcr)
        lapply(hcr, function(rep) rep[intersect(keep, names(rep))]))
    names(x) <- nms
    class(x) <- cls

    return(x)
}


#' Combine MSE results run in separate chunks
#'
#' @description Merges several [run_mse()] result objects that hold different
#'   replicates of the same set of harvest control rules into one object, by
#'   concatenating the replicates of each HCR. Use it when a run is split over
#'   several jobs (e.g. one job per seed on a cluster) and the chunks have to
#'   be analysed together.
#'
#' @details All elements of `x` must contain the same harvest control rules,
#'   in the same order. Replicates are renumbered consecutively, so that the
#'   result looks like a single run with `sum(sapply(x, function(y)
#'   length(y[[1]])))` replicates. Remember to set `set$nrep` to that total
#'   before passing `set` on to [est_metrics()] or the plotting functions.
#'
#' @param x A list of objects returned by [run_mse()].
#'
#' @return A single object of class `"iamse"`, with the replicates of all
#'   chunks pooled per HCR.
#'
#' @seealso [run_mse()], [get_converged()]
#'
#' @export
combine_res_mse <- function(x){

    if(!inherits(x, "list") || length(x) == 0)
        stop("'x' has to be a non-empty list of run_mse() results.")
    x <- x[!vapply(x, is.null, logical(1))]
    if(length(x) == 0) stop("'x' contains no results.")

    nhcr <- length(x[[1]])
    hcrs <- names(x[[1]])
    for(i in seq_along(x)){
        if(length(x[[i]]) != nhcr)
            stop("Chunk ", i, " has ", length(x[[i]]), " HCRs, but the first ",
                 "chunk has ", nhcr, ". All chunks have to hold the same HCRs.")
        if(!is.null(hcrs) && !identical(names(x[[i]]), hcrs))
            stop("The HCRs of chunk ", i, " do not match those of the first ",
                 "chunk (", paste(hcrs, collapse = ", "), ").")
    }

    res <- x[[1]]
    if(length(x) > 1){
        for(i in 2:length(x)){
            for(j in 1:nhcr){
                res[[j]] <- c(res[[j]], x[[i]][[j]])
            }
        }
    }
    for(j in 1:nhcr) names(res[[j]]) <- seq_along(res[[j]])

    names(res) <- hcrs
    class(res) <- c("list", "iamse")

    return(res)
}


#' Converged replicates of an MSE
#'
#' @description `get_converged()` keeps the replicates in which the
#'   assessments of the harvest control rules converged (column `conv` of the
#'   advice table, see [get_tacs()]), so that the rules are compared on the
#'   same replicates.
#'
#' @param mse MSE results, see [run_mse()].
#' @param convyears Projection years (advice rows) in which the assessment
#'   has to have converged; `"all"` (default) all of them, `NA` none (all
#'   replicates are kept).
#' @param convhcrs Rules whose convergence counts, by position or name;
#'   `"all"` (default). A replicate is kept for every rule if it converged
#'   for all `convhcrs`; the rule `"refFmsy"` keeps all replicates. With
#'   `convhcrs = NA`, each rule keeps its own converged replicates (the
#'   reference and empirical rules all of them).
#' @param out `0` (default) returns the results, `1` the number of
#'   replicates kept per rule.
#' @param verbose Logical; print the number of converged replicates.
#'   Default `FALSE`.
#'
#' @return With `out = 0`, `mse` with the replicates kept, named by their
#'   original number, as an object of class `"iamse"`; with `out = 1`, the
#'   number of replicates per rule.
#'
#' @seealso [est_metrics()]
#'
#' @export
get_converged <- function(mse, convyears = "all", convhcrs = "all", out = 0, verbose = FALSE) {

    nhcr <- length(mse)
    hcrs <- names(mse)
    if(is.null(hcrs)) hcrs <- as.character(seq_len(nhcr))
    nrep <- length(mse[[1]])
    nquant <- length(mse[[1]][[1]])
    nysim <- nrow(mse[[1]][[1]]$tacs)
    dims <- dim(mse[[1]][[1]]$CW)
    ny <- dims[1] - nysim
    ns <- dims[2]


    if(!is.na(convyears[1]) && convyears[1] == "all")
        convyears <- 1:nysim
    if(!is.na(convhcrs[1]) && convhcrs[1] == "all")
        convhcrs <- 1:nhcr
    ## HCRs may be given by name
    if(is.character(convhcrs)){
        idx <- match(convhcrs, hcrs)
        if(anyNA(idx))
            stop("Unknown HCR(s) in 'convhcrs': ",
                 paste(convhcrs[is.na(idx)], collapse = ", "),
                 ". Available: ", paste(hcrs, collapse = ", "))
        convhcrs <- idx
    }

    if(is.numeric(convyears[1]) && is.numeric(convhcrs[1])){
        indlist <- vector("list",nhcr)
        for(hcr in 1:nhcr){
            tmp <- do.call(rbind,lapply(mse[[hcr]], function(x) x[["tacs"]]$conv))
            indlist[[hcr]] <- apply(tmp[, convyears, drop = FALSE], 1, all)
        }
        ## across hcrs only
        indlist2 <- do.call(cbind,indlist[convhcrs])
        if(is.null(dim(indlist2))) indlist2 <- matrix(indlist2, ncol = 1)

        ## ## across hcrs and scens
        inds <- which(apply(indlist2,1,all))

        if(verbose)
            writeLines(paste0("Converged reps: ",length(inds), " of ",nrep,
                              " reps = ",round(length(inds)/nrep*100),"%"))
        res <- vector("list",nhcr)
        for(hcr in 1:nhcr){
            if(!isTRUE(hcrs[hcr] == "refFmsy")){
                res[[hcr]] <- mse[[hcr]][inds]
                names(res[[hcr]]) <- inds
            }else{
                res[[hcr]] <- mse[[hcr]]
                names(res[[hcr]]) <- 1:nrep
            }
        }
    }else if(!is.na(convyears[1])){
        res <- vector("list",nhcr)
        for(hcr in 1:nhcr){
            tmpid <- unlist(lapply(strsplit(as.character(mse[[hcr]][[1]]$tacs$id),"-"), "[[", 1))
            if(any(tmpid %in% c("Bref","Bref2"))){
                id <- mse[[hcr]][[1]]$tacs$id[which(tmpid %in% c("Bref","Bref2"))[1]]
            }else{
                if(length(unique(mse[[hcr]][[1]]$tacs$id)) > 1){ ## TODO: find better solution to this
                    id <- unique(mse[[hcr]][[1]]$tacs$id)[which(!unique(mse[[hcr]][[1]]$tacs$id) %in% c("conscat","r23","r12","r35"))]
                }else{
                    id <- unique(mse[[hcr]][[1]]$tacs$id)
                }
            }
            if(length(id) == 0)
                stop("Could not determine the HCR id of element ", hcr,
                     " of 'mse'. Check the 'id' column of its tacs table.")
            if(verbose) print(id)
            id2 <- unlist(strsplit(as.character(id), "-"))[1]
            if(!(id2 %in% c("noF","refFmsy","r11","r12","r23","r35"))){
                tmp <- do.call(rbind,lapply(mse[[hcr]], function(x) x[["tacs"]]$conv))
                inds <- which(apply(tmp[, convyears, drop = FALSE], 1, all))
            }else inds <- 1:nrep
            if(verbose)
                writeLines(paste0("Converged reps: ",length(inds), " of ",nrep,
                                  " reps = ",round(length(inds)/nrep*100),"%"))
            res[[hcr]] <- mse[[hcr]][inds]
            names(res[[hcr]]) <- inds
        }
    }else{
        res <- vector("list",nhcr)
        for(hcr in 1:nhcr){
            res[[hcr]] <- mse[[hcr]]
            names(res[[hcr]]) <- 1:nrep
        }
    }


    ## Keep the object usable downstream: without the names and the class,
    ## summary() does not dispatch to summary.iamse() and the plot_iamse_*
    ## functions cannot select HCRs by name.
    names(res) <- hcrs
    class(res) <- c("list", "iamse")

    ## return
    if(out == 0){
        return(res)
    }else if(out == 1){
        return(sapply(res, length))
    }

}


#' Log-scale standard deviation of a log-normal distribution
#'
#' @description The standard deviation on the log scale,
#'   \eqn{\sqrt{\log(1 + sd^2/\mu^2)}}, of a log-normal distribution with
#'   mean `mu` and standard deviation `sd` on the natural scale.
#'
#' @param mu Mean on the natural scale.
#' @param sd Standard deviation on the natural scale.
#'
#' @return The standard deviation on the log scale.
#'
#' @seealso [mu_conv()]
#'
#' @examples
#' sdl <- sd_conv(1, 0.3)
#' mul <- mu_conv(1, 0.3)
#' c(mean = exp(mul + sdl^2 / 2), sd = sqrt((exp(sdl^2) - 1) * exp(2 * mul + sdl^2)))
#'
#' @export
sd_conv <- function(mu, sd) (log(1 + ((sd^2)/(mu^2))))^0.5


#' Log-scale mean of a log-normal distribution
#'
#' @description The mean on the log scale,
#'   \eqn{\log(\mu) - \log(1 + sd^2/\mu^2)/2}, of a log-normal distribution
#'   with mean `mu` and standard deviation `sd` on the natural scale.
#'
#' @param mu Mean on the natural scale.
#' @param sd Standard deviation on the natural scale.
#'
#' @return The mean on the log scale.
#'
#' @seealso [sd_conv()]
#'
#' @export
mu_conv <- function(mu, sd) log(mu) - 0.5 * log(1 + ((sd^2)/(mu^2)))


#' Generate (auto-correlated) log-normal noise
#'
#' @description `gen_noise()` draws multiplicative log-normal noise, either
#'   a time series with first-order auto-correlation or, with `mv = TRUE`, a
#'   vector per age (or length class) with a correlation that decreases with
#'   the distance between ages. It generates every noise of the simulations,
#'   see `set$noise` in [check_set()].
#'
#' @param n Number of values (time steps, or rows with `mv = TRUE`).
#' @param sd Standard deviation on the log scale; with `mv = TRUE` also one
#'   per age (or age-season group, length class).
#' @param rho Auto-correlation; between time steps, or with `mv = TRUE`
#'   between neighbouring ages (\eqn{\rho^{|i - j|}}). Default `0`.
#' @param bias.cor Bias correction: `0` (default) none, the median of the
#'   noise is 1; `1` the log-scale mean is \eqn{-sd^2/2}, so that the mean
#'   is 1; `2` the noise is drawn with [mu_conv()] and [sd_conv()], with mean 1
#'   and standard deviation `sd` on the natural scale. With `mv = TRUE` only
#'   `0` and `1`.
#' @param mv Logical; multivariate noise over ages or lengths. Default
#'   `FALSE`.
#' @param dat Data list, see [check_dat()]; needed with `mv = TRUE` for the
#'   number of ages (`amax + 1`), age-season groups (`asmax`) or length
#'   classes. Default `NULL`.
#' @param by.asmax Logical; with `mv = TRUE`, one value per age-season
#'   group instead of per age. Default `FALSE`.
#' @param by.length Logical; with `mv = TRUE`, one value per length class.
#'   Default `FALSE`.
#' @param hist Noise of the previous time step (natural scale) that the
#'   auto-correlated series continues from; `NULL` (default) starts the
#'   series in its stationary distribution.
#' @param cor With `mv = TRUE`, the correlation matrix between the columns
#'   instead of \eqn{\rho^{|i - j|}}, e.g. 1 between the ages of a plus
#'   group, so that they get the same deviate. Default `NULL`.
#'
#' @details With `rho > 0`, the log noise is an AR(1) process around the
#'   log-scale mean (`bias.cor`) with stationary standard deviation `sd`
#'   (`sd_conv(1, sd)` with `bias.cor = 2`), so the bias correction holds for
#'   autocorrelated noise as well.
#'
#' @return A vector of `n` values on the natural scale, or with `mv = TRUE`
#'   a matrix with `n` rows and one column per age, age-season group or
#'   length class.
#'
#' @examples
#' set.seed(1)
#' e <- gen_noise(1000, sd = 0.3, rho = 0.5, bias.cor = 1)
#' mean(e)
#'
#' @importFrom MASS mvrnorm
#' @importFrom stats rnorm rlnorm
#' @importFrom utils tail
#'
#' @export
gen_noise <- function(n,
                      sd,
                      rho = 0,
                      bias.cor = 0,
                      mv = FALSE,
                      dat = NULL,
                      by.asmax = FALSE,
                      by.length = FALSE,
                      hist = NULL,
                      cor = NULL) {

    if(mv){
        ## multivariate noise
        stopifnot(!is.null(dat))
        if(by.length){
            stopifnot(!is.null(dat$plba))
            amax <- dim(dat$plba)[2]
        }else{
            if(by.asmax){
                amax <- dat$asmax
            }else{
                amax <- dat$amax + 1
            }
        }
      if(!(length(sd) %in% c(1, amax)))
          stop("sd has ", length(sd), " values; with mv = TRUE it needs one or one per column (", amax, ").")
      ## no noise: all ones, after the draws MASS::mvrnorm() would make, so
      ## that the random stream (and every later draw) stays the same
      if(all(sd == 0)){
          stats::rnorm(amax * n)
          return(matrix(1, n, amax))
      }
      ## covariance matrix (sd per column: rho^|i-j| sd_i sd_j)
      sd <- rep(sd, length.out = amax)
      if(is.null(cor)){
          cor <- rho^abs(outer(seq_len(amax), seq_len(amax), "-"))
      }else if(!is.matrix(cor) || any(dim(cor) != amax))
          stop("cor has to be a ", amax, " x ", amax, " correlation matrix.")
      Sigma <- cor * outer(sd, sd)

      ## mean vector for lognormal bias correction
      mu <- rep(0, amax)
      if (bias.cor == 1) {
        mu <- -0.5 * diag(Sigma)
      } else if (bias.cor != 0) {
        stop("bias.cor has to be 0 or 1 for multivariate noise (N, CmvA, CmvL, ImvA, ImvL in set$noise$time and set$noise$rep).")
      }

      ## draw MVN
      res <- MASS::mvrnorm(n = n, mu = mu, Sigma = Sigma)

      ## mvrnorm returns a vector when n = 1 -> coerce to 1 x amax matrix
      if (n == 1L) res <- matrix(res, nrow = 1L)

      ## exponentiate to get multivariate lognormal noise
      res <- exp(res)

    }else{
        ## log-scale mean and standard deviation of the noise
        if(bias.cor == 0){
            mu <- 0; sdl <- sd
        }else if(bias.cor == 1){
            mu <- -sd^2/2; sdl <- sd
        }else if(bias.cor == 2){
            mu <- mu_conv(1, sd); sdl <- sd_conv(1, sd)
        }else stop("bias.cor has to be 0, 1, or 2. Please check the different set$noise* settings.")

        if(rho > 0){
            ## AR(1) on the deviations from the log-scale mean, with the
            ## stationary standard deviation sdl; the mean is added once. (The
            ## recursion used to run on draws that already included the mean,
            ## which lowered the mean of the noise below 1 for rho > 0, and
            ## the series started at exactly 1.)
            z <- rnorm(n, 0, sdl)
            res <- numeric(n)
            if(!is.null(hist) && length(hist) > 0 && is.finite(log(hist[length(hist)]))){
                res[1] <- rho * (log(hist[length(hist)]) - mu) + sqrt(1 - rho^2) * z[1]
            }else{
                ## no previous value: the stationary distribution
                res[1] <- z[1]
            }
            if(n > 1){
                for(i in 2:n) res[i] <- rho * res[i-1] + sqrt(1 - rho^2) * z[i]
            }
            res <- exp(mu + res)
        }else{
            res <- if(bias.cor == 2) rlnorm(n, mu, sdl) else exp(rnorm(n, mu, sdl))
        }
    }
    return(res)
}


#' The noise of one survey or catch season
#'
#' @description `set$noise$time$ImvA` and `set$noise$rep$ImvA` (noise of
#'   the survey indices at age) and `set$noise$time$CmvA` (noise of the
#'   catch at age) are a vector `c(sd, rho, bias.cor)`, or a
#'   `list(sd, rho, bias.cor, cor)` with one `sd` per age (0 to `amax`) or a
#'   matrix of them (years x ages: row `y` for year `y`, the last row for
#'   later years) and optionally `cor`, the correlation between the ages
#'   (see [gen_noise()]); or a list with one such element per survey
#'   (`ImvA`) or per season of the catch at age per season (`CmvA`, only
#'   over time and with `dat$catchSeasons == dat$ns`).
#'
#' @param v the noise setting
#' @param i the survey or season
#' @param what the noise, for the error message
#'
#' @return A list with `sd` (one value, one per age or a matrix), `rho`,
#'   `bias.cor` and `cor` (`NULL`: \eqn{\rho^{|i - j|}}).
#'
#' @keywords internal
noise_spec <- function(v, i = 1, what = "ImvA"){
    if(is_noise_list(v)){
        if(length(v) < i)
            stop("The noise ", what, " has ", length(v), " elements; it needs one per ",
                 if(what == "CmvA") "season." else "survey.")
        v <- v[[i]]
    }
    if(is.list(v))
        return(list(sd = v$sd, rho = if(is.null(v$rho)) 0 else v$rho,
                    bias.cor = if(is.null(v$bias.cor)) 0 else v$bias.cor,
                    cor = v$cor))
    list(sd = v[1], rho = v[2], bias.cor = v[3], cor = NULL)
}

#' Is a noise setting a list with one element per survey or season?
#' @param v a noise setting, see [noise_spec()]
#' @return logical
#' @keywords internal
is_noise_list <- function(v) is.list(v) && is.null(v$sd)

#' Multivariate noise at age from a noise specification
#'
#' @description Draws [gen_noise()] with `mv = TRUE` (one column per age)
#'   for the years `yrs` from a specification of [noise_spec()]: with a
#'   matrix `sd`, row by row with the `sd` of each year (all at once if they
#'   are the same, so that the random stream is that of a vector `sd`).
#'
#' @param n number of rows
#' @param sp specification, see [noise_spec()]
#' @param dat data list
#' @param yrs absolute years of the rows (for a matrix `sd`)
#' @param hist noise of the previous year
#'
#' @return matrix with `n` rows
#'
#' @keywords internal
mv_noise <- function(n, sp, dat, yrs = seq_len(n), hist = NULL){
    sd <- sp$sd
    if(is.matrix(sd)){
        rows <- sd[pmin(yrs, nrow(sd)), , drop = FALSE]
        if(nrow(unique(rows)) > 1)
            return(do.call(rbind, lapply(seq_len(n), function(j)
                matrix(gen_noise(1, rows[j, ], sp$rho, bias.cor = sp$bias.cor,
                                 mv = TRUE, dat = dat, cor = sp$cor), nrow = 1))))
        sd <- rows[1, ]
    }
    gen_noise(n, sd, sp$rho, bias.cor = sp$bias.cor, mv = TRUE, dat = dat,
              by.asmax = FALSE, hist = hist, cor = sp$cor)
}

#' Is a noise setting non-zero?
#' @param v a noise setting, see [noise_spec()]
#' @return logical
#' @keywords internal
noise_active <- function(v){
    if(is_noise_list(v)) return(any(vapply(v, noise_active, logical(1))))
    any(noise_spec(v)$sd != 0)
}

#' Switch a noise setting off
#' @param v a noise setting, see [noise_spec()]
#' @return the setting with all standard deviations 0
#' @keywords internal
noise_off <- function(v){
    if(is_noise_list(v)) return(lapply(v, noise_off))
    if(is.list(v)){ v$sd <- 0 * v$sd; return(v) }
    if(is.numeric(v) && length(v) >= 1) v[1] <- 0
    v
}


#' Noise of one replicate or time step
#'
#' @description `get_errs()` returns the noise of all processes and
#'   observations for the time steps `x`: the values of `set$errs` if given
#'   (to reproduce or condition a simulation), otherwise new noise drawn with
#'   [gen_noise()] from `set$noise`. With `hist`, auto-correlated noise
#'   continues from the last value of `hist$errs`, and the new values are
#'   appended to it.
#'
#' @param dat Data list, see [check_dat()].
#' @param set Settings list, see [check_set()].
#' @param x Indices of the years (`set$errs$time`) or replicate
#'   (`set$errs$rep`) to return.
#' @param hist The state of the stock with the noise so far (`hist$errs`),
#'   see [init_pop()]. Default `NULL`.
#' @param rep Logical; noise between replicates (`set$noise$rep`,
#'   `set$errs$rep`) instead of over time. Default `FALSE`.
#'
#' @return A list with one element per process (`eF`, `eR`, `eM`, `eH`,
#'   `eR0`, `eAlpha`, `eBeta`, `eMat`, `eSel`, `eW`, `eImp`, `eC`, `eE`), a
#'   list with one element per survey (`eI`), and the multivariate noise of
#'   the observations at age and length (`eCmvA`, `eCmvL`, `eImvA`,
#'   `eImvL`). Over time and with noise on the numbers at age
#'   (`set$noise$time$N`) also `eN`, a matrix years x ages (0 to `amax`)
#'   that multiplies the numbers at the start of each year.
#'
#'
#' @importFrom utils tail
#'
#' @export
get_errs <- function(dat, set, x, hist = NULL, rep = FALSE) {

    n <- length(x)
  nsurv <- length(dat$surveyTimes)

    if(!is.null(hist) && "errs" %in% names(hist)){
        if(rep){
            hist.errs <- hist$errs$rep
        }else{
            hist.errs <- hist$errs$time
        }
    }else{
        hist.errs <- list(eF = NULL,
                          eR = NULL,
                          eM = NULL,
                          eH = NULL,
                          eR0 = NULL,
                          eAlpha = NULL,
                          eBeta = NULL,
                          eMat = NULL,
                          eSel = NULL,
                          eW = NULL,
                          eImp = NULL,
                          eC = NULL)
        hist.errs$eI <- vector("list", nsurv)
        hist.errs$eCmvA <- NULL
        hist.errs$eCmvL <- NULL
        hist.errs$eImvA <- vector("list", nsurv)
        hist.errs$eImvL <- vector("list", nsurv)
        hist.errs$eE <- NULL
    }

    if(rep){
        errs.in <- set$errs$rep
        noise <- set$noise$rep
    }else{
        errs.in <- set$errs$time
        noise <- set$noise$time
    }
    eF <- errs.in$eF[x]
    eR <- errs.in$eR[x]
    eM <- errs.in$eM[x]
    eH <- errs.in$eH[x]
    eR0 <- errs.in$eR0[x]
    eAlpha <- errs.in$eAlpha[x]
    eBeta <- errs.in$eBeta[x]
    eMat <- errs.in$eMat[x]
    eSel <- errs.in$eSel[x]
    eW <- errs.in$eW[x]
    eImp <- errs.in$eImp[x]
    eC <- errs.in$eC[x]
    eI <- list()
    for(i in 1:nsurv){
        eI[[i]] <- errs.in$eI[[i]][x]
    }
    if(is.null(errs.in$eCmvA)){
        eCmvA <- NULL
    }else{
        if(inherits(errs.in$eCmvA, "matrix")){
            eCmvA <- try(errs.in$eCmvA[x,], silent = TRUE)
            if(inherits(eCmvA, "try-error")) eCmvA <- NA
        }else{
            eCmvA <- t(as.matrix(errs.in$eCmvA))
        }
    }
    if(is.null(errs.in$eCmvL)){
        eCmvL <- NULL
    }else{
        if(inherits(errs.in$eCmvL, "matrix")){
            eCmvL <- try(errs.in$eCmvL[x,], silent = TRUE)
            if(inherits(eCmvL, "try-error")) eCmvL <- NA
        }else{
            eCmvL <- t(as.matrix(errs.in$eCmvL))
        }
    }
    if(is.null(errs.in$eImvA)){
        eImvA <- NULL
    }else{
        eImvA <- list()
        for(i in 1:nsurv){
            if(inherits(errs.in$eImvA[[i]], "matrix")){
                eImvA[[i]] <- try(errs.in$eImvA[[i]][x,], silent = TRUE)
                if(inherits(eImvA[[i]], "try-error")) eImvA[[i]] <- NA
            }else{
                eImvA[[i]] <- t(as.matrix(errs.in$eImvA[[i]]))
            }
        }
    }
    if(is.null(errs.in$eImvL)){
        eImvL <- NULL
    }else{
        eImvL <- list()
        for(i in 1:nsurv){
            if(inherits(errs.in$eImvL[[i]], "matrix")){
                eImvL[[i]] <- try(errs.in$eImvL[[i]][x,], silent = TRUE)
                if(inherits(eImvL[[i]], "try-error")) eImvL[[i]] <- NA
            }else{
                eImvL[[i]] <- t(as.matrix(errs.in$eImvL[[i]]))
            }
        }
    }
    eE <- errs.in$eE[x]
    ## seeds of the samples of the compositions (set$sampling); drawn last and
    ## only with sampling, so that the other noise does not change
    eS <- errs.in[["eS"]][x]

    if(is.null(eF) || all(is.na(eF))) eF <- gen_noise(n, noise$F[1], noise$F[2],
                                                      bias.cor = noise$F[3],
                                                      hist = tail(hist.errs$eF,1))
    if(is.null(eR) || all(is.na(eR))) eR <- gen_noise(n, noise$R[1], noise$R[2],
                                                      bias.cor = noise$R[3],
                                                      hist = tail(hist.errs$eR,1))
    if(is.null(eM) || all(is.na(eM))) eM <- gen_noise(n, noise$M[1], noise$M[2],
                                                      bias.cor = noise$M[3],
                                                      hist = tail(hist.errs$eM,1))
    if(is.null(eH) || all(is.na(eH))) eH <- gen_noise(n, noise$H[1], noise$H[2],
                                                      bias.cor = noise$H[3],
                                                      hist = tail(hist.errs$eH,1))
    if(is.null(eR0) || all(is.na(eR0))) eR0 <- gen_noise(n, noise$R0[1], noise$R0[2],
                                                         bias.cor = noise$R0[3],
                                                         hist = tail(hist.errs$eR0,1))
    if(is.null(eAlpha) || all(is.na(eAlpha))) eAlpha <- gen_noise(n, noise$Alpha[1], noise$Alpha[2],
                                                                  bias.cor = noise$Alpha[3],
                                                                  hist = tail(hist.errs$eAlpha,1))
    if(is.null(eBeta) || all(is.na(eBeta))) eBeta <- gen_noise(n, noise$Beta[1], noise$Beta[2],
                                                               bias.cor = noise$Beta[3],
                                                               hist = tail(hist.errs$eBeta,1))
    if(is.null(eMat) || all(is.na(eMat))) eMat <- gen_noise(n, noise$Mat[1], noise$Mat[2],
                                                            bias.cor = noise$Mat[3],
                                                            hist = tail(hist.errs$eMat,1))
    if(is.null(eSel) || all(is.na(eSel))) eSel <- gen_noise(n, noise$Sel[1], noise$Sel[2],
                                                            bias.cor = noise$Sel[3],
                                                          , hist = tail(hist.errs$eSel,1))
    if(is.null(eW) || all(is.na(eW))) eW <- gen_noise(n, noise$W[1], noise$W[2],
                                                      bias.cor = noise$W[3],
                                                      hist = tail(hist.errs$eW,1))
    if(is.null(eImp) || all(is.na(eImp))) eImp <- gen_noise(n, noise$Imp[1], noise$Imp[2],
                                                            bias.cor = noise$Imp[3],
                                                            hist = tail(hist.errs$eImp,1))
    if(is.null(eC) || all(is.na(eC))) eC <- gen_noise(n, noise$C[1], noise$C[2],
                                                      bias.cor = noise$C[3],
                                                      hist = tail(hist.errs$eC,1))
    if(is.null(eI) || length(eI) == 0 || all(is.na(eI))){
        eI <- list()
        for(i in 1:nsurv){
            eI[[i]] <- gen_noise(n, noise$I[1], noise$I[2],
                                 bias.cor = noise$I[3],
                                 hist = tail(hist.errs$eI[[i]],1))
        }
    }
    ## absolute years of the rows (for an sd per year, see noise_spec())
    yrs <- if(is.null(hist.errs$eCmvA)) x else nrow(hist.errs$eCmvA) + seq_len(n)
    if(rep) yrs <- rep(1, n)
    if(is.null(eCmvA) || all(is.na(eCmvA))){
        ## one element per season: for the catch at age per season
        ## (caas_errs()); the annual noise is then not used (the annual
        ## catch at age is the sum of the seasons) and drawn with the first
        if(is_noise_list(noise$CmvA)){
            if(rep)
                stop("set$noise$rep$CmvA cannot have one element per season.")
            if(!(dat$ns > 1 && isTRUE(dat$catchSeasons == dat$ns)))
                stop("set$noise$time$CmvA has one element per season, but the catches are not observed per season (dat$catchSeasons == dat$ns).")
        }
        eCmvA <- mv_noise(n, noise_spec(noise$CmvA, 1, "CmvA"), dat, yrs,
                          hist = tail(hist.errs$eCmvA,1))
    }
    if((is.null(eCmvL) || all(is.na(eCmvL))) &&
       !is.null(dat$plba))
        eCmvL <- gen_noise(n, noise$CmvL[1], noise$CmvL[2],
                           bias.cor = noise$CmvL[3],
                           mv = TRUE, dat = dat,
                           by.length = TRUE,
                           hist = tail(hist.errs$eCmvL,1))
    if(is.null(eImvA) || all(is.na(eImvA))){
        eImvA <- list()
        for(i in 1:nsurv){
            eImvA[[i]] <- mv_noise(n, noise_spec(noise$ImvA, i), dat, yrs,
                                   hist = tail(hist.errs$eImvA[[i]],1))
        }
    }

    if(is.null(eImvL) || all(is.na(eImvL)) &&
       !is.null(dat$plba)){
        eImvL <- list()
        for(i in 1:nsurv){
            eImvL[[i]] <- gen_noise(n, noise$ImvL[1], noise$ImvL[2],
                                    bias.cor = noise$ImvL[3],
                                    mv = TRUE, dat = dat,
                                    by.asmax = TRUE,
                                    hist = tail(hist.errs$eImvL[[i]],1))
        }
    }
    if(is.null(eE) || all(is.na(eE))) eE <- gen_noise(n, noise$E[1], noise$E[2],
                                                      bias.cor = noise$E[3],
                                                      hist = tail(hist.errs$eE,1))
    if(!rep && use_sampling(set) && (is.null(eS) || all(is.na(eS))))
        eS <- sample.int(2147483646L, n, replace = TRUE)
    if(rep || !use_sampling(set)) eS <- NULL
    ## process noise on the numbers at age: drawn after everything else and
    ## only if there is any, so that the other runs keep their random stream
    eN <- if(rep) NULL else n_errs(dat, set, x, yrs, hist.errs)


    if(!is.null(hist) && "errs" %in% names(hist) && !rep){
        errs <- list(eF = c(hist.errs$eF, eF),
                     eR = c(hist.errs$eR, eR),
                     eM = c(hist.errs$eM, eM),
                     eH = c(hist.errs$eH, eH),
                     eR0 = c(hist.errs$eR0,eR0),
                     eAlpha = c(hist.errs$eAlpha, eAlpha),
                     eBeta = c(hist.errs$eBeta, eBeta),
                     eMat = c(hist.errs$eMat, eMat),
                     eSel = c(hist.errs$eSel, eSel),
                     eW = c(hist.errs$eW, eW),
                     eImp = c(hist.errs$eImp, eImp),
                     eC = c(hist.errs$eC, eC))
        errs$eI <- list()
        for(i in 1:nsurv){
            errs$eI[[i]] = c(hist.errs$eI[[i]], eI[[i]])
        }
        errs$eCmvA <- rbind(hist.errs$eCmvA, eCmvA)
        errs$eCmvL <- rbind(hist.errs$eCmvL, eCmvL)
        errs$eImvA <- list()
        for(i in 1:nsurv){
            errs$eImvA[[i]] = rbind(hist.errs$eImvA[[i]], eImvA[[i]])
        }
        errs$eImvL <- list()
        for(i in 1:nsurv){
            errs$eImvL[[i]] = rbind(hist.errs$eImvL[[i]], eImvL[[i]])
        }
        errs$eE <- c(hist.errs$eE, eE)
        errs[["eS"]] <- c(hist.errs[["eS"]], eS)
        errs$eN <- eN
    }else{
        errs <- list(eF = eF,
                     eR = eR,
                     eM = eM,
                     eH = eH,
                     eAlpha = eAlpha,
                     eBeta = eBeta,
                     eR0 = eR0,
                     eMat = eMat,
                     eSel = eSel,
                     eW = eW,
                     eImp = eImp,
                     eC = eC,
                     eI = eI,
                     eCmvA = eCmvA,
                     eCmvL = eCmvL,
                     eImvA = eImvA,
                     eImvL = eImvL,
                     eE = eE)
        errs[["eS"]] <- eS
        errs$eN <- eN
    }

    return(errs)
}


#' Process noise on the numbers at age
#'
#' @description `n_errs()` returns `errs$time$eN`, the noise of
#'   `set$noise$time$N` on the numbers at age at the start of each year
#'   (the process error on survival of SAM), see [check_set()]: the rows `x`
#'   of `set$errs$time$eN` if given, otherwise new noise (`mv_noise()`),
#'   appended to that of the history.
#'
#' @param dat stock data list
#' @param set settings list
#' @param x years (rows) of the noise
#' @param yrs absolute years of `x`
#' @param past noise over time of the history (`hist$errs$time`)
#'
#' @return `NULL` without noise on the numbers, or a matrix years x ages. If
#'   only the history or only the new years have noise, the others are 1.
#'
#' @keywords internal
n_errs <- function(dat, set, x, yrs = x, past = NULL){
    n <- length(x)
    na <- dat$amax + 1
    given <- set$errs$time$eN
    e <- NULL
    if(is.matrix(given) && all(x <= nrow(given)))
        e <- given[x, , drop = FALSE]
    if((is.null(e) || all(is.na(e))) && noise_active(set$noise$time$N))
        e <- mv_noise(n, noise_spec(set$noise$time$N, what = "N"), dat, yrs)
    if(is.null(e) && is.null(past$eN)) return(NULL)
    if(is.null(e)) e <- matrix(1, n, na)
    npast <- length(past$eF)
    if(npast == 0) return(e)
    rbind(if(is.null(past$eN)) matrix(1, npast, na) else past$eN, e)
}


#' Noise of the seasonal catch at age
#'
#' @description `caas_errs()` returns the noise over time of the catch at
#'   age per season (`obs$obsCAS`), `errs$time$eCmvAS`: a list with one
#'   matrix (years x ages) per season, each drawn like `eCmvA`
#'   (`set$noise$time$CmvA`, or its element for the season, see
#'   [noise_spec()]), independently between the seasons. Only with
#'   catches observed per season (`dat$catchSeasons == dat$ns`, `ns > 1`);
#'   otherwise `NULL`.
#'
#' @details It is drawn after all other noise of [get_errs()] (by
#'   [init_pop()], [advance_pop()] and `draw_proj_errs()`), so that the
#'   random stream of runs without seasonal catches does not change. Given
#'   noise (`set$errs$time$eCmvAS`, rows by `x`) is used instead.
#'
#' @param dat stock data list
#' @param set settings list
#' @param x years (rows) of the noise
#' @param hist the state so far; its `errs$time$eCmvAS` is extended
#'
#' @return `NULL` or a list of `dat$ns` matrices.
#'
#' @keywords internal
caas_errs <- function(dat, set, x, hist = NULL){
    ns <- dat$ns
    if(!(ns > 1 && isTRUE(dat$catchSeasons == ns))) return(NULL)
    noise <- set$noise$time$CmvA
    given <- set$errs$time$eCmvAS
    past <- hist$errs$time$eCmvAS
    lapply(seq_len(ns), function(s){
        e <- NULL
        if(!is.null(given) && length(given) >= s && is.matrix(given[[s]]) &&
           all(x <= nrow(given[[s]])))
            e <- given[[s]][x, , drop = FALSE]
        if(is.null(e) || all(is.na(e))){
            yrs <- if(is.null(past)) x else nrow(past[[s]]) + seq_along(x)
            e <- mv_noise(length(x), noise_spec(noise, s, "CmvA"), dat, yrs,
                          hist = if(is.null(past)) NULL else utils::tail(past[[s]], 1))
            e <- matrix(e, nrow = length(x))
        }
        if(is.null(past)) e else rbind(past[[s]], e)
    })
}


#' Estimate depletion under alternative fishing mortalities
#'
#' `est_depletion()` evaluates the depletion level (typically biomass relative
#' to unfished biomass, \eqn{B/B_0}, or a related quantity) for a range of
#' fishing mortalities. The function simulates the IAMSE operating model over
#' a grid of fishing mortality values between `fmin` and `fmax`, using
#' `nrep` stochastic replicates, and summarises the resulting depletion
#' distribution according to the chosen `method`.
#'
#' With `do.opt = TRUE`, the scaling of the historical F at which the summary
#' of the depletion equals the target `dat$depl` is found with [uniroot()] on
#' the log scale of F, between `fmin` and `fmax` (a warning if the target
#' lies outside). The noise of the replicates is drawn once, so all
#' evaluations see the same noise.
#'
#' @param dat Data object as returned by [check_dat()], containing life-history
#'   and stock information for the operating model.
#' @param set Optional settings list as returned by [check_set()]. If `NULL`
#'   (default), internal defaults are used where possible. When supplied,
#'   `set` controls aspects such as the number of years, projection horizon,
#'   and noise structure.
#' @param fmin Numeric value giving the minimum fishing mortality (or
#'   F-multiplier) considered in the depletion calculation. Default is `0.0001`.
#' @param fmax Numeric value giving the maximum fishing mortality considered in
#'   the depletion calculation. Default is `100`.
#' @param nrep Integer specifying the number of stochastic replicates used for
#'   each fishing mortality level. Larger values give more stable depletion
#'   estimates at the cost of increased computation time. Default is `100`.
#' @param verbose Logical; if `TRUE`, print progress messages and basic
#'   diagnostics during the calculation. Default is `TRUE`.
#' @param method Character string indicating how the depletion distribution is
#'   summarised across replicates. The default `"percentile"` typically uses
#'   quantiles of the simulated depletion distribution. Other methods may be
#'   available depending on the internal implementation.
#' @param B0K Logical; if `TRUE`, treat the carrying capacity \eqn{K} as
#'   equivalent to unfished biomass \eqn{B_0} when computing depletion. If
#'   `FALSE` (default), \eqn{B_0} is used explicitly if available.
#' @param tol Tolerance of [uniroot()] on the log scale of F. Default is
#'   `0.0001`.
#' @param do.opt Logical; if `TRUE` (default), perform optimisation to identify
#'   fishing mortality values corresponding to target depletion levels. If
#'   `FALSE`, the function only evaluates depletion over the grid defined by
#'   `fmin` and `fmax` without attempting to optimise.
#' @param ncores Number of cores for the replicates ([parallel::mclapply()],
#'   serial on Windows). Default is `1`. The results do not depend on it.
#'
#' @return `dat` with the historical fishing mortality `dat$FM` rescaled
#'   so that the stock reaches the target depletion.
#'
#' @export
est_depletion <- function(dat, set=NULL, fmin = 0.0001,
                          fmax = 100, nrep = 100, verbose = TRUE,
                          method = "percentile", B0K = FALSE,
                          tol = 0.0001, do.opt = TRUE, ncores = 1) {

    if(!any(names(dat) == "ref")) stop("Reference points are missing in dat. Use est_ref_levels() to estimate reference points.")

    if(is.null(set)){
        set <- check_set()
        nrep <- 1
    }
    refs <- dat$ref
    ny <- dat$ny
    ns <- dat$ns

    depl <- dat$depl
    depl.quant <- dat$depl.quant
    depl.prob <- dat$depl.prob

    if(B0K){
        outopt <- 6
        blim <- dat$ref$Blim[ny]
    }else{
        if(depl.quant %in% c("Bmsy","Blim")){
            outopt <- 2
            blim <- dat$ref$Blim[ny]
        }else if(depl.quant %in% c("SSBmsy","SSBlim")){
            outopt <- 3
            blim <- dat$ref$SSBlim[ny]
        }else stop("depl.quant not implemented. Please use Bmsy, Blim,SSBmsy or SSBlim. Or implement others.")
    }

    ## errors
    errs <- list()
    errs$time <- errs$rep <- vector("list", nrep)
    for(i in 1:nrep){
        errs$time[[i]] <- get_errs(dat, set, 1:ny)
        errs$rep[[i]] <- get_errs(dat, set, 1, rep = TRUE)
    }

    frel <- dat$FM/max(dat$FM)

    ## the depletion of every replicate for the scaling log(fabs) of F; the
    ## noise is drawn above, so the function is deterministic and the
    ## replicates can run in parallel
    deplf <- function(logfabs){
        datx <- dat
        datx$FM <- frel * exp(logfabs) / dat$ns
        unlist(parallel::mclapply(seq_len(nrep), function(x){
            setx <- set
            setx$errs <- list(time = errs$time[[x]], rep = errs$rep[[x]])
            init_pop(datx, setx, out.opt = outopt)
        }, mc.cores = mc_cores(ncores)))
    }
    summ <- function(dreal){
        if(method == "mean"){
            mean(dreal)
        }else if(method == "median"){
            stats::quantile(dreal, probs = 0.5)
        }else if(method == "percentile"){
            stats::quantile(dreal, probs = depl.prob)
        }
    }

    if(do.opt){
        ## depletion decreases with F: the root of its summary minus the
        ## target, on the log scale of F (fewer evaluations than minimising
        ## the squared difference); outside [fmin, fmax], the nearer bound
        fn <- function(logfabs) as.numeric(summ(deplf(logfabs))) - depl
        lo <- log(fmin); up <- log(fmax)
        flo <- fn(lo); fup <- fn(up)
        if(flo <= 0){
            logfabs <- lo
            warning("The target depletion is not reached even at fmin = ", fmin, ".")
        }else if(fup >= 0){
            logfabs <- up
            warning("The target depletion is not reached even at fmax = ", fmax, ".")
        }else{
            logfabs <- stats::uniroot(fn, c(lo, up), f.lower = flo, f.upper = fup,
                                      tol = tol)$root
        }
        fabs <- exp(logfabs)
    }else{
        fabs <- max(apply(dat$FM,1,sum))
    }
    fvals <- frel * fabs / ns
    tmp <- deplf(log(fabs))
    dreal <- round(summ(tmp), 5)
    risk <- round(mean(tmp * dat$ref[[depl.quant]][ny] < blim) * 100,1)
    fmsyfac <- round(fabs / dat$ref$Fmsy[ny],2)

    if(verbose){
        print(paste0("Target depletion level as ",100 * depl.prob, "% quantile of ", depl, " ", depl.quant,
                     " -- Realised depletion level at ", dreal, " ", depl.quant,
                     " with absolute F equal to ",round(fabs,3)," (",fmsyfac," * Fmsy). This corresponds to a risk of ",
                     risk,"% (P(B[last] < B[lim])."))
    }

    dat$FM <- fvals

    return(dat)
}


#' Estimate production curves
#'
#' `est_productivity()` relates the equilibrium biomass of the operating
#' model to its surplus production: for `nf` fishing mortalities between 0
#' and `fmax`, the stock is simulated for `set$refYears` years, and the means
#' of biomass (TSB, SSB, ESB), catch (CW) and surplus production (SP) over
#' the last `set$refYearsMSY` years are recorded. Biomass and surplus production trace the production curve,
#' whose maximum is MSY. \eqn{B_{lim}} is estimated as the biomass at half of
#' MSY on the left limb (ICES WKBUT 2013, Cadrin 1999).
#'
#' With `stochastic = TRUE` (default) and noise in `set$noise`, the curve is
#' computed for `set$refN` replicates and summarised by the median and the
#' quantiles `prob`; without noise or with `stochastic = FALSE`, a single
#' deterministic replicate is used. If natural mortality, its age pattern or
#' selectivity vary over the years, one curve is estimated for each
#' distinct combination ([tv_combos()]), as in [est_ref_levels()].
#'
#' @param dat Data object as returned by [check_dat()].
#' @param set Settings list as returned by [check_set()]; default
#'   `check_set()`.
#' @param stochastic Logical; stochastic (default) or deterministic curves.
#' @param fmax Largest annual fishing mortality. Default is `10`.
#' @param nf Number of fishing mortalities between 0 and `fmax`. Default is
#'   `100`.
#' @param prob Lower and upper quantile of the replicates. Default is
#'   `c(0.1, 0.9)`.
#' @param ncores Number of cores for the replicates ([parallel::mclapply()],
#'   serial on Windows). Default is `1`.
#' @param plot Logical; plot the curves with [plot_iamse_prod()]. Default is
#'   `TRUE`.
#' @param ny,tsSplit Not used, kept for compatibility.
#'
#' @return An object of class `"iamse.prod"`, a list with, for each
#'   combination of time-varying processes, data frames over the fishing
#'   mortalities (columns `f`, `TSB`, `SSB`, `ESB`, `CW`, `SP`): `meds`
#'   (medians), `means`, `lo`, `up` (quantiles `prob`); `blims` (\eqn{B_{lim}}
#'   of each replicate) and `blim` (their median); `year` (the combination of
#'   each historical year); `stochastic`, `nrep` and `prob`.
#'
#' @seealso [plot_iamse_prod()], [est_ref_levels()]
#' @examples
#' \donttest{
#' data(stocklist)
#' dat <- check_dat(stocklist$cod, verbose = FALSE)
#' pr <- est_productivity(dat, nf = 30, plot = FALSE)
#' pr$blim
#' }
#' @importFrom parallel mclapply
#' @export
est_productivity <- function(dat, set = NULL, stochastic = TRUE,
                             fmax = 10, nf = 100, prob = c(0.1, 0.9),
                             ncores = 1, plot = TRUE,
                             ny = NULL, tsSplit = NULL) {

    if(is.null(set)) set <- check_set()
    if(!stochastic || !has_noise(set)){
        set <- zero_noise(set)
        set$refN <- 1
    }
    nrep <- set$refN
    nyref <- set$refYears
    nyl <- ref_years_msy(set)

    ## own errors over set$refYears; set$errs (historical period) do not apply
    set$errs <- NULL
    errs <- list()
    errs$time <- errs$rep <- vector("list", nrep)
    for(i in 1:nrep){
        errs$time[[i]] <- get_errs(dat, set, 1:nyref)
        errs$rep[[i]] <- get_errs(dat, set, 1, rep = TRUE)
    }

    conds <- ref_conditions(dat, timevarying = TRUE)
    fms <- seq(0, fmax, length.out = nf)
    vars <- c("TSB", "SSB", "ESB", "CW", "SP")
    summ <- function(arr, fun) {
        out <- data.frame(f = fms, apply(arr, c(1, 2), fun))
        names(out) <- c("f", vars)
        out
    }
    meds <- means <- lo <- up <- blims <- vector("list", length(conds$dat))
    for(i in seq_along(conds$dat)){
        datx <- conds$dat[[i]]
        ## replicates x F x variables
        res <- parallel::mclapply(as.list(1:nrep), function(x){
            setx <- set
            setx$errs <- list(time = errs$time[[x]], rep = errs$rep[[x]])
            t(vapply(fms, function(f){
                pop <- sim_pop(log(max(f, 1e-30)), datx, setx, out = 0)
                ## long-term means, as for the reference points
                c(mean(tail(pop$TSB, nyl)), mean(tail(pop$SSB, nyl)),
                  mean(tail(pop$ESB, nyl)), mean(tail(pop$CW, nyl)),
                  mean(tail(pop$SP, nyl)))
            }, numeric(5)))
        }, mc.cores = mc_cores(ncores))
        arr <- simplify2array(res)    ## F x variables x replicates
        meds[[i]] <- summ(arr, stats::median)
        means[[i]] <- summ(arr, mean)
        lo[[i]] <- summ(arr, function(x) stats::quantile(x, min(prob), na.rm = TRUE))
        up[[i]] <- summ(arr, function(x) stats::quantile(x, max(prob), na.rm = TRUE))
        ## Blim: total biomass at half of MSY on the left limb of the curve
        blims[[i]] <- vapply(seq_len(nrep), function(j){
            sp <- arr[, 5, j]; b <- arr[, 1, j]
            msy <- max(sp, na.rm = TRUE)
            left <- which(b <= b[which.max(sp)])
            b[left[which.min(abs(sp[left] - msy / 2))]]
        }, numeric(1))
    }

    res <- structure(list(meds = meds, means = means, lo = lo, up = up,
                          blims = blims,
                          blim = vapply(blims, stats::median, numeric(1)),
                          year = conds$year, yoff = year_off(dat),
                          stochastic = nrep > 1,
                          nrep = nrep, prob = prob,
                          ests = meds),
                     class = "iamse.prod")
    if(plot) plot_iamse_prod(res)
    res
}


#' Patterns of historical fishing mortality
#'
#' @description `f_pat()` returns a stylised history of the annual fishing
#'   mortality: 20 years without fishing, 10 years of increasing fishing up
#'   to `fmax`, and then a flat, decreasing or increasing pattern.
#'
#' @param fmax Maximum fishing mortality of the developing fishery.
#' @param fscen Scenario: `1` (default) flat at `fmax` for 20 years, `2` flat
#'   for 10 years and then decreasing to `0.6 * fmax` over 10 years, `3`
#'   flat for 10 years and then increasing to `1.4 * fmax`.
#'
#' @return A vector of 50 annual fishing mortalities.
#'
#' @examples
#' plot(f_pat(0.5, 2), type = "l", xlab = "Year", ylab = "F")
#'
#' @export
f_pat <- function(fmax, fscen = 1) {
    fscen <- as.character(fscen)
    switch(fscen,
           "1" = {  ## flat
               fs <- c(rep(0,20),                               ## no fishing - burn-in
                       seq(0, fmax, length.out = 10),           ## increasing effort
                       rep(fmax, 20))                           ## flat
           },
           "2" = {  ## decreasing
               fs <- c(rep(0,20),                               ## no fishing - burn-in
                       seq(0, fmax, length.out = 10),           ## increasing effort
                       rep(fmax, 10),                           ## flat
                       seq(fmax, 0.6 * fmax, length.out = 10))  ## decreasing effort
           },
           "3" = {  ## increasing
               fs <- c(rep(0,20),                               ## no fishing - burn-in
                       seq(0, fmax, length.out = 10),           ## increasing effort
                       rep(fmax, 10),                           ## flat
                       seq(fmax, 1.4 * fmax, length.out = 10))  ## increasing effort
           })
    return(fs)
}


#' Baranov catch equation
#'
#' @description The catch in numbers, \eqn{C = F/Z \, N (1 - e^{-Z})}
#'   with \eqn{Z = F + M}, of a time step with constant mortality.
#'
#' @param F Fishing mortality (per age or age-season group).
#' @param M Natural mortality of the same time step.
#' @param N Numbers at the start of the time step.
#'
#' @return The catch in numbers, the same length as the inputs.
#'
#' @examples
#' baranov(F = 0.2, M = 0.3, N = 1000)
#'
#' @export
baranov <- function(F, M, N){
    Z <- F + M
    return(F/Z * N * (1 - exp(-Z)))
}


## The seasonal pattern of F in the projection (dat$Fseason): one value per
## calendar season, mean 1; all 1 if not given (also for old data lists)
fseason_of <- function(dat){
    ns <- dat$ns
    fs <- dat$Fseason
    if(is.null(fs)) return(rep(1, ns))
    if(!is.numeric(fs) || length(fs) != ns || any(!is.finite(fs)) ||
       any(fs < 0) || sum(fs) <= 0)
        stop("dat$Fseason has to be ", ns, " non-negative numbers (one per ",
             "season), not all zero.", call. = FALSE)
    fs / mean(fs)
}

#' Predict catch over a TAC period
#'
#' `pred_catch()` computes the predicted catch over a TAC period, given fishing
#' mortality, numbers at age, natural mortality, selectivity, and other
#' biological and stock–recruitment parameters. If a target TAC is supplied,
#' the function can also return the difference between the predicted catch and
#' the specified TAC.
#'
#' This is an internal helper used by higher-level IAMSE functions when
#' searching for fishing mortality levels that match a given TAC or when
#' projecting catches under a given management rule.
#'
#' @param logFM Array, matrix, or vector of log fishing mortality values
#'   (e.g. by age and season) for the TAC period.
#' @param NAA Numbers-at-age at the start of the TAC period (typically a
#'   vector or matrix indexed by age and possibly season).
#' @param MAA Natural mortality-at-age (and, if applicable, season) used in
#'   the projection.
#' @param sel Selectivity-at-age (and possibly season) applied to fishing
#'   mortality when computing catch.
#' @param weight Stock weight per age-season group, for the spawning and
#'   total biomass (and the catch if `weightF` is not given).
#' @param weightF Catch weight per age-season group, the mean weight of the
#'   caught fish (see [check_dat()]), to convert numbers caught into catch
#'   biomass. Default: `weight`.
#' @param seasons Integer vector with the season indices included in the TAC
#'   period (e.g. quarters or months within a year).
#' @param ns Integer giving the total number of seasons per year.
#' @param y Integer index of the current year in the projection.
#' @param h2 Steepness (or related transformed parameter) of the
#'   stock–recruitment relationship, used when updating recruitment.
#' @param asmax Integer giving the maximum spawning age (or related age limit)
#'   used when computing spawning biomass and recruitment.
#' @param mat Maturity-at-age (and possibly season), used to calculate
#'   spawning biomass.
#' @param pzbm Additional parameter controlling the timing or proportion of
#'   biomass contributing to spawning (exact role depends on the internal
#'   implementation).
#' @param spawning Indicator (e.g. logical or integer vector) identifying the
#'   spawning season(s) within the year.
#' @param R0 Unfished recruitment level used in the stock–recruitment
#'   relationship.
#' @param SR Character string or code specifying the type of
#'   stock–recruitment function (e.g. Beverton–Holt, Ricker), as used in the
#'   operating model.
#' @param bp Additional parameter (or vector of parameters) for the
#'   stock–recruitment relationship (e.g. breakpoints or shape parameters).
#' @param recBeta Parameter (or vector) controlling the slope or shape of the
#'   recruitment function.
#' @param recGamma Parameter (or vector) controlling the curvature or shape of
#'   the recruitment function.
#' @param eR Stochastic recruitment deviation(s) applied to the expected
#'   recruitment (e.g. lognormal errors).
#' @param indage0 Integer index specifying the recruitment age (age at which
#'   new recruits enter the age structure).
#' @param TAC Optional numeric value giving the target total allowable catch
#'   for the TAC period. If `NULL` (default), only the predicted catch is
#'   returned. If non-`NULL`, the function can return the difference between
#'   predicted catch and `TAC`, depending on `out`.
#' @param what `"catch"` (default) or `"TSB"`, the total biomass at the end
#'   of the period (for escapement rules).
#' @param fseason Relative F of each age-season group (`dat$Fseason` of
#'   the group's calendar season, `fseason_of(dat)[dat$as2c]`), multiplied
#'   with `exp(logFM)`; `1` (default): equal F.
#' @param recAlpha Parameter of the stock-recruitment function `"bevholt2"`,
#'   see [rec_func()]. Default `0`.
#' @param out Integer flag controlling the type of output returned. The
#'   precise meaning depends on the internal implementation but typically
#'   distinguishes between returning the predicted catch, the difference
#'   between catch and `TAC`, or possibly additional diagnostics.
#'
#' @return A numeric value or vector containing the predicted catch over the
#'   TAC period, or the difference between predicted and target catch if
#'   `TAC` is supplied and `out` is set accordingly. The exact structure of
#'   the return value depends on the internal implementation. This function is
#'   intended for internal use within IAMSE.
#'
#' @keywords internal
#'
pred_catch <- function(logFM,
                      NAA, MAA,
                      sel, weight, weightF = weight,
                      seasons, ns, y, h2, asmax, mat, pzbm, spawning,
                      R0, SR, bp, recBeta, recGamma, eR,
                      indage0,
                      TAC = NULL,
                      out = 0, what = "catch", fseason = 1,
                      recAlpha = 0) {
    Ctmp <- 0
    NAAtmp <- NAA

    for(i in seq_along(seasons)){
        s <- seasons[i]
        ## relative F of the age-season groups (dat$Fseason of their
        ## calendar season)
        FAA <- exp(logFM) * fseason * sel
        Ztmp <- FAA + MAA
        ## recruitment: in the first season of the period the recruits are
        ## already in NAA; later spawning seasons, including season 1 of the
        ## next year when the period wraps, add recruits
        if(spawning[s] > 0 && i > 1){
            ## Survivors from previous season/year
            SSB0 <- get_ssb0(MAA, mat, weight,
                             fecun=1, asmax, ns, spawning,
                             R0, indage0, s, pzbm = pzbm)
            SSBtmp <- sum(NAAtmp * weight * mat * exp(-pzbm * Ztmp))
            rec <- rec_func(h = h2, SSBPR0 = SSB0/R0, SSB = SSBtmp,
                           R0 = R0, method = SR, bp = bp,
                           beta = recBeta, gamma = recGamma, alpha = recAlpha)
            rec[rec<0] <- 1e-10
            NAAtmp <- rec_naas(NAAtmp, rec * spawning[s] * eR, asmax, indage0)
        }
        Ctmp <- Ctmp + sum(baranov(FAA, MAA, NAAtmp) * weightF)
        ## Aging
        NAAtmp <- age_naas(NAAtmp * exp(-Ztmp), asmax, indage0)
    }

    ## total biomass at the end of the period (escapement)
    res <- if(what == "TSB") sum(NAAtmp * weight) else Ctmp
    if(out == 0){
        return(res)
    }else{
        if(what == "TSB") return((TAC - res)^2 / max(TAC, 1e-10)^2)
        return((TAC - res)^2)
    }
}


#' Solve for fishing mortality corresponding to a target TAC
#'
#' `get_f()` finds the fishing mortality (FM) that produces a given total
#' allowable catch (TAC) over a TAC period, accounting for seasonal structure,
#' natural mortality, selectivity, and recruitment. Internally, it repeatedly
#' calls the catch-prediction logic (e.g. [pred_catch()]) and uses a numerical
#' root-finding or optimisation routine to match predicted catch to the target
#' `TAC`.
#'
#' This function is typically called internally by higher-level IAMSE functions
#' when implementing HCRs that are specified in terms of TAC (rather than
#' directly in terms of fishing mortality).
#'
#' @param TAC Numeric value giving the target total allowable catch for the TAC
#'   period (e.g. over the seasons specified in `seasons`).
#' @param NAA Numbers-at-age at the start of the TAC period (typically a vector
#'   or matrix indexed by age and possibly season).
#' @param MAA Natural mortality-at-age (and, if applicable, season) used in the
#'   projection.
#' @param sel Selectivity-at-age (and possibly season) applied to fishing
#'   mortality when computing catch.
#' @param weight Stock weight per age-season group, for the spawning and
#'   total biomass (and the catch if `weightF` is not given).
#' @param weightF Catch weight per age-season group, the mean weight of the
#'   caught fish (see [check_dat()]), to convert numbers caught into catch
#'   biomass. Default: `weight`.
#' @param seasons Integer vector with the season indices included in the TAC
#'   period (e.g. quarters or months within a year).
#' @param ns Integer giving the total number of seasons per year.
#' @param y Integer index of the current year in the projection.
#' @param h Steepness (or related parameter) of the stock–recruitment
#'   relationship, used when updating recruitment along the projection.
#' @param asmax Integer giving the maximum spawning age (or related age limit)
#'   used when computing spawning biomass and recruitment.
#' @param mat Maturity-at-age (and possibly season), used to calculate
#'   spawning biomass.
#' @param pzbm Additional parameter controlling the timing or proportion of
#'   biomass contributing to spawning (exact role depends on the internal
#'   implementation).
#' @param spawning Indicator (e.g. logical or integer vector) identifying the
#'   spawning season(s) within the year.
#' @param R0 Unfished recruitment level used in the stock–recruitment
#'   relationship.
#' @param SR Character string or code specifying the type of
#'   stock–recruitment function (e.g. Beverton–Holt, Ricker), as used in the
#'   operating model.
#' @param bp Additional parameter (or vector of parameters) for the
#'   stock–recruitment relationship (e.g. breakpoints or shape parameters).
#' @param recBeta Parameter (or vector) controlling the slope or shape of the
#'   recruitment function.
#' @param recGamma Parameter (or vector) controlling the curvature or shape of
#'   the recruitment function.
#' @param eR Stochastic recruitment deviation(s) applied to the expected
#'   recruitment (e.g. lognormal errors).
#' @param indage0 Integer index specifying the recruitment age (age at which
#'   new recruits enter the age structure).
#' @param what `"catch"` (default): `TAC` is the catch to take; `"TSB"`:
#'   `TAC` is the total biomass to leave at the end of the period
#'   (escapement), and the result is 0 if the stock ends below it unfished.
#' @param lastFM Numeric value giving the starting (or typical) fishing
#'   mortality used as an initial guess in the numerical search. Default is
#'   `0.01`.
#' @param upper Numeric value giving the upper bound (on the log scale) for
#'   the search over fishing mortality. Default is `log(100)`, corresponding
#'   to a relatively high maximum F.
#' @param fseason Relative F of each age-season group (`dat$Fseason` of
#'   the group's calendar season, see [pred_catch()]): the result is the F
#'   of a season with relative F 1. Default `1` (equal F).
#' @param recAlpha Parameter of the stock-recruitment function `"bevholt2"`,
#'   see [rec_func()]. Default `0`.
#'
#' @details
#' The function typically:
#' \enumerate{
#'   \item Defines an objective function measuring the difference between the
#'         predicted catch (for a given FM) and the target `TAC`.
#'   \item Searches over FM (on a log scale) between a lower bound and
#'         `upper`, using `lastFM` as an initial value.
#'   \item Returns the FM that minimises this difference (or sets the root to
#'         zero), within numerical tolerance.
#' }
#' The exact optimisation method depends on the internal implementation (e.g.
#' use of [stats::optimize()] or [stats::uniroot()]).
#'
#' @return A numeric value giving the fishing mortality (or F-multiplier) that
#'   produces a predicted catch matching `TAC` as closely as possible under
#'   the given biological and seasonal assumptions.
#'
#' @export
get_f <- function(TAC,
                  NAA, MAA,
                  sel, weight, weightF = weight,
                  seasons, ns, y, h, asmax, mat,
                  pzbm, spawning,
                  R0, SR, bp, recBeta,
                  recGamma, eR,
                  indage0,
                  lastFM = 0.01, upper = log(100), what = "catch",
                  fseason = 1, recAlpha = 0){

    if(what == "TSB"){
        ## escapement: no fishing if the stock ends below the target anyway
        b0 <- pred_catch(-30, NAA = NAA, MAA = MAA, sel = sel, weight = weight,
                        weightF = weightF, seasons = seasons, ns = ns, y = y, h2 = h,
                        asmax = asmax, mat = mat, pzbm = pzbm,
                        spawning = spawning, R0 = R0, SR = SR, bp = bp,
                        recBeta = recBeta, recGamma = recGamma, eR = eR,
                        indage0 = indage0, out = 0, what = "TSB",
                        fseason = fseason, recAlpha = recAlpha)
        if(!is.finite(TAC) || b0 <= TAC) return(0)
    }
    opt <- nlminb(start = log(lastFM), objective = pred_catch,
                  NAA = NAA, MAA = MAA,
                  sel = sel, weight = weight, weightF = weightF,
                  seasons = seasons, ns = ns, y = y,
                  h2 = h, asmax = asmax, mat = mat,
                  pzbm = pzbm, spawning = spawning,
                  R0 = R0, SR = SR, bp = bp, recBeta = recBeta,
                  recGamma = recGamma, eR = eR,
                  indage0 = indage0,
                  TAC = TAC,
                  out = 1, what = what, fseason = fseason,
                  recAlpha = recAlpha,
                  lower = -10, upper = upper,
                  control = list(rel.tol = 1e-3))

    return(exp(opt$par))
}


#' Selectivity at age from selectivity at length
#'
#' @description `get_sel()` computes a logistic selectivity at length from
#'   the lengths at 50% and 95% selectivity and converts it to
#'   selectivity per age-season group with the probability of length at age.
#'
#' @param L50 length at 50% selectivity
#' @param L95 length at 95% selectivity
#' @param mids midlengths
#' @param plba probability of being in mids given age
#'
#' @return A list with one vector of selectivity per age-season group for
#'   each element of `L50`, `L95`.
#'
#' @keywords internal
get_sel <- function(L50, L95, mids, plba) {
    n <- max(c(length(L50),length(L95)))
    sel <- vector("list", n)
    for(i in 1:n){
        selL <- (1 /(1 + exp(-log(19)*(mids - L50[i])/(L95[i] - L50[i]))))
        selA <- apply(t(plba) * selL, 2, sum)
        sel[[i]] <- selA
    }
    return(sel)
}


#' Maturity at age from maturity at length
#'
#' @description `get_mat()` computes a logistic maturity at length from the
#'   lengths at 50% and 95% maturity and converts it to maturity per
#'   age-season group with the probability of length at age.
#'
#' @param Lm50 length at 50% maturity
#' @param Lm95 length at 95% maturity
#' @param mids midlengths
#' @param plba probability of being in mids given age
#'
#' @return A vector of maturity per age-season group.
#'
#' @keywords internal
get_mat <- function(Lm50, Lm95, mids, plba) {
    ## maturity at length
    matL <- (1 /(1 + exp(-log(19)*(mids - Lm50)/(Lm95 - Lm50))))
    ## maturity at age
    matA <- apply(t(plba) * matL, 2, sum)
    return(matA)
}


#' Maximum natural mortality from Gislason's equation
#'
#' @description `get_m()` returns the maximum over the length classes of the
#'   natural mortality at length of Gislason et al. (2010),
#'   \eqn{\log M = a - b \log L + c \log L_\infty + \log K}, with the
#'   lengths below 10 cm set to 10 cm.
#'
#' @param Linf Linf of vBGF (cm)
#' @param K K of vBGF
#' @param mids midlengths (cm)
#' @param a,b,c Coefficients of the equation. Defaults: 0.55, 1.61, 1.44
#'   (Gislason et al. 2010).
#'
#' @return The maximum natural mortality, one value per element of `a`,
#'   `b`, `c`.
#'
#' @keywords internal
#'
get_m <- function(Linf, K, mids, a = 0.55, b = 1.61, c = 1.44) {
    n <- max(c(length(a),length(b),length(c)))
    maxM <- rep(NA, n)
    for(i in 1:n){
        selL <- exp(a[i] - b[i] * log(mids) + c[i] * log(Linf) + log(K))
        selL[mids < 10] <- exp(a[i] - b[i] * log(10) + c[i] * log(Linf) + log(K))
        selL <- round(selL, 3)
        maxM[i] <- max(selL)
    }
    return(maxM)
}


#' Natural mortality at age from Gislason's equation
#'
#' @description `get_msel()` computes the natural mortality at length of
#'   Gislason et al. (2010),
#'   \eqn{\log M = a - b \log L + c \log L_\infty + \log K}, and converts
#'   it to natural mortality per age-season group with the probability of
#'   length at age. [check_dat()] uses it unscaled and scales it to an adult
#'   mean of 1 itself.
#'
#' @param Linf Linf of vBGF
#' @param K K of vBGF
#' @param mids midlengths
#' @param plba probability of being in mids given age
#' @param a,b,c Coefficients of the equation. Defaults: 0.55, 1.61, 1.44
#'   (Gislason et al. 2010).
#' @param scale Logical; scale to a maximum of 1. Default `TRUE`.
#' @param lunit Unit of `Linf` and `mids`, `"cm"` (default) or `"mm"`; the
#'   equation uses cm.
#' @param useBelow10 Logical; use the equation also for lengths below 10 cm
#'   instead of the mortality at 10 cm. Default `FALSE`.
#'
#' @return A list with one vector per age-season group for each element of
#'   `a`, `b`, `c`.
#'
#' @keywords internal
#'
get_msel <- function(Linf, K, mids, plba, a = 0.55, b = 1.61, c = 1.44,
                    scale = TRUE, lunit = "cm", useBelow10 = FALSE) {
    if(lunit == "mm"){
        mids <- mids / 10
        Linf <- Linf / 10
    }else if(lunit != "cm"){
        stop("Can only work with lunit 'mm' or 'cm'!")
    }
    n <- max(c(length(a),length(b),length(c)))
    sel <- vector("list", n)
    ## Linf may be one value per row of plba (growth-type groups); it enters
    ## as a factor Linf^c of the group
    for(i in 1:n){
        selL <- exp(a[i] - b[i] * log(mids) + log(K))
        if(!useBelow10) {
            selL[mids < 10] <- exp(a[i] - b[i] * log(10) + log(K))
        }

        selA <- apply(t(plba) * selL, 2, sum) * Linf^c[i]
        if(scale){
            maxM <- max(selA)
        }else{
            maxM <- 1
        }
        sel[[i]] <- selA/maxM
    }
    return(sel)
}


#' Calculate spawning stock biomass at F = 0 (SSB0)
#'
#' `get_ssb0()` computes spawning stock biomass under zero fishing mortality
#' (often referred to as SSB0), based on natural mortality, maturity, weight,
#' and fecundity-at-age, accounting for seasonal structure and the timing of
#' spawning. Optionally, a non-zero fishing mortality (`FM`) can be supplied to
#' obtain spawning biomass under that F instead.
#'
#' @param M Natural mortality-at-age (and, if applicable, season), typically
#'   given as a vector or matrix of instantaneous natural mortality rates.
#' @param mat Maturity ogive, giving the proportion mature at each age (and
#'   season, if relevant).
#' @param weight Mean weight-at-age (and possibly season), used to convert
#'   numbers of mature fish into spawning biomass.
#' @param fecun Fecundity-at-age (and possibly season). Defaults to `1`, in
#'   which case fecundity is assumed to be proportional to weight and maturity
#'   only.
#' @param asmax Integer giving the maximum age class (or the number of age
#'   classes) used in the calculation.
#' @param ns Integer giving the number of seasons per year.
#' @param spawning Indicator (e.g. logical or integer vector of length `ns`)
#'   identifying the spawning season(s) within the year.
#' @param R0 Unfished recruitment level used to scale the numbers-at-age under
#'   F = 0. Depending on the implementation, this may be used to convert
#'   per-recruit quantities into absolute biomass.
#' @param indage0 Integer index specifying the recruitment age (age at which
#'   new recruits enter the age structure).
#' @param season Integer or vector specifying the season(s) for which SSB is
#'   evaluated; typically aligned with `spawning` and the seasonal structure.
#' @param FM Optional fishing mortality-at-age (and season). If `NULL`
#'   (default), fishing mortality is set to zero and SSB0 is computed. If
#'   non-`NULL`, the function returns spawning biomass under the combined
#'   mortality `M + FM`.
#' @param pzbm Proportion of the total mortality before spawning
#'   (`dat$pzbm`): the spawning biomass is discounted by
#'   \eqn{e^{-p_{zbm} Z}}, as in the operating model. Default `0`.
#'
#' @return A numeric value giving spawning stock biomass under F = 0 (SSB0),
#'   or under the supplied `FM` if not `NULL`. The exact scaling (per recruit
#'   vs. absolute biomass) depends on how `R0` is used internally.
#'
#' @export
get_ssb0 <- function (M, mat, weight, fecun = 1,
                      asmax, ns, spawning,
                      R0, indage0, season, FM=NULL, pzbm = 0) {

    if(is.null(FM)){
        FM <- 0
    }
    ZAA <-  M + FM

    NAAS <- init_dist_r(M, FM=FM, ns, asmax, indage0, spawning, R0)

    ## SSB0 season dependent: the season loop of the operating model from
    ## season 1 to the start of `season`, including the recruits of the
    ## earlier spawning seasons of the year (without them an unfished stock
    ## with several spawning seasons settled slightly above R0)
    for(k in seq_len(season - 1)){
        NAAS <- rec_naas(NAAS, R0 * spawning[k], asmax, indage0)
        NAAS <- age_naas(NAAS * exp(-ZAA), asmax, indage0)
    }

    ## SSB0: discounted by the mortality before spawning, like every
    ## spawning output (otherwise an unfished stock with pzbm > 0 recruits
    ## below R0)
    SBB0 <- sum(NAAS * mat * weight * fecun * exp(-pzbm * ZAA))

    return(SBB0)
}


## the implemented stock-recruitment functions (dat$SR)
sr_funs <- c("bevholt", "bevholt2", "ricker", "average", "hockey-stick",
             "bent-hyperbola")

#' Stock-recruitment function
#'
#' @description `rec_func()` computes the recruitment produced by a spawning
#'   output under one of several stock-recruitment functions.
#'
#' @param h Steepness (`"bevholt"`).
#' @param SSBPR0 Unfished spawning output per recruit (`"bevholt"`).
#' @param SSB Spawning output (spawning biomass times fecundity).
#' @param R0 Unfished recruitment (`"bevholt"`, `"average"`,
#'   `"hockey-stick"`). Default `1e6`.
#' @param method Stock-recruitment function:
#'   \describe{
#'     \item{`"bevholt"`}{(default) Beverton-Holt parameterised by steepness,
#'       \eqn{R = S / (\alpha + \beta S)} with
#'       \eqn{\alpha = SSBPR_0 (1 - h)/(4h)},
#'       \eqn{\beta = (5h - 1)/(4 h R_0)}.}
#'     \item{`"bevholt2"`}{Beverton-Holt with given `alpha`, `beta`.}
#'     \item{`"ricker"`}{\eqn{R = bp \, S e^{-\beta S}}.}
#'     \item{`"average"`}{constant recruitment `R0`.}
#'     \item{`"hockey-stick"`}{`R0` above the breakpoint `bp`, linear to 0
#'       below.}
#'     \item{`"bent-hyperbola"`}{Watts-Bacon bent hyperbola with breakpoint
#'       `bp`, slope `beta` and curvature `gamma`.}
#'   }
#' @param bp Breakpoint (`"hockey-stick"`, `"bent-hyperbola"`) or
#'   productivity (`"ricker"`). Default `0`.
#' @param beta Density dependence (`"ricker"`, `"bevholt2"`) or slope
#'   (`"bent-hyperbola"`). Default `0`.
#' @param gamma Curvature near the breakpoint of the bent hyperbola; as
#'   `gamma` goes to 0 it becomes a hockey stick. Default `0`.
#' @param alpha Parameter of `"bevholt2"`. Default `0`.
#'
#' @return The recruitment, the same length as `SSB`.
#'
#' @examples
#' ssb <- seq(0, 2e6, length.out = 5)
#' rec_func(h = 0.74, SSBPR0 = 2, SSB = ssb, R0 = 1e6)
#'
#' @export
rec_func <- function(h, SSBPR0, SSB,  R0 = 1e6, method = "bevholt", bp = 0,
                    beta = 0, gamma = 0, alpha = 0) {

    if(method == "bevholt"){
        alpha <- SSBPR0 * (1-h)/(4*h)
        beta <- (5*h-1) / (4*h*R0)
        rec <- SSB / (alpha + beta * SSB)
    }else if(method == "ricker"){
        rec <- bp * SSB * exp(-beta * SSB)
    }else if(method == "average"){
        rec <- rep(R0, length(SSB))
    }else if(method == "hockey-stick"){
        ## comparisons throw on RTMB's advector (condition_on_*()): there
        ## min(SSB, bp) = (SSB + bp - |SSB - bp|) / 2
        rec <- if(inherits(SSB, "advector"))
                   (SSB + bp - abs(SSB - bp)) / 2 * R0/bp
               else ifelse(SSB > bp, R0, SSB * R0/bp)
    }else if(method == "bent-hyperbola"){  ## Watts-Bacon bent hyperbola
        rec <- beta * (SSB + sqrt(bp^2 + (gamma^2)/4) - sqrt((SSB-bp)^2 + (gamma^2)/4))
    }else if(method == "bevholt2"){
        rec <- SSB / (alpha + beta * SSB)
    }else stop("Stock-recruitment function '", method, "' not known. Use any of: ",
               paste(sr_funs, collapse = ", "), ".")

    return (rec)
}


#' Equilibrium age-season distribution of a population
#'
#' @description Equilibrium numbers per age-season group of a population
#'   receiving a constant recruitment of `R0 * spawning[s]` in every season
#'   `s` and experiencing the mortality `M + FM`.
#'
#' @details The distribution is returned for the reference point in the year
#'   used throughout the operating model: the **start of season 1**,
#'   equivalently the state after the ageing at the end of the last season,
#'   with the recruitment group emptied (recruits are added by the caller).
#'   That is why a cohort recruited in season `s` is found in the age-season
#'   groups `seq(indage0 + ns - s + 1, asmax, ns)`.
#'
#'   The plus group `asmax` needs two corrections that the younger groups do
#'   not. Individuals stay in it and lose `exp(-ZAA[asmax])` per season, so
#'   each season's contribution is discounted by the number of seasons it has
#'   already spent there, `d(s) = (s* - s) mod ns`, where `s*` is the season
#'   whose age-season groups land on `asmax`. Summing over all past years then
#'   gives a geometric series with the plus group's annual survival,
#'   `exp(-ns * ZAA[asmax])` — the operating model applies `ZAA[asmax]`, and
#'   only that, to the plus group in every season (see [init_pop()]).
#'
#'   Must stay identical to the C++ `init_dist()` in `src/simpop.cpp` and to
#'   `init_dist_ad()`; `dev/conditioning_checks.R` asserts all three against a
#'   long iteration of the operating model's own season loop.
#'
#' @param M natural mortality per age-season group
#' @param FM fishing mortality per age-season group
#' @param ns number of seasons
#' @param asmax number of age-season groups
#' @param indage0 index of the recruitment age-season group
#' @param spawning spawning proportion per season
#' @param R0 unfished recruitment
#'
#' @return Numeric vector of length `asmax`.
#'
#' @export
init_dist_r <- function(M, FM=NULL, ns, asmax, indage0, spawning, R0=1){

    if(is.null(FM)){
        FM <- 0
    }
    ## growth-type groups: each group with 1 / ngtg of the recruits
    ng <- length(M) %/% asmax
    if(ng > 1){
        FM <- rep_len(FM, length(M))
        return(unlist(lapply(seq_len(ng), function(g){
            i <- (g - 1) * asmax + seq_len(asmax)
            init_dist_r(M[i], FM[i], ns, asmax, indage0, spawning, R0 / ng)
        })))
    }

    NAA2 <- NAA <- matrix(0, asmax, ns)
    NAA[indage0,] <- R0 * spawning
    ZAA <- M + FM

    ## each season
    for(as in (indage0+1):asmax)
        NAA[as,] <- NAA[as-1,] * exp(-ZAA[as-1])
    ## only keep age groups present relative to end of year (last season)
    sstar <- NA
    for(s in 1:ns){
        indi <- seq(ns+2-s+indage0-1,asmax,ns)
        NAA2[indi,s] <- NAA[indi,s]
        ## season whose age-season groups land on the plus group
        if(asmax %in% indi) sstar <- s
    }
    ## plus group: each season's contribution is discounted by the number of
    ## seasons it has already spent in the plus group at the start of season 1,
    ## then accumulated over all past years at the plus group's annual
    ## survival exp(-ns * ZAA[asmax])
    d <- (sstar - (1:ns)) %% ns
    NAA2[asmax,] <- NAA[asmax,] * exp(-d * ZAA[asmax]) /
        (1 - exp(-ns * ZAA[asmax]))
    ## combine seasons
    NAAS <- rowSums(NAA2)
    ## remove recruits
    NAAS[indage0] <- 0

    return(NAAS)
}


check_par <- function(x, n){
    ## one value per year: shorter vectors are extended with their last value,
    ## longer ones (values for projection years, see add_future()) cut to n
    if(length(x) == 0 || length(x) == n) return(x)
    if(length(x) > n) return(x[seq_len(n)])
    c(x, rep(x[length(x)], n - length(x)))
}


##' Intrinsic growth rate and generation time
##'
##' @description `get_leslie_r()` estimates the intrinsic rate of
##'     population increase \eqn{r} and the generation time of the stock,
##'     with the natural mortality of the last historical year. Useful e.g.
##'     as priors of a surplus production model.
##'
##' @param dat Data list, see [check_dat()].
##'
##' @details \eqn{r} is the growth rate of the unfished stock at a low
##'     spawning output, where recruitment is the slope \eqn{\alpha} of the
##'     stock-recruitment function at the origin times the spawning output
##'     (for the Beverton-Holt function \eqn{\alpha = 4h / ((1 - h)
##'     SSBPR_0)}). It solves the Euler-Lotka equation
##'     \deqn{1 = \alpha \sum_a e^{-r a} l_a f_a}
##'     over the age-season groups, with \eqn{l_a} the unfished survival of
##'     a recruit to the age \eqn{a} of the group at the start of the year
##'     and \eqn{f_a} its spawning output (weight, spawning maturity,
##'     fecundity, discounted by `pzbm`), the same per-recruit quantities as
##'     in [get_ssb0()]; the plus group sums over all ages it holds. This is
##'     the dominant eigenvalue of an annual Leslie matrix with a plus group,
##'     \eqn{\lambda = e^r}. At \eqn{r = 0} the equation is \eqn{\alpha
##'     SSBPR_0 = 1}: a Beverton-Holt stock with steepness 0.2 does not grow.
##'
##'     The generation time is the mean age of the spawners of the unfished
##'     stock (weighted by spawning output). Adapted from the package
##'     SPMpriors of Henning Winker.
##'
##'     A stock-recruitment function without a finite slope at the origin
##'     (`"average"`) has no intrinsic growth rate: `r` is `NA`.
##'
##' @return A list with `r`, the intrinsic growth rate (per year), and `gt`,
##'     the generation time (years).
##'
##' @examples
##' dat <- check_dat(stocklist$cod, verbose = FALSE)
##' get_leslie_r(dat)
##'
##' @export
get_leslie_r <- function(dat){

    ns <- dat$ns
    asmax <- dat$asmax
    MAA <- dat$M[nrow(dat$M), as2c_of(dat)] * dat$Msel[[1]]
    pzbm <- if(is.null(dat$pzbm)) 0 else dat$pzbm

    ## unfished numbers per recruit at the start of the year, and the
    ## spawning output of an individual (as in get_ssb0())
    nper <- init_dist_r(MAA, FM = 0, ns, asmax, dat$indage0, dat$spawning, 1)
    spo <- dat$weight * spawn_mat(dat) * fecun_of(dat) * exp(-pzbm * MAA)
    if(is.matrix(spo)) spo <- spo[, ncol(spo)]
    ssbpr0 <- sum(nper * spo)

    ## age of the groups at spawning (time since birth); with growth-type
    ## groups the vectors are stacked over the groups
    ng <- n_gtg(MAA, asmax)
    age <- rep((seq_len(asmax) - 1 + pzbm) / ns, ng)
    ## the plus group (of each growth-type group): individuals of all ages
    ## >= age[asmax], surviving exp(-ns * MAA[asmax]) per year
    plusi <- seq_len(ng) * asmax
    pplus <- exp(-ns * MAA[plusi])

    ## recruits per spawning output at low stock size (at the scale of the
    ## stock: breakpoints are absolute)
    R0 <- dat$R0[length(dat$R0)]
    S <- 1e-10 * ssbpr0 * R0
    alpha <- rec_func(dat$h[length(dat$h)], ssbpr0, S, R0, dat$SR, dat$bp,
                      dat$recBeta, dat$recGamma, dat$recAlpha) / S
    if(identical(dat$SR, "average") || !is.finite(alpha) || alpha <= 0)
        return(list(r = NA_real_,
                    gt = sum(age * nper * spo) / ssbpr0))

    el <- function(r){
        disc <- exp(-r * age)
        disc[plusi] <- disc[plusi] * (1 - pplus) / (1 - pplus * exp(-r))
        alpha * sum(disc * nper * spo) - 1
    }
    lower <- max(log(max(pplus)), -10) + 1e-8
    upper <- 1
    while(el(upper) > 0 && upper < 100) upper <- upper * 2
    r <- stats::uniroot(el, c(lower, upper), tol = 1e-12)$root

    ## generation time: mean age of the spawners; the plus group at its mean
    ## age, age[asmax] + pplus / (1 - pplus)
    agep <- age
    agep[plusi] <- age[plusi] + pplus / (1 - pplus)
    list(r = r, gt = sum(agep * nper * spo) / ssbpr0)
}


#' Extend a natural mortality matrix to more years
#'
#' @description Pads a years x seasons matrix of natural mortality to
#'     `nyears` rows by repeating its last row, so that every added year has
#'     the seasonal pattern of the last provided year. Rows beyond `nyears` are
#'     kept.
#'
#' @param M matrix with one row per year and one column per season.
#' @param nyears number of rows the matrix should have at least.
#' @param ns number of seasons; `M` must have `ns` columns.
#' @param name name of the object, used in messages.
#'
#' @return The padded matrix.
#'
#' @keywords internal
pad_m <- function(M, nyears, ns, name = "dat$M"){
    if(!is.matrix(M))
        stop(name, " is not a matrix. It should be a matrix with ", ns,
             " columns and at least one row.")
    if(ncol(M) != ns)
        stop(name, " has ", ncol(M), " columns. It should have ", ns,
             " columns (one per season).")
    if(nrow(M) == 0) stop(name, " has no rows.")
    nr <- nrow(M)
    if(nr < nyears){
        M <- rbind(M, M[rep(nr, nyears - nr), , drop = FALSE])
    }
    M
}


#' Seed of an MSE run
#'
#' @description Returns `seed` if it is a single number, otherwise draws one
#'     from the current random number stream, so that a run without a seed in
#'     `set$seed` is still reproducible after `set.seed()` and behaves the same
#'     whether it runs in serial or in parallel. The seed is kept small enough
#'     for `seed + nrep` to stay a valid integer.
#'
#' @param seed `set$seed`: a single number, `NULL` or `NA`.
#' @param nrep number of replicates.
#'
#' @return A single integer.
#'
#' @keywords internal
resolve_seed <- function(seed, nrep = 1){
    if(is.null(seed) || (length(seed) == 1 && is.na(seed))){
        return(sample.int(.Machine$integer.max - nrep, 1))
    }
    if(length(seed) != 1 || !is.numeric(seed) || !is.finite(seed))
        stop("set$seed has to be a single number, NULL or NA.")
    if(abs(seed) + nrep > .Machine$integer.max)
        stop("set$seed is too large: set$seed + set$nrep has to be a valid integer.")
    as.integer(seed)
}


#' Extend a per-year list to more years
#'
#' @description Pads a list with one element per year (e.g. `dat$sel` or
#'     `dat$Msel`) to `nyears` elements by repeating its last element. A list
#'     with a single element is time-invariant and returned unchanged, as are
#'     elements beyond `nyears`.
#'
#' @param x list with one element per year, or a single element.
#' @param nyears number of elements the list should have at least.
#'
#' @return The padded list.
#'
#' @keywords internal
pad_list <- function(x, nyears){
    n <- length(x)
    if(n <= 1 || n >= nyears) return(x)
    c(x, rep(x[n], nyears - n))
}


#' Equilibrium recruitment of the operating model
#'
#' @description Annual recruitment at which the operating model of
#'     [init_pop()] is in equilibrium under constant mortality, used to start
#'     its burn-in (and [sim_hist()]) at the equilibrium for the initial
#'     fishing mortality instead of at the unfished recruitment.
#'
#' @details With constant recruitment `R` the population is
#'     `R * NAAS1` (`NAAS1` = [init_dist_r()] with `R0 = 1`, an exact
#'     equilibrium of the season loop), so the spawning biomass in spawning
#'     season `s` is `R * phi(s)`. The equilibrium solves
#'     `R = eR * rec_func(SSB = R * phi(s))`, which has a closed form for
#'     `"bevholt"`, `"bevholt2"`, `"ricker"` and `"average"`:
#'     `(eR phi - a) / (b phi)`, `log(eR bp phi) / (beta phi)` and `eR R0`.
#'     A stock that cannot replace itself gets 1e-10 (the floor [init_pop()]
#'     uses for negative recruitment), which keeps logarithms and gradients
#'     finite when an optimiser tries F above Fcrash. With several spawning
#'     seasons, the spawning-weighted mean over seasons is returned. The
#'     computation is arithmetic plus `max()` only, so it is safe for
#'     automatic differentiation with `RTMB` (see `R/conditioning.R`).
#'
#' @param NAAS1 equilibrium numbers at age-season for recruitment 1.
#' @param ZAA total mortality at age-season.
#' @param weight,mat weight and maturity at age-season.
#' @param pzbm proportion of total mortality before maturation.
#' @param spawning spawning proportion per season.
#' @param asmax,indage0,ns age-season dimensions, see [check_dat()].
#' @param SR stock-recruitment function, see [rec_func()].
#' @param h steepness.
#' @param ssbpr0 unfished spawning biomass per recruit per season.
#' @param R0 unfished recruitment.
#' @param bp,beta,alpha parameters of [rec_func()].
#' @param eR recruitment error multiplier.
#'
#' @return The equilibrium annual recruitment, or `NULL` for
#'     stock-recruitment functions without a closed form (`"hockey-stick"`,
#'     `"bent-hyperbola"`), for which the caller keeps the unfished start.
#'
#' @keywords internal
eq_rec <- function(NAAS1, ZAA, weight, mat, pzbm, spawning, asmax, indage0, ns,
                   SR, h, ssbpr0, R0, bp, beta, alpha, eR){
    if(!SR %in% c("bevholt", "bevholt2", "ricker", "average")) return(NULL)
    N <- NAAS1
    R <- 0
    for(s in 1:ns){
        if(spawning[s] > 0){
            phi <- sum(N * weight * mat * exp(-pzbm * ZAA))
            if(!inherits(phi, "advector") && !(phi > 0)){
                Rs <- 1e-10
            }else if(SR == "average"){
                Rs <- eR * R0
            }else if(SR == "ricker"){
                Rs <- max(log(eR * bp * phi) / (beta * phi), 1e-10)
            }else{
                if(SR == "bevholt"){
                    a <- ssbpr0[s] * (1-h) / (4*h)
                    b <- (5*h-1) / (4*h*R0)
                }else{
                    a <- alpha
                    b <- beta
                }
                Rs <- max((eR * phi - a) / (b * phi), 1e-10)
            }
            R <- R + spawning[s] * Rs
        }
        ## one season with recruitment 1, as in the season loop
        N <- rec_naas(N, spawning[s], asmax, indage0)
        N <- N * exp(-ZAA)
        N <- age_naas(N, asmax, indage0)
    }
    R / sum(spawning[spawning > 0])
}


#' Whether recruitment needs a floor
#'
#' @description [init_pop()] and [sim_hist()] floor recruitment at 1e-10 with
#'     `max(rec, 1e-10)` (the only form that is safe for automatic
#'     differentiation). For the stock-recruitment functions below recruitment
#'     cannot become negative as long as steepness stays below one, so the
#'     floor, which expands the AD tape, is skipped for them. Both functions
#'     must use the same rule to agree exactly.
#'
#' @param SR stock-recruitment function, see [rec_func()].
#' @param h steepness over time, including noise.
#'
#' @return Logical.
#'
#' @keywords internal
rec_clamp <- function(SR, h){
    !(SR %in% c("bevholt", "average", "hockey-stick", "ricker")) ||
        any(h >= 1, na.rm = TRUE)
}


#' Age-season vector of a per-age quantity
#'
#' @description Quantities at age are stored either as vectors over the
#'   age-season groups (age-major: age 0 season 1, age 0 season 2, ...) or
#'   as matrices with one row per age and one column per season. Returns the
#'   vector form, as used by the operating model (`as.numeric(t(x))`).
#' @param x vector or matrix
#' @return numeric vector
#' @keywords internal
as_age_season <- function(x){
    if(is.matrix(x)) as.numeric(t(x)) else as.numeric(x)
}


#' Normalise an input at age to a vector in age-season order
#'
#' @description The operating model stores every quantity at age as a
#'   vector with one value per age-season group, in age-season order (age 0
#'   season 1, age 0 season 2, ...): the R code and [sim_pop()] (C++, which
#'   reads a matrix column by column) then agree. `at_age_vec()` accepts
#'   \itemize{
#'     \item a vector of length `amax * ns` (age-season order),
#'     \item an `amax` x `ns` matrix (ages in rows, seasons in columns),
#'     \item a vector of length `amax` (one value per age, used in all
#'       seasons),
#'     \item a single value (used for all groups).
#'   }
#'   `at_age_list()` does this for every element of a list (`sel`, `Msel`,
#'   `selI`); `at_age_weight()` keeps a matrix with one row per age-season
#'   group and one column per year (`weight`, `weightF`).
#' @param x input at age
#' @param amax number of ages (including age 0)
#' @param ns number of seasons
#' @param name name of the input, for the error message
#' @return A numeric vector of length `amax * ns`; for `at_age_list()` a
#'   list of them; for `at_age_weight()` such a vector or an
#'   `amax * ns` x years matrix.
#' @name at_age
#' @keywords internal
NULL

#' @rdname at_age
at_age_vec <- function(x, amax, ns, name = "x", ngtg = 1){
    asmax <- amax * ns
    ## one growth-type group's values are the same for all groups
    if(ngtg > 1 && (is.numeric(x) || is.logical(x)) && !is.matrix(x) &&
       length(x) == asmax * ngtg) return(as.numeric(x))
    if(ngtg > 1) return(rep(at_age_vec(x, amax, ns, name), ngtg))
    if(is.matrix(x)){
        if(nrow(x) == amax && ncol(x) == ns) return(as.numeric(t(x)))
        if(length(x) == asmax && min(dim(x)) == 1) return(as.numeric(x))
    }else if(is.numeric(x) || is.logical(x)){
        if(length(x) == asmax) return(as.numeric(x))
        if(length(x) == amax) return(rep(as.numeric(x), each = ns))
        if(length(x) == 1) return(rep(as.numeric(x), asmax))
    }
    dims <- if(is.matrix(x)) paste(dim(x), collapse = " x ") else
                paste0("length ", length(x))
    stop("dat$", name, " has ", dims, ". It has to be a matrix with one row ",
         "per age (", amax, ", including age 0) and one column per season (",
         ns, "), a vector with one value per age-season group (", asmax,
         ", in age-season order) or one value per age (", amax, ").",
         call. = FALSE)
}

#' @rdname at_age
at_age_list <- function(x, amax, ns, name = "x", ngtg = 1){
    if(!is.list(x)) x <- list(x)
    lapply(x, at_age_vec, amax = amax, ns = ns, name = name, ngtg = ngtg)
}

#' @rdname at_age
at_age_weight <- function(x, amax, ns, name = "x", ngtg = 1){
    asmax <- amax * ns
    if(is.matrix(x) && nrow(x) == asmax * ngtg &&
       !(nrow(x) == amax && ncol(x) == ns)){
        storage.mode(x) <- "double"
        return(x)
    }
    if(ngtg > 1 && is.matrix(x) && nrow(x) == asmax &&
       !(nrow(x) == amax && ncol(x) == ns)){
        storage.mode(x) <- "double"
        return(x[rep(seq_len(asmax), ngtg), , drop = FALSE])
    }
    at_age_vec(x, amax, ns, name, ngtg)
}


#' Average over the adults
#'
#' @description Maturity-weighted mean of a quantity at age-season, e.g. the
#'   natural mortality at age, over the age-season groups. A single value of
#'   `dat$M` is the average natural mortality of the adults in this sense:
#'   [check_dat()] scales `dat$Msel` so that `adult_mean(dat$Msel[[1]],
#'   dat$mat)` is 1. Without maturity, the mean over all groups.
#' @param x quantity at age-season (vector or matrix, see [as_age_season()])
#' @param mat maturity at age-season
#' @return numeric
#' @keywords internal
adult_mean <- function(x, mat){
    x <- as_age_season(x)
    w <- if(is.null(mat)) NA else as_age_season(mat)
    if(length(w) != length(x) || any(!is.finite(w)) || sum(w) <= 0)
        w <- rep(1, length(x))
    sum(w * x) / sum(w)
}


#' Number of years with operating model conditions
#'
#' @description The historical years and, if the per-year inputs reach
#'   further (see [add_future()]), the projection years they cover: the
#'   largest of `dat$ny`, the rows of `dat$M`, the lengths of `dat$Msel` and
#'   `dat$sel` (lists), the columns of `dat$weight`/`dat$weightF` (matrices)
#'   and the lengths of `dat$h`, `dat$R0`, `dat$recAlpha`, `dat$recBeta`.
#'   Shorter inputs repeat their last year, as in [advance_pop()].
#' @param dat data list, see [check_dat()]
#' @return integer
#' @keywords internal
cond_years <- function(dat){
    n <- dat$ny
    if(is.matrix(dat$M)) n <- max(n, nrow(dat$M))
    for(nm in c("Msel", "sel"))
        if(is.list(dat[[nm]]) && length(dat[[nm]]) > 1) n <- max(n, length(dat[[nm]]))
    for(nm in c("weight", "weightF"))
        if(is.matrix(dat[[nm]]) && ncol(dat[[nm]]) > 1) n <- max(n, ncol(dat[[nm]]))
    for(nm in c("h", "R0", "recAlpha", "recBeta"))
        if(!is.matrix(dat[[nm]]) && length(dat[[nm]]) > 1) n <- max(n, length(dat[[nm]]))
    as.integer(n)
}


#' Distinct combinations of time-varying processes
#'
#' @description Finds the years with the same conditions of the operating
#'   model: natural mortality (`dat$M`, by row), its age pattern
#'   (`dat$Msel`), selectivity (`dat$sel`), weight at age (`dat$weight`,
#'   `dat$weightF`, by column) and the stock-recruitment parameters
#'   (`dat$h`, `dat$R0`, `dat$recAlpha`, `dat$recBeta`), each of which can
#'   be given per year. The years are those of [cond_years()]: the
#'   historical years and any projection years the inputs cover (see
#'   [add_future()]); an input shorter than that repeats its last year. Used
#'   by [est_ref_levels()] and [est_productivity()], which estimate
#'   reference points and production curves per combination.
#' @param dat data list, see [check_dat()]
#' @return list with `year` (the combination of each year), `first` (the
#'   first year of each combination), and, for M, Msel and sel only, the
#'   distinct values `M` (matrix), `Msel`, `sel` (lists) and `combos`
#'   (matrix with columns `M`, `Msel`, `sel` indexing them, one row per
#'   combination)
#' @keywords internal
tv_combos <- function(dat){
    M <- as.matrix(dat$M)
    msel <- if(is.list(dat$Msel)) dat$Msel else list(dat$Msel)
    sel <- if(is.list(dat$sel)) dat$sel else list(dat$sel)
    nyc <- cond_years(dat)
    yrs <- seq_len(nyc)
    key1 <- function(x) paste(format(x, digits = 15), collapse = "_")
    mkey <- apply(M, 1, key1)
    um <- !duplicated(mkey)
    mi <- match(mkey, mkey[um])[pmin(yrs, nrow(M))]
    umsel <- unique(msel)
    msi <- match(msel, umsel)[pmin(yrs, length(msel))]
    usel <- unique(sel)
    si <- match(sel, usel)[pmin(yrs, length(sel))]
    ## further year-specific inputs
    ## (weight at age: a vector is one value per age-season, not per year)
    peryear <- function(x, vec = TRUE){
        if(is.null(x)) return(rep("", nyc))
        if(is.matrix(x)){
            if(ncol(x) <= 1) return(rep("", nyc))
            return(apply(x, 2, key1)[pmin(yrs, ncol(x))])
        }
        if(vec && length(x) > 1) return(format(x, digits = 15)[pmin(yrs, length(x))])
        rep("", nyc)
    }
    other <- do.call(paste, c(lapply(dat[c("weight", "weightF")], peryear, vec = FALSE),
                              lapply(dat[c("h", "R0", "recAlpha", "recBeta")], peryear)))
    if(length(other) == 0) other <- rep("", nyc)
    all <- cbind(M = mi, Msel = msi, sel = si)
    key <- paste(apply(all, 1, paste, collapse = "_"), other)
    first <- which(!duplicated(key))
    list(M = M[um, , drop = FALSE], Msel = umsel, sel = usel,
         combos = all[first, , drop = FALSE],
         year = match(key, key[first]), first = first)
}


## Fecundity per age-season group (see check_dat()): a single value, one per
## age (expanded over the seasons with as2a) or one per age-season group.
fec_vec <- function(fecun, as2a){
    asmax <- length(as2a)
    amax <- max(as2a)
    if(is.null(fecun)) return(rep(1, asmax))
    fecun <- as.numeric(fecun)
    if(any(!is.finite(fecun)) || any(fecun < 0))
        stop("Fecundity (dat$fecun) has to be finite and non-negative.")
    if(length(fecun) == 1) return(rep(fecun, asmax))
    if(length(fecun) == asmax) return(fecun)
    if(length(fecun) == amax) return(fecun[as2a])
    ## one growth-type group's values, the same for all groups
    if(length(fecun) > amax && asmax %% length(fecun) == 0)
        return(rep(fecun, asmax / length(fecun)))
    stop("Fecundity (dat$fecun) has to be a single value, one value per age ",
         "(", amax, ") or one per age-season group (", asmax, ").")
}

## fecundity of a data list, also for lists from before check_dat() set it
fecun_of <- function(dat) fec_vec(dat$fecun, dat$as2a)


#' Averages over the lengths within the age-season groups
#'
#' @description Helpers of [check_dat()] for processes that depend on length.
#'   Within an age-season group, length is normal with mean `LA` and
#'   standard deviation `CVlen * LA`. A process that is nonlinear in length,
#'   and a product of processes, has to be averaged over these lengths:
#'   the weight at the mean length underestimates the mean weight, the
#'   caught fish are larger than the average fish of the group, and the
#'   mature fish are the heavier ones.
#'
#'   `len_moment()` is the mean of \eqn{L^b} by quadrature over the normal
#'   distribution (truncated at 0), which is exact also for small fish whose
#'   length spread is below the width of a length class.
#'
#'   `len_cov_factor()` is \eqn{E[f g] / (E[f] E[g])} over the length classes
#'   of each group (rows of `plba`); 1 where it is not defined. As a ratio,
#'   it is insensitive to the discretisation of the length classes.
#'
#'   `logistic_len()` is the logistic ogive at length used for maturity and
#'   selectivity, with the lengths at 50% and 95%.
#'
#' @param mu Mean lengths of the groups.
#' @param cv Coefficient of variation of length within a group (one value, or
#'   one per element of `mu`).
#' @param b Exponent.
#' @param nz Number of quadrature nodes. Default `401`.
#' @param lmin Lengths below `lmin` count as `lmin` (default 0), e.g. the
#'   10 cm below which the Gislason M stays constant.
#' @param plba Probability of the length classes (columns) given the group
#'   (rows), see [check_dat()].
#' @param f,g Values of two processes at the midpoints of the length
#'   classes.
#' @param L Lengths.
#' @param L50,L95 Lengths at 50% and 95%.
#'
#' @return `len_moment()` and `len_cov_factor()`: one value per group;
#'   `logistic_len()`: one value per length.
#'
#' @name len_averages
#' @keywords internal
len_moment <- function(mu, cv, b, nz = 401, lmin = 0){
    z <- seq(-8, 8, length.out = nz)
    pz <- stats::dnorm(z)
    pz <- pz / sum(pz)
    cv <- rep_len(cv, length(mu))   ## one CV, or one per group (gtgNodes = "slice")
    vapply(seq_along(mu), function(i) sum(pz * pmax(mu[i] * (1 + cv[i] * z), lmin)^b),
           numeric(1))
}

#' @rdname len_averages
len_cov_factor <- function(plba, f, g){
    num <- as.numeric(plba %*% (f * g))
    den <- as.numeric(plba %*% f) * as.numeric(plba %*% g)
    res <- num / den
    res[!is.finite(res)] <- 1
    res
}

#' Are compositions at length observed?
#'
#' @description The catch and survey observations at length (`obsCL`,
#'   `obsIL`) need the length-based processes (`dat$plba`) and are made
#'   unless `set$lengthComps` is `FALSE` (see [check_set()]).
#' @param dat data list
#' @param set settings list
#' @return logical
#' @keywords internal
length_comps <- function(dat, set) !is.null(dat$plba) && !isFALSE(set$lengthComps)

#' @rdname len_averages
logistic_len <- function(L, L50, L95){
    1 / (1 + exp(-log(19) * (L - L50) / (L95 - L50)))
}

## The maturity that multiplies weight in the spawning biomass: the
## biomass-weighted maturity dat$matw (see check_dat()), or the proportion
## mature for data lists without it.
spawn_mat <- function(dat){
    if(is.null(dat$matw)) dat$mat else dat$matw
}


#' Years over which the equilibrium yield and biomass are averaged
#'
#' @description `set$refYearsMSY`, at most `set$refYears - 1` (the first
#'   simulated year has no surplus production), as in [sim_pop()].
#'   [check_set()] enforces this, but `set$refYears` can be changed later.
#' @param set settings list
#' @return integer
#' @keywords internal
ref_years_msy <- function(set){
    as.integer(max(1, min(set$refYearsMSY, set$refYears - 1)))
}


#' Number of cores for parallel::mclapply()
#'
#' @description [parallel::mclapply()] forks, which Windows does not
#'   support (`mc.cores > 1` is an error there): run serially on Windows.
#' @param ncores requested number of cores
#' @return integer
#' @keywords internal
mc_cores <- function(ncores){
    if(.Platform$OS.type == "windows") 1L else as.integer(max(1, ncores))
}


#' Weight at age in a survey biomass index
#'
#' @description The mean weight of the fish of each age-season group that a
#'   survey catches. With the selectivity of the fishery (the default of
#'   `dat$selI`), that is the weight of the caught fish `weightF`, which
#'   accounts for the selection within the group (\eqn{E[s w] / E[s]}, see
#'   [check_dat()]). A survey selectivity of its own is given at age, with
#'   nothing known within a group, so the survey catches the group's mean
#'   weight `weight`.
#'
#' @param selI Survey selectivity, one value per age-season group.
#' @param sel Fishery selectivity of the year (without noise).
#' @param weight,weightF Stock and catch weight of the year.
#' @return `weightF` or `weight`.
#' @keywords internal
survey_weight <- function(selI, sel, weight, weightF){
    if(isTRUE(all.equal(as.numeric(selI), as.numeric(sel)))) weightF else weight
}



## Years of burn-in: a given number, or (NA) none if the start is the exact
## equilibrium of the first year and 500 if it is not (no closed-form
## equilibrium recruitment: eq_rec() returned NULL). Used by init_pop() and
## sim_hist(), which must agree.
burnin_years <- function(burnin, no.eq){
    if(is.null(burnin) || length(burnin) != 1 || is.na(burnin))
        return(if(no.eq) 500L else 0L)
    if(!is.numeric(burnin) || burnin < 0)
        stop("set$burnin has to be NA or a non-negative number.")
    as.integer(round(burnin))
}


## calendar years: the year labels of obs are y + year_off(dat), with
## dat$startYear the calendar year of year 1 (0 for old data lists)
year_off <- function(dat) if(is.null(dat$startYear)) 0 else dat$startYear - 1

## add yoff to the year labels (row names) and the times of obs (init_pop())
label_years <- function(obs, yoff){
    if(yoff == 0) return(obs)
    rn <- function(m){
        if(is.matrix(m) && !is.null(rownames(m)))
            rownames(m) <- as.character(as.numeric(rownames(m)) + yoff)
        m
    }
    for(nm in c("obsCA", "obsCL", "obsMAA", "propMature", "WAAs", "WAAc",
                "propFemale", "landFrac"))
        if(!is.null(obs[[nm]])) obs[[nm]] <- rn(obs[[nm]])
    for(nm in c("obsCAS", "obsMAAS", "WAAsS", "WAAcS", "propMatureS",
                "obsIA", "obsIL"))
        if(is.list(obs[[nm]])) obs[[nm]][] <- lapply(obs[[nm]], rn)
    sh <- function(x) if(is.null(x)) x else x + yoff
    obs$timeC <- sh(obs$timeC)
    obs$timeE <- sh(obs$timeE)
    if(is.list(obs$timeI)) obs$timeI[] <- lapply(obs$timeI, sh) else obs$timeI <- sh(obs$timeI)
    obs
}


## the conditioning functions: the first historic year is the first matched
## assessment year
set_start_year <- function(dat, year1, verbose = TRUE){
    year1 <- floor(as.numeric(year1))
    if(length(year1) != 1 || !is.finite(year1)) return(dat)
    old <- year_off(dat) + 1
    if(old != year1 && old != 1 && verbose)
        message("dat$startYear (", old, ") set to the first matched assessment year (", year1, ").")
    dat$startYear <- year1
    dat
}
