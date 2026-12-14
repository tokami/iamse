##' Run a management strategy evaluation
##'
##' @description `run_mse()` runs the management strategy evaluation: for
##'     each of `set$nrep` replicates it simulates the historical period with
##'     [init_pop()] and projects it with every harvest control rule in
##'     `set$hcr` over `set$nysim` years with [advance_pop()]. All rules see
##'     the same noise in a replicate. With `ncores > 1` the replicates run in
##'     parallel (via `future`), with the same seeds as in a serial run.
##'
##' @param dat Data list with reference points, see [check_dat()] and
##'     [est_ref_levels()].
##' @param set settings, see [check_set()]. `set$hcr` holds the harvest control
##'     rules to evaluate: a list of HCRs created with the `def_hcr_*()`
##'     functions or [hcr()], e.g.
##'     `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_index(id = "r23"))`.
##'     Their identifiers name the elements of the result.
##' @param fest Optional matrix of the historical annual fishing mortality,
##'     one row per replicate (at least `set$nrep`) and one column per year,
##'     e.g. estimated per replicate. Needs the noise of every replicate in
##'     `set$errs` (lists `time` and `rep`). Default `NULL`: `dat$FM`.
##' @param ncores Number of cores; replicates are run in parallel if
##'     `ncores > 1` (then `verbose` is `FALSE`). Default `1`.
##' @param globals character vector with the names of objects in the global
##'     environment that a custom HCR looks up by name at run time; they are
##'     sent to the workers (only if ncores > 1). The HCRs themselves and the
##'     settings of the `def_hcr_*()` rules travel with `set$hcr`; a custom
##'     rule defined in the global environment that uses other global objects
##'     needs them named here.
##' @param verbose Logical; print the replicate being run. Default `TRUE`.
##'
##' @return A list of class `"iamse"` with one element per harvest control
##'     rule, named by [hcr_ids()], each a list of the `set$nrep` replicates
##'     as returned by [advance_pop()] after the last projection year. The
##'     seed used is attached as attribute `"seed"`. See [summary.iamse()],
##'     [est_metrics()], [plot_iamse()], and [thin_res_mse()] to make the
##'     object smaller.
##'
##' @seealso [combine_res_mse()] to combine runs in chunks.
##'
##' @importFrom parallel detectCores makeCluster stopCluster clusterExport clusterEvalQ
##' @importFrom future.apply future_lapply
##' @importFrom future plan cluster
##'
##' @export
run_mse <- function(dat, set,
                    fest = NULL,
                    ncores = 1,
                    globals = NULL,
                    verbose = TRUE) {

    if(ncores > 1) verbose <- FALSE

    ## Variables
    ## --------------------
    ## set$hcr holds the HCRs themselves (see hcr()); names of HCR functions
    ## in the global environment are accepted from earlier versions
    hcrs <- as_hcr_list(set$hcr)
    nhcrs <- length(hcrs)
    set$hcr <- hcrs
    ## the same seeds are used in serial and parallel runs; without set$seed
    ## one is drawn from the current stream (returned as attribute "seed")
    set$seed <- resolve_seed(set$seed, set$nrep)
    if(length(set$assessmentTiming) != 1 ||
       !set$assessmentTiming %in% seq_len(dat$ns))
        stop("set$assessmentTiming has to be a single season between 1 and dat$ns (",
             dat$ns, ").")
    nysim <- set$nysim
    nrep <- set$nrep
    ny <- dat$ny
    ns <- dat$ns
    nt <- ny * ns
    nyall <- ny + nysim
    ntall <- nyall * ns


    ## Checks
    ## --------------------

    ## Reference points provided
    if(!any(names(dat) == "ref")) stop("Reference levels have to be part of dat. Use est_ref_levels() to estimate them.")
    refs <- dat$ref

    ## one row per year; the projection uses those of the last historical year
    refs <- extend_refs(refs, nyall)

    if(!is.null(fest)){
        if(!inherits(fest, "matrix")){
            fest <- t(as.matrix(fest))
        }
        if(nrow(fest) < nrep) stop("Provided fishing mortality has to have as many rows as requested replicates (set$nrep)! Please check.")
        if(any(is.null(set$errs)) ||
           length(set$errs$time) < nrep) stop("No errors provided in set or number of erros do not correspond to number of replicates (set$nrep)! Please check.")
        fhist.flag <- TRUE
        errs <- set$errs
        set$errs <- NULL
    }else{
        fhist.flag <- FALSE
    }

    ## Natural mortality
    ## --------------------
    ## per season: repeat the last provided year (all its seasons)
    if(!inherits(dat$M, "matrix")) stop(paste0("dat$M is not a matrix. It should be a matrix with ",ns," columns and at least ",ny," rows."))
    if(nrow(dat$M) < ny){
        warning("dat$M has fewer rows (", nrow(dat$M), ") than historical years (",
                ny, "). Using M of the last provided year for the missing years and the projection period.")
    }else if(nrow(dat$M) < nyall){
        if(verbose) writeLines("No M provided for (all of) the projection period. Using M in the last provided year for the remaining projection years.")
    }
    dat$M <- pad_m(dat$M, nyall, ns)

    ## per age: one element per year (or a single, time-invariant element)
    if(length(dat$Msel) > 1 && length(dat$Msel) < ny){
        warning("dat$Msel has fewer elements (", length(dat$Msel), ") than historical years (",
                ny, "). Using Msel of the last provided year for the missing years and the projection period.")
    }else if(length(dat$Msel) > 1 && length(dat$Msel) < nyall){
        if(verbose) writeLines("No Msel provided for (all of) the projection period. Using Msel in the last provided year for the remaining projection years.")
    }
    dat$Msel <- pad_list(dat$Msel, nyall)

    ## Selectivity
    ## --------------------
    ## per age: one element per year (or a single, time-invariant element)
    if(length(dat$sel) > 1 && length(dat$sel) < ny){
        warning("dat$sel has fewer elements (", length(dat$sel), ") than historical years (",
                ny, "). Using sel of the last provided year for the missing years and the projection period.")
    }
    dat$sel <- pad_list(dat$sel, nyall)


    ## Overwritting indices (accounting for projection period)
    dat$yvec <- rep(1:nyall, each = ns)
    dat$svec <- rep(1:ns, each = nyall)
    dat$s1vec <- seq(1, ntall, ns)


    ## parallel loop
    if(ncores > 1){

        cl <- parallel::makeCluster(ncores)

        tryCatch({
            future::plan(cluster, workers = cl)

            ## The HCRs travel with the future as objects (set$hcr). Objects
            ## that a custom HCR looks up by name at run time can be named in
            ## 'globals'. clusterExport() is not enough for those: future
            ## resets a worker's global environment before every future, so
            ## they travel with the future itself and are re-assigned inside
            ## it (see below).
            expnames <- unique(as.character(globals))
            expnames <- expnames[vapply(expnames, function(x)
                is.character(x) && exists(x, envir = .GlobalEnv),
                logical(1))]
            expobjs <- mget(expnames, envir = .GlobalEnv)

            seeds <- lapply(1:nrep, function(i) {
                set.seed(set$seed + i)
                .Random.seed
            })

            ## res <- parallel::mclapply(as.list(1:nrep), function(x){
            res <- future.apply::future_lapply(1:nrep, function(x){

                ## objects named in 'globals'
                if(length(expobjs)) list2env(expobjs, envir = globalenv())

                if(verbose) writeLines(paste0("Running replicate: ", x))

                ## set seed
                ## if(is.numeric(set$seed)) set.seed(set$seed + x)

                setx <- set
                datx <- dat
                ## errors
                if(fhist.flag){
                    datx$FM <- matrix(fest[x,]/datx$ns,
                                      datx$ny, datx$ns)
                    setx$errs <- list()
                    setx$errs$time <- errs$time[[x]]
                    setx$errs$rep <- errs$rep[[x]]
                }

                ## pop list with errors
                pop <- init_pop(datx, setx)
                ## the noise of the projection, drawn once: all rules of the
                ## replicate see the same noise (common random numbers)
                setx$errs <- draw_proj_errs(datx, setx, pop, nysim)
                ## add reference levels
                pop$refs <- refs
                popList <- vector("list", nhcrs)
                for(i in 1:nhcrs){
                    popList[[i]] <- pop
                }

                repList <- vector("list", nhcrs)
                popListx <- popList

                ## setx$errs <- list()
                ## setx$errs$time <- get_errs(datx, setx, (ny+1):(ny+nysim), pop)
                ## setx$errs$rep <- pop$errs$rep

                ## loop
                for(i in 1:nhcrs){
                    hcri <- hcrs[[i]]
                    poptmp <- popListx[[i]]
                    poptmp$tacs <- NULL
                    for(y in 1:nysim){
                        poptmp <- advance_pop(dat = datx,
                                             hist = poptmp,
                                             set = setx,
                                             hcr = hcri,
                                             year = y,
                                             verbose = verbose)
                    }
                    popListx[[i]] <- poptmp
                    gc()
                }
                ## repList[[x]] <- popListx
                return(popListx)
            }, future.seed = seeds)
            ## }, mc.cores = ncores) ## for mclapply

        }, error = function(e) {
            stop("An error occurred: ", conditionMessage(e))
        }, finally = {
            parallel::stopCluster(cl)
        })

    }else{

        res <- vector("list", nrep)
        for(x in 1:nrep){

            if(verbose) writeLines(paste0("Running replicate: ", x))

            ## set seed
            set.seed(set$seed + x)

            setx <- set
            datx <- dat
            ## errors
            if(fhist.flag){
                datx$FM <- matrix(fest[x,]/datx$ns,
                                  datx$ny, datx$ns)
                setx$errs <- list()
                setx$errs$time <- errs$time[[x]]
                setx$errs$rep <- errs$rep[[x]]
            }


            ## pop list with errors
            pop <- init_pop(datx, setx)
            ## the noise of the projection, drawn once: all rules of the
            ## replicate see the same noise (common random numbers)
            setx$errs <- draw_proj_errs(datx, setx, pop, nysim)
            ## add reference levels
            pop$refs <- refs
            popList <- vector("list", nhcrs)
            for(i in 1:nhcrs){
                popList[[i]] <- pop
            }

            repList <- vector("list", nhcrs)
            popListx <- popList

            ## setx$errs <- list()
            ## setx$errs$time <- get_errs(datx, setx, (ny+1):(ny+nysim), popList[[i]])
            ## setx$errs$rep <- pop$errs$rep

            ## loop
            for(i in 1:nhcrs){
                hcri <- hcrs[[i]]
                poptmp <- popListx[[i]]
                poptmp$tacs <- NULL
                for(y in 1:nysim){
                    ## print(paste0("x: ",x ," - hcr: ", hcrs[i], " - i: ", i, " - y: ", y))
                    poptmp <- advance_pop(dat = datx,
                                         hist = poptmp,
                                         set = setx,
                                         hcr = hcri,
                                         year = y,
                                         verbose = verbose)
                }
                popListx[[i]] <- poptmp
                gc()
            }
            ## repList[[x]] <- popListx
            res[[x]] <- popListx
        }
    }

    ## ## for testing
    ## return(res)


    ## Debugging printing
    if(any(sapply(res, length) != nhcrs)){
        ind <- which(sapply(res, length) != nhcrs)[1]
        writeLines(paste0("Info about failed replicate ",ind,": length = ",
                          length(res[[ind]]), " value = ", res[[ind]], " names = ",
                          names(res[[ind]]),
                          " length(res) = ", length(res)))
        writeLines("Warning messages: ")
        warnings()
        stop(paste0("Replicate ",ind," does not have the correct length."))
    }

    ## sort res of reps for each ms together
    resList <- vector("list", nhcrs)

    res2 <- lapply(1:nhcrs, function(x){
        tmp <- vector("list",nrep)
        for(i in 1:nrep){
            tmp[[i]] <- res[[i]][[x]]
        }
           names(tmp) <- 1:nrep
           resList[[x]] <- tmp
       })
       names(res2) <- names(hcrs)

    class(res2) <- c(class(res2), "iamse")
    attr(res2, "seed") <- set$seed

    return(res2)
}


#' Noise of the projection of one replicate
#'
#' @description Draws the time-varying noise of all projection years at
#'   once, continuing autocorrelated noise from the history (`pop$errs`),
#'   and returns it in the form of `set$errs`, from which [advance_pop()]
#'   takes year `y - dat$ny` ([get_errs()]). [run_mse()] passes it to every
#'   rule of a replicate, so that all rules see the same noise (common
#'   random numbers): otherwise the noise of each year would be drawn from
#'   the random number stream after the previous rule, and the differences
#'   between rules would include different noise. The between-replicate
#'   noise is that of the history.
#'
#' @param dat,set data and settings of the replicate.
#' @param pop the history of the replicate, as returned by [init_pop()].
#' @param nysim number of projection years.
#'
#' @return list with `time` (one value or row per projection year) and `rep`.
#'
#' @keywords internal
draw_proj_errs <- function(dat, set, pop, nysim){
    setp <- set
    setp$errs <- NULL
    ## history + projection (get_errs() appends to the history)
    all <- get_errs(dat, setp, seq_len(nysim), hist = pop)
    last.n <- function(x){
        if(is.null(x)) return(NULL)
        if(is.list(x)) return(lapply(x, last.n))
        if(is.matrix(x)) return(x[nrow(x) - nysim + seq_len(nysim), , drop = FALSE])
        x[length(x) - nysim + seq_len(nysim)]
    }
    list(time = lapply(all, last.n), rep = pop$errs$rep)
}

