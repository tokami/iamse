#' Create a harvest control rule
#'
#' @description `hcr()` turns a function into a harvest control rule (HCR)
#'   that can be evaluated with [run_mse()]. The `def_hcr_*()` functions use it
#'   to create the built-in rules; use it directly for your own rules.
#'
#' @details An HCR is called in every assessment year of the projection with
#'   \describe{
#'     \item{obs}{the observations up to the assessment: catches (`obsC`,
#'       `timeC`), survey indices (`obsI`, `timeI`, one element per survey)
#'       and, if observed, effort (`obsE`, `timeE`)}
#'     \item{tacs}{the data frame of the earlier advice of this rule in this
#'       replicate, or `NULL` in the first advice year}
#'     \item{pars}{the true state of the operating model: `bbmsy`, `ffmsy`,
#'       `b`, `f`, `fmsy`, `bmsy`, `blim` (if `dat$ref$Blim` is given), and
#'       numbers, natural mortality,
#'       selectivity and weight at age-season (`n`, `m`, `sel`, `weight`), the
#'       number of seasons `ns`}
#'   }
#'   It returns `tacs` with one row added by [get_tacs()]. A rule of
#'   `type = "tac"` gives its advice as a catch (`TAC.` of [get_tacs()]),
#'   which the operating model converts to the fishing mortality that takes
#'   it. A rule of `type = "f"` gives its advice as an annual fishing
#'   mortality (`F.` of [get_tacs()]), which is applied directly; the realised
#'   catch is recorded as its TAC. A rule of `type = "escapement"` gives its
#'   advice as the total biomass to leave at the end of the advice period
#'   (`B.` of [get_tacs()]); the operating model fishes at the fishing
#'   mortality that leaves it (none if the stock is below it), at most at the
#'   annual F in `F.` (if given), and records the realised catch as its TAC.
#'
#' @param fun A function with the arguments `obs`, `tacs` and `pars`, see
#'   Details.
#' @param id Character string identifying the rule, in [run_mse()] results,
#'   summaries and plots. Has to be unique among the rules of one run.
#' @param type `"tac"` (default), `"f"` or `"escapement"`, see Details.
#'
#' @return The function with class `c("iamse.hcr", "hcr")` and the attributes `id` and
#'   `type`.
#'
#' @seealso [get_tacs()], [run_mse()], the article [Harvest control rules](https://tokami.github.io/iamse/articles/hcrs.html)
#'
#' @examples
#' ## advise the same catch every year
#' constTAC <- hcr(function(obs, tacs = NULL, pars = NULL)
#'                     get_tacs(tacs. = tacs, id. = "constTAC", TAC. = 1000,
#'                             obs. = obs),
#'                 id = "constTAC")
#' constTAC
#'
#' ## fish at half of Fmsy
#' halfFmsy <- hcr(function(obs, tacs = NULL, pars = NULL)
#'                     get_tacs(tacs. = tacs, id. = "halfFmsy",
#'                             F. = 0.5 * pars$fmsy, obs. = obs),
#'                 id = "halfFmsy", type = "f")
#'
#' ## evaluate both: set$hcr <- list(constTAC, halfFmsy)
#'
#' @export
hcr <- function(fun, id, type = c("tac", "f", "escapement")){
    type <- match.arg(type)
    if(!is.function(fun))
        stop("'fun' has to be a function(obs, tacs = NULL, pars = NULL).")
    if(!all(c("obs", "tacs", "pars") %in% names(formals(fun))))
        stop("An HCR has to be a function with the arguments obs, tacs and ",
             "pars: function(obs, tacs = NULL, pars = NULL).")
    if(missing(id) || !is.character(id) || length(id) != 1 || is.na(id) ||
       !nzchar(id))
        stop("'id' has to be a single, non-empty character string.")
    attr(fun, "id") <- id
    attr(fun, "type") <- type
    ## "iamse.hcr" first: stockassessment (SAM) registers its own print.hcr
    class(fun) <- unique(c("iamse.hcr", "hcr", class(fun)))
    fun
}


#' @rdname hcr
#' @param x An object.
#' @export
is_hcr <- function(x) inherits(x, "hcr")


#' @rdname hcr
#' @param ... Not used.
#' @export
print.iamse.hcr <- function(x, ...){
    type <- attr(x, "type")
    cat("<HCR> ", attr(x, "id"), " (",
        switch(if(is.null(type)) "tac" else type,
               f = "advice as fishing mortality",
               escapement = "advice as escapement biomass",
               "advice as catch"), ")\n", sep = "")
    invisible(x)
}

## rules created before the class "iamse.hcr" existed
#' @rdname hcr
#' @export
print.hcr <- function(x, ...) print.iamse.hcr(x, ...)


#' Identifiers of harvest control rules
#'
#' @description Returns the identifiers of the rules in `set$hcr`, for labels
#'   and to select results.
#'
#' @param x An HCR created with [hcr()] or a `def_hcr_*()` function, a list of
#'   them (e.g. `set$hcr`), or a character vector of identifiers.
#'
#' @return A character vector of identifiers.
#'
#' @export
hcr_ids <- function(x){
    if(is.null(x)) return(character(0))
    if(is.character(x)) return(x)
    if(is.function(x)) x <- list(x)
    vapply(x, function(h){
        if(is.character(h)) return(h)
        id <- attr(h, "id")
        if(is.null(id)) stop("An HCR without an 'id' attribute.")
        as.character(id)
    }, character(1), USE.NAMES = FALSE)
}


#' Normalise set$hcr to a named list of HCRs
#'
#' @description Accepts an HCR, a list of HCRs or, for scripts written for
#'   earlier versions, the names of HCR functions in the global environment.
#'
#' @param x `set$hcr`
#' @param envir where to look up HCRs given by name
#' @return A list of HCRs, named by their identifiers.
#' @keywords internal
as_hcr_list <- function(x, envir = globalenv()){
    if(is.null(x) || length(x) == 0)
        stop("Please define at least one HCR in set$hcr, e.g. ",
             "set$hcr <- list(def_hcr_ref(set. = set)).")
    if(is.function(x)) x <- list(x)
    if(is.character(x)) x <- as.list(x)
    if(!is.list(x)) stop("set$hcr has to be a list of HCRs.")
    byname <- character(0)
    out <- lapply(x, function(h){
        if(is.character(h)){
            if(length(h) != 1 || is.na(h) || !nzchar(h))
                stop("set$hcr contains an empty HCR name.")
            if(!exists(h, envir = envir, mode = "function"))
                stop("HCR '", h, "' not found. The def_hcr_*() functions ",
                     "return the HCR instead of storing it in the global ",
                     "environment; pass it on directly, e.g. ",
                     "set$hcr <- list(def_hcr_ref(set. = set)).",
                     call. = FALSE)
            byname <<- c(byname, h)
            fun <- get(h, envir = envir, mode = "function")
            if(!is_hcr(fun)){
                id <- attr(fun, "id")
                fun <- hcr(fun, id = if(is.null(id)) h else as.character(id),
                           type = if(is.null(attr(fun, "type"))) "tac" else
                                      attr(fun, "type"))
            }
            return(fun)
        }
        if(!is.function(h)) stop("set$hcr contains an element that is not an HCR.")
        if(!is_hcr(h)){
            id <- attr(h, "id")
            if(is.null(id))
                stop("set$hcr contains a function without an 'id'. Create ",
                     "HCRs with hcr() or the def_hcr_*() functions.")
            h <- hcr(h, id = as.character(id),
                     type = if(is.null(attr(h, "type"))) "tac" else attr(h, "type"))
        }
        h
    })
    if(length(byname))
        message("Looking up HCR(s) by name (", paste(byname, collapse = ", "),
                "). This is deprecated: put the HCRs themselves into set$hcr.")
    ids <- hcr_ids(out)
    if(anyDuplicated(ids))
        stop("set$hcr contains duplicated HCR ids: ",
             paste(unique(ids[duplicated(ids)]), collapse = ", "), ".")
    names(out) <- ids
    out
}


#' Finish an HCR created by a def_hcr_*() function
#'
#' @description Forces the arguments the rule was defined with (so that it
#'   does not depend on objects that change later), drops the settings list
#'   from the rule's environment (it can be large, e.g. with `set$errs`), and,
#'   for scripts written for earlier versions, assigns the rule to `env`.
#'
#' @param fun the rule function
#' @param id identifier
#' @param type "tac", "f" or "escapement"
#' @param env `NULL` or an environment to assign the rule to
#' @param drop names of objects to remove from the rule's environments
#' @return the HCR
#' @keywords internal
new_hcr <- function(fun, id, type = "tac", env = NULL, drop = c("set.", "template")){
    e <- environment(fun)
    while(!identical(e, globalenv()) && !identical(e, emptyenv()) &&
          !isNamespace(e) && !identical(e, baseenv())){
        nms <- ls(e, all.names = TRUE)
        ## force promises (lazy arguments) before anything is dropped
        invisible(mget(nms, envir = e))
        rm(list = intersect(drop, nms), envir = e)
        e <- parent.env(e)
    }
    h <- hcr(fun, id = id, type = type)
    if(!is.null(env)) assign(id, h, envir = env)
    h
}


#' Resolve the fallback rule of an assessment-based HCR
#'
#' @param nonconvHCR `NULL` (constant catch with the defaults of
#'   [def_hcr_conscat()]), an HCR, or the name of an HCR function in the
#'   global environment
#' @param set. settings list
#' @return an HCR
#' @keywords internal
resolve_fallback <- function(nonconvHCR, set.){
    if(is.null(nonconvHCR))
        return(def_hcr_conscat(set. = set.))
    if(is.character(nonconvHCR)){
        if(length(nonconvHCR) == 1 && nonconvHCR == "conscat" &&
           !exists("conscat", envir = globalenv(), mode = "function"))
            return(def_hcr_conscat(set. = set.))
        if(!exists(nonconvHCR[1], envir = globalenv(), mode = "function"))
            stop("The fallback HCR '", nonconvHCR[1], "' was not found. Pass ",
                 "the HCR itself, e.g. nonconvHCR = def_hcr_conscat(set. = set).")
        nonconvHCR <- get(nonconvHCR[1], envir = globalenv(), mode = "function")
    }
    if(!is.function(nonconvHCR))
        stop("'nonconvHCR' has to be an HCR, e.g. def_hcr_conscat(set. = set).")
    nonconvHCR
}
