## Harvest control rule based on a SAM assessment (stockassessment).

#' Define a SAM-based harvest control rule
#'
#' @description `def_hcr_sam()` defines a rule that fits the state-space
#'   assessment model SAM (package `stockassessment`) with its default
#'   configuration to the catch and index observations at age, and advises
#'   the catch of the short-term forecast at status quo fishing mortality.
#'   If the fit or the forecast fails, the fallback rule `nonconvHCR` gives
#'   the advice and the replicate is marked as not converged.
#'
#' @param id Name/ID of HCR. Default: "sam"
#' @param nonconvHCR HCR used when the assessment fails, e.g.
#'   `def_hcr_conscat(set. = set)`. `NULL` (default) uses the constant-catch
#'   rule of [def_hcr_conscat()] with its defaults. The name of an HCR function
#'   in the global environment is accepted from earlier versions.
#' @param silent Logical; passed to `stockassessment::sam.fit()`. Default
#'   `TRUE`.
#' @param verbose Logical; print a message when the assessment fails.
#'   Default `FALSE`.
#' @param env Deprecated. If an environment, the rule is also assigned there
#'   under its identifier, as in earlier versions. Default `NULL`.
#'
#' @return The HCR, see [hcr()]. Put it into `set$hcr`, e.g.
#'   `set$hcr <- list(def_hcr_ref(set. = set), def_hcr_sam())`.
#'
#' @note Needs the package `stockassessment` (not on CRAN, see
#'   <https://github.com/fishfollower/SAM>).
#'
#' @export
#'
def_hcr_sam <- function(id = "sam",
                        nonconvHCR = NULL,
                        silent = TRUE,
                        verbose = FALSE,
                        env = NULL
                        ){


    ## resolved now, so that the fallback travels with the rule
    nonconvHCR <- resolve_fallback(nonconvHCR, check_set())
    fun <- function(obs, tacs = NULL, pars=NULL){
    silent <- silent
    verbose <- verbose
    func <- nonconvHCR

    ## setup SAM data
    dat <- stockassessment::setup.sam.data(surveys = obs$obsIA,
                                           residual.fleet = obs$obsCA,
                                           prop.mature = obs$propMature,
                                           stock.mean.weight = obs$WAAs,
                                           catch.mean.weight = obs$WAAc,
                                           dis.mean.weight = obs$WAAc,
                                           land.mean.weight = obs$WAAc,
                                           prop.f = obs$propFemale,
                                           prop.m = obs$propFemale,
                                           natural.mortality = obs$obsMAA,
                                           land.frac = obs$landFrac)

    ## configurations
    conf <- stockassessment::defcon(dat)

    ## starting values
    par <- stockassessment::defpar(dat, conf)

    ## fit SAM (to make faster re-code sam.fit)
    fit <- try(stockassessment::sam.fit(dat, conf, par, ignore.parm.uncertainty = TRUE,
                                        rel.tol = 1e-6,
                                        silent=silent),
               silent=TRUE)

    if(inherits(fit, "try-error")){
        if(verbose) cat("Error in model fitting.\n")
        tacs <- func(obs, tacs=tacs, pars=pars)
        tacs$conv[nrow(tacs)] <- FALSE
        return(tacs)
    }else{
        ## reference levels (using simEQ)
        ## estimating fval
        ## fval = Fmsy based on simEQ

        ## sam forecast given Fval
        fore <- try(stockassessment::forecast(fit, fval = c(1,1)), silent = TRUE)

        if(inherits(fore, "try-error")){
            if(verbose) cat("Error in model fitting.\n")
            tacs <- func(obs, tacs=tacs, pars=pars)
            tacs$conv[nrow(tacs)] <- FALSE
            return(tacs)

        }else{

            ## predicted catches
            shorttab <- attr(fore,"shorttab")
            tac <- shorttab[4,2]

            ## plots

            ## write output object
            tacs <- get_tacs(tacs.=tacs, id.=id, TAC.=tac, obs.=obs)
            tacs$conv[nrow(tacs)] <- TRUE
            return(tacs)
        }
    }
}

    new_hcr(fun, id = id, type = "tac", env = env)
}
