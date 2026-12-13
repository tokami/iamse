#' Example stock list for iamse
#'
#' Life-history parameters of three example stocks, for use with
#' [check.dat()]: `dat <- check.dat(stocklist$mlh)`.
#'
#' @format A named list of three stocks, each a list of parameters:
#' \describe{
#'   \item{flh}{fast life history}
#'   \item{mlh}{medium life history (pollack, *Pollachius pollachius*)}
#'   \item{slh}{slow life history}
#' }
#' The parameters read by [check.dat()] are `Linf` and `K` (von Bertalanffy
#' growth, cm and 1/year), `amax` (maximum age), `M` (natural mortality),
#' `Lm50`, `Lm95` (length at 50% and 95% maturity, also used for gear
#' selectivity, as no `Ls50`/`Ls95` are given), `lwa`, `lwb` (length-weight
#' relationship), `h` (steepness), `pzbm`, `q`, `ny`, `binwidth` and `CVlen`.
#' `R0` is not given and defaults to `1e6` (`logR0`). The other components,
#' including duplicates such as `linf`, `k` and `a0`, are kept from the source
#' of the table and are not used by iamse.
#'
#' `M` is the average natural mortality of the adults; [check.dat()] scales
#' Gislason's size-dependent natural mortality to it, so younger fish have a
#' higher M.
#'
#' The maturity lengths `Lm50`, `Lm95` of `slh` (52.7 and 57.4 cm) exceeded
#' its `Linf` (28.7 cm), so no fish ever matured; they have been replaced by
#' the table's `L50`, `L95` (16.3 and 20.7 cm).
#'
#' @usage data(stocklist)
#' @keywords datasets
"stocklist"
