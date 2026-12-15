#' CUBpanel: panel CUB models with shelter for repeated ordinal ratings
#'
#' The main entry points are \code{\link{cub_prepare}},
#' \code{\link{cubpanel_analyse}}, \code{\link{cubpanel_report}} and
#' \code{\link{cub_draw}}; \code{\link{cubpanel_app}} opens the graphical
#' interface.
#'
#' @keywords internal
#' @importFrom grDevices grey
#' @importFrom stats coef logLik nobs vcov
"_PACKAGE"

#' Launch the graphical interface
#'
#' Opens a shiny application that calls exactly the same functions as the
#' command line, so both paths produce identical numbers.
#'
#' @param ... passed to \code{shiny::runApp}.
#' @return Called for its side effect.
#' @export
cubpanel_app <- function(...) {
  if (!requireNamespace("shiny", quietly = TRUE))
    stop("the interface requires the shiny package: install.packages(\"shiny\")")
  shiny::runApp(system.file("shiny", package = "CUBpanel"), ...)
}
