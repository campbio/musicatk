#' Starts the musicatk interactive Shiny app
#'
#' The musicatk Shiny app allows users
#' to perform mutational signature analysis using an interative graphical user
#' interface (GUI)
#'
#' @param include_version Include the version number in the header.
#' Default \code{TRUE}.
#' @param theme The theme to use for the GUI. Default \code{"yeti"}.
#'
#' @return The shiny app will open. No data will be returned.
#' @export
#' @examples
#' \dontrun{
#' # Start the app
#' musicatk()
#' }
musicatk <- function(include_version = TRUE, theme = "yeti") {
  app_dir <- system.file("shiny", package = "musicatk")
  shiny::shinyOptions(include_version = include_version)
  shiny::shinyOptions(theme = theme)
  shiny::runApp(app_dir, display.mode = "normal")
}

# Compiled code: the MOTIVE Stan model (inst/stan/motive.stan), built by
# rstantools when the package is installed (ADR 0007)
#' @useDynLib musicatk, .registration = TRUE
#' @import Rcpp
#' @importFrom methods new
#' @importFrom rstan sampling vb
#' @importFrom rstantools rstan_config
#' @importFrom RcppParallel RcppParallelLibs
NULL
