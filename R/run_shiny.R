#' Run the SYNNER Shiny App
#'
#' Launches the SYNNER interactive Shiny interface.
#'
#' \code{shiny::runApp()} switches the working directory to the app folder while the
#' app runs. To keep the directory you called \code{run_shiny()} from, it is captured
#' first and handed to the app with \code{shiny::shinyOptions(initial_wd = getwd())}.
#' It is the default working directory of every step, and the target of the
#' "Use R Working Directory" buttons.
#'
#' @param initial_wd Directory the app starts in. Default: the current R working directory.
#' @export
run_shiny <- function(initial_wd = getwd()) {
  app_file <- system.file("shiny", "app.R", package = "SYNNER")
  if (app_file == "") {
    stop("Could not find app.R. Try reinstalling SYNNER.", call. = FALSE)
  }
  initial_wd <- normalizePath(initial_wd, mustWork = FALSE)
  shiny::shinyOptions(initial_wd = initial_wd)
  old <- options(SYNNER.initial_wd = initial_wd)   # fallback if shinyOptions() is reset
  on.exit(options(old), add = TRUE)
  shiny::runApp(app_file, display.mode = "normal")
}
