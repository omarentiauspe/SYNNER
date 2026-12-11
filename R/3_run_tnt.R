#' Run a TNT Script from R
#'
#' Executes a TNT (Tree analysis using New Technology) script using a system call.
#'
#' @param tnt_path Character string. Full path to the TNT executable.
#' @param script_file Character string. Name of the TNT script file to run.
#' @param working_dir Character string. Working directory where the script file is located. Defaults to the current working directory.
#'
#' @return The exit status of the system call. Returns 0 if the command ran successfully.
#'
#' @details
#' This function constructs and executes a system command to run a TNT script using the \code{proc} command. Ensure that:
#' \itemize{
#'   \item The TNT executable is correctly specified and marked as executable.
#'   \item The TNT script file (e.g., \code{SYNNER.tnt}) exists in the working directory.
#' }
#'
#' @examples
#' \dontrun{
#' # Define TNT path and script file
#' tnt_path <- "/home/omarneto/Documents/programs/TNT/tnt-linux/TNT-bin/tnt"
#' working_dir <- path.expand("~/Documents/programs/R/new_proj/SYNNER_alpha_6")
#' script_file <- "SYNNER.tnt"
#'
#' # Run TNT
#' run_tnt(tnt_path, script_file, working_dir)
#' }
#'
#' @export

run_tnt <- function(tnt_path, script_file, working_dir = NULL) {
  # Determine working directory
  if (is.null(working_dir)) {
    if (!is.null(getShinyOption("initial_wd"))) {
      working_dir <- getShinyOption("initial_wd")
    } else {
      working_dir <- getwd()
    }
  }
  
  # Normalize paths
  working_dir <- normalizePath(working_dir, mustWork = TRUE)
  full_script_path <- normalizePath(file.path(working_dir, script_file), mustWork = TRUE)
  
  # Save current R wd to restore later
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  
  # Temporarily set wd so TNT sees relative files correctly
  setwd(working_dir)
  
  # Run TNT command
  command <- paste(shQuote(tnt_path), "proc", shQuote(full_script_path))
  system(command)
}
