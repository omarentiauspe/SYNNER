#' Parse Synapomorphies from a TNT Log File
#'
#' Extracts and organizes synapomorphy information from the output of a TNT analysis,
#' specifically the section "Synapomorphies common to 1 trees".
#'
#' @param filepath Character string. Full path to a TNT log file (e.g., `SYNNER-LOG.txt`).
#'
#' @return A tibble with the following columns:
#' \describe{
#'   \item{Species}{The taxon or group name associated with each synapomorphy.}
#'   \item{Character}{The character number.}
#'   \item{State_From}{The original character state.}
#'   \item{State_To}{The derived character state (synapomorphic change).}
#' }
#'
#' @details This function searches for the synapomorphy block in a TNT log file
#' between the lines matching "Synapomorphies common to 1 trees" and "Naked is OFF".
#' It extracts each character transformation associated with each species and parses it
#' into structured columns.
#'
#' Requires the \pkg{tidyverse} package.
#'
#' @examples
#' \dontrun{
#' # Set the file path
#' file_path <- "~/Documents/programs/R/new_proj/SYNNER_alpha_6/SYNNER-LOG.txt"
#'
#' # Parse synapomorphies
#' synapomorphy_df <- parse_synapomorphies(file_path)
#'
#' # View the result
#' print(synapomorphy_df)
#' }
#'
#' @export
#' 

parse_synapomorphies <- function(filepath) {
  # Read the file
  lines <- readLines(filepath, warn = FALSE)
  
  # Find the block
  start_line <- grep("Synapomorphies common to 1 trees", lines)
  end_line <- grep("Naked is OFF", lines)
  
  if (length(start_line) == 0 || length(end_line) == 0) {
    stop("Could not find required sections in the file.")
  }
  
  relevant_lines <- lines[(start_line + 1):(end_line - 1)]
  relevant_lines <- trimws(relevant_lines)
  
  # Initialize
  current_species <- NA
  results <- list()
  
  # Parse line by line
  for (line in relevant_lines) {
    if (grepl(":$", line) && !grepl("All trees:", line)) {
      current_species <- gsub(" :", "", line)
    } else if (grepl("Char\\.", line)) {
      results[[length(results) + 1]] <- list(Species = current_species, Line = line)
    }
  }
  
  # Convert to dataframe

  
  df <- tibble::tibble(
    Species = sapply(results, `[[`, "Species"),
    Line = sapply(results, `[[`, "Line")
  ) %>%
    tidyr::extract(Line, into = c("Character", "State_From", "State_To"), 
            regex = "Char\\. (\\d+): (\\d+) --> (\\d+)", convert = TRUE)
  
  return(df)
}
