#' Clean Tagged Tree from Nexus File
#'
#' Extracts and writes only the relevant part of a Nexus file between the
#' \code{tagged_tree} and \code{tnt_1} trees, removing unnecessary headers or TNT-specific content.
#'
#' @param input_file A character string specifying the input Nexus file. Default is \code{"OUTPUT.nex"}.
#' @param output_file A character string specifying the output file name. Default is \code{"OUTPUT_mod.tre"}.
#'
#' @note TNT writes \code{OUTPUT.nex} without a final newline. This is harmless and expected,
#'   so the "incomplete final line" warning of \code{readLines()} is suppressed.
#'
#' @return This function does not return a value. It writes the cleaned tree lines to a new file.
#'
#' @details This is helpful when parsing TNT-generated Nexus files containing multiple tree blocks.
#' It isolates the tree block associated with the tagged tree and excludes other blocks such as \code{tnt_1}.
#'
#' @examples
#' \dontrun{
#' clean_tagged_tree("OUTPUT.nex", "OUTPUT_mod.tre")
#' }
#'
#' @export

clean_tagged_tree <- function(input_file = "OUTPUT.nex", output_file = "OUTPUT_mod.tre") {
  # Read the file
  lines <- readLines(input_file, warn = FALSE)   # TNT's OUTPUT.nex has no final newline: expected, so no warning
  
  # Find line indices
  start_tagged <- grep("^tree tagged_tree = \\[&U\\]", lines)
  start_tnt <- grep("^tree tnt_1 = \\[&U\\]", lines)
  
  # Extract lines between 'tagged_tree' and just before 'tnt_1'
  if (length(start_tagged) == 0 || length(start_tnt) == 0) {
    stop("Could not find required tree tags in file.")
  }
  
  cleaned_lines <- lines[(start_tagged + 1):(start_tnt - 1)]  # skip the tagged_tree line
  
  # Write to new file
  writeLines(cleaned_lines, output_file)
}
