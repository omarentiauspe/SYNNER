#!/usr/bin/env Rscript

#' Convert TNT Tree File to Newick Format
#'
#' This function reads a TNT (Tree analysis using New Technology) format tree file
#' and converts it to the standard Newick format. It processes tree structures by
#' replacing whitespace with commas and properly formatting parentheses to create
#' valid Newick strings.
#'
#' @param input_file Character string specifying the path to the input TNT file.
#'   The file should contain tree structures in TNT format with parentheses
#'   notation.
#' @param output_file Character string specifying the path where the converted
#'   Newick format tree file should be written.
#'
#' @return A character vector containing the converted tree(s) in Newick format.
#'   Each element represents one tree. The function also writes these trees to
#'   the specified output file and prints a summary message to the console.
#'
#' @details
#' The function performs the following operations:
#' \itemize{
#'   \item Reads the TNT file line by line
#'   \item Skips TNT command lines (tread, proc, quote, taxname, xread, nstates)
#'   \item Identifies tree structures by detecting lines containing parentheses
#'   \item Converts TNT format to Newick by:
#'     \itemize{
#'       \item Replacing whitespace sequences with commas
#'       \item Cleaning up double commas
#'       \item Removing commas after opening parentheses
#'       \item Removing commas before closing parentheses
#'       \item Adding a semicolon at the end of each tree
#'     }
#'   \item Writes all converted trees to the output file
#' }
#'
#' @note
#' \itemize{
#'   \item Empty lines and lines containing only semicolons or slashes are skipped
#'   \item The function assumes that tree structures are contained in lines with
#'     parentheses
#'   \item Multiple trees in a single TNT file are supported
#' }
#'
#' @examples
#' \dontrun{
#' # Convert a TNT tree file to Newick format
#' trees <- convert_tnt_to_newick("tree.tnt", "tree.tre")
#' 
#' # View the converted trees
#' print(trees)
#' }
#'
#' @seealso
#' \code{\link{readLines}}, \code{\link{writeLines}}
#'
#' @export
convert_tnt_to_newick <- function(input_file, output_file) {
  # Read the TNT file
  tnt_content <- readLines(input_file, warn = FALSE)
  
  # Initialize vector to store tree strings
  trees <- character()
  
  # Process each line
  for (line in tnt_content) {
    line <- trimws(line)
    
    # Skip empty lines
    if (!nzchar(line)) next
    
    # Skip command lines
    if (grepl("^(tread|proc|quote|taxname|xread|nstates)", line, ignore.case = TRUE)) next
    
    # Skip lines that are just semicolons or slashes
    if (line %in% c(";", "/", "proc /")) next
    
    # Process lines with tree structure (containing parentheses)
    if (grepl("\\(", line)) {
      # Remove trailing semicolon if present
      tree_line <- gsub(";$", "", line)
      
      # Convert TNT format to Newick by adding commas
      newick <- tree_line
      
      # Replace all whitespace sequences with a single comma
      # This handles all cases: ") taxon", ") )", "taxon taxon", "taxon )", "( taxon"
      newick <- gsub("\\s+", ",", newick)
      
      # Clean up any double commas that might have been created
      newick <- gsub(",+", ",", newick)
      
      # Remove comma after opening parenthesis: "(," -> "("
      newick <- gsub("\\(,", "(", newick)
      
      # Remove comma before closing parenthesis: ",)" -> ")"
      newick <- gsub(",\\)", ")", newick)
      
      # Add semicolon at the end
      newick <- paste0(newick, ";")
      trees <- c(trees, newick)
    }
  }
  
  # Write to output file
  writeLines(trees, output_file)
  cat("Converted", length(trees), "tree(s) from", input_file, "to", output_file, "\n")
  
  return(trees)
}

# Usage:
#convert_tnt_to_newick("tree.tnt", "tree.tre")