#' Parse, Annotate, and Export Phylogenetic Trees with Node and Tip Values
#'
#' These functions work together to parse a Newick tree string containing numeric values
#' for tips and internal nodes (e.g., bootstrap values), and optionally export a modified
#' tree in Newick format with these values preserved.
#'
#' @param tree_string A Newick tree string containing tip values and node values.
#' @param parsed_tree A list object returned by `parse_tree_with_values()`, including tree,
#'   tip values, node values, and tip names.
#' @param include_tip_values Logical; whether to include tip values in the exported Newick string.
#' @param input_file Path to the input file containing a tree string.
#' @param output_file Path to save the exported tree file. Default is `"processed_tree.tre"`.
#'
#' @return 
#' - `parse_tree_with_values()` returns a list containing:
#'   \itemize{
#'     \item \code{tree} - a phylo object
#'     \item \code{tip_values} - a named numeric vector of tip values
#'     \item \code{node_values} - a numeric vector of node values (in order)
#'     \item \code{tip_names} - a character vector of tip labels
#'   }
#' - `export_tree_with_values()` returns a Newick-format string with node (and optionally tip) values.
#' - `process_tree_file()` writes a processed tree file and returns the Newick string.
#'
#' @details
#' These tools are particularly useful when handling TNT output or similar tree formats where
#' bootstrap or posterior values are stored as node annotations, and tips have associated values.
#'
#' @examples
#' \dontrun{
#' # Read and process a tree file
#' process_tree_file("OUTPUT_mod.tre", "OUTPUT_TREE.tre", include_tip_values = TRUE)
#'
#' # Plot the resulting tree
#' library(ape)
#' tree <- read.tree("OUTPUT_TREE.tre")
#' plot(tree, main = "Phylogenetic Tree with Node Values")
#' nodelabels()  # Annotates nodes with labels (e.g., bootstrap values)
#' }
#'
#' @export
parse_tree_with_values <- function(tree_string) {
  original_string <- tree_string
  
  # Extract tip values
  tip_pattern <- "([A-Za-z_]+) ([0-9]+)"
  tip_matches <- gregexpr(tip_pattern, tree_string)
  tip_data <- regmatches(tree_string, tip_matches)[[1]]
  
  tip_names <- gsub(" [0-9]+$", "", tip_data)
  tip_values <- as.numeric(gsub("^[A-Za-z_]+ ", "", tip_data))
  tip_map <- setNames(tip_values, tip_names)
  
  clean_tree_string <- gsub("([A-Za-z_]+) ([0-9]+)", "\\1", tree_string)
  tree <- ape::read.tree(text = clean_tree_string)
  
  working_string <- gsub("([A-Za-z_]+) ([0-9]+)", "TIP", original_string)
  node_pattern <- "\\)([0-9]+)"
  all_node_matches <- gregexpr(node_pattern, working_string)
  all_node_values <- regmatches(working_string, all_node_matches)[[1]]
  node_values <- as.numeric(gsub("\\)", "", all_node_values))
  
  list(
    tree = tree,
    tip_values = tip_map,
    node_values = node_values,
    tip_names = tip_names
  )
}

#' @rdname parse_tree_with_values
#' @export
export_tree_with_values <- function(parsed_tree, include_tip_values = FALSE) {
  tree <- parsed_tree$tree
  tip_values <- parsed_tree$tip_values
  node_values <- parsed_tree$node_values
  
  newick_string <- ape::write.tree(tree)
  
  if (include_tip_values) {
    for (tip_name in names(tip_values)) {
      pattern <- paste0("\\b", tip_name, "\\b")
      replacement <- paste0(tip_name, " ", tip_values[tip_name])
      newick_string <- gsub(pattern, replacement, newick_string)
    }
  }
  
  if (grepl("\\)[0-9]+", newick_string)) {
    return(newick_string)
  } else {
    paren_count <- 0
    new_string <- ""
    i <- 1
    while (i <= nchar(newick_string)) {
      char <- substr(newick_string, i, i)
      new_string <- paste0(new_string, char)
      if (char == ")") {
        paren_count <- paren_count + 1
        if (paren_count <= length(node_values)) {
          new_string <- paste0(new_string, node_values[paren_count])
        }
      }
      i <- i + 1
    }
    return(new_string)
  }
}

#' @rdname parse_tree_with_values
#' @export
process_tree_file <- function(input_file, output_file = "processed_tree.tre", include_tip_values = FALSE) {
  tree_string <- readLines(input_file, warn = FALSE)
  parsed_tree <- parse_tree_with_values(tree_string)
  newick_output <- export_tree_with_values(parsed_tree, include_tip_values = include_tip_values)
  write(newick_output, file = output_file)
  
  cat("Tree processing complete.\n")
  cat("Input file:", input_file, "\n")
  cat("Output file:", output_file, "\n")
  cat("Tip values included:", include_tip_values, "\n")
  
  return(newick_output)
}
