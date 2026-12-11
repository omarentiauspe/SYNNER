#' Create TNT Matrix and Tree Files
#'
#' This function takes character data and a phylogenetic tree and writes them
#' into two separate files formatted for the TNT phylogenetic software.
#'
#' @param char_data A data frame or matrix where the first column contains species names and the second column contains character strings in TNT format. Can also be a file path to a TNT or Phylip matrix file.
#' @param tree A phylogenetic tree either as a `phylo` object (from the `ape` package) or a Newick string.
#' @param output_matrix_file Optional. File path where the TNT character matrix will be written. If `NULL`, the file is not written.
#' @param output_tree_file Optional. File path where the TNT tree (Newick format with TNT formatting) will be written. If `NULL`, the file is not written.
#' @param outgroup Optional taxon name. The tree is re-rooted on it and its matrix row is written first (TNT's outgroup).
#' @param format Character string indicating the input format. Either "tnt" (default) or "phylip". If `char_data` is a file path, this parameter determines how to read it.
#'
#' @return A list with two elements: \code{char_block} (character matrix in TNT format) and \code{tree_block} (tree block in TNT format).
#'
#' @details This function includes internal validation to ensure that all taxa have the same number of characters, including polymorphic characters enclosed in square brackets (e.g., \code{[01]}).
#' 
#' For Phylip format input, the first line (header with number of terminals and characters) is automatically ignored.
#'
#' @importFrom ape write.tree
#' 
#' @examples
#' \dontrun{
#' # From data frame
#' char_data <- read.table("matrix.txt", stringsAsFactors = FALSE) 
#' tree <- read.tree("tree.tre")
#' result <- create_tnt_files(char_data, tree, "matrix.tnt", "tree.tnt")
#' 
#' # From Phylip file
#' result <- create_tnt_files("matrix.phy", tree, "matrix.tnt", "tree.tnt", format = "phylip")
#'  }
#'  
#' @export
#' 
#' 
create_tnt_files <- function(char_data, tree, output_matrix_file = NULL, output_tree_file = NULL, format = "tnt",
                             outgroup = NULL) {
  # Internal function to count TNT characters
  count_tnt_chars <- function(x) {
    chars <- 0
    i <- 1
    while (i <= nchar(x)) {
      char <- substr(x, i, i)
      if (char == "[") {
        end <- regexpr("\\]", substr(x, i, nchar(x))) + i - 1
        if (end == i - 1) stop("Unclosed polymorphism at position ", i)
        i <- end + 1
      } else {
        i <- i + 1
      }
      chars <- chars + 1
    }
    return(chars)
  }
  
  # Read file if char_data is a file path
  if (is.character(char_data) && length(char_data) == 1 && file.exists(char_data)) {
    # Taxon rows only: size header and TNT command lines are removed by the same
    # exact-command-word filter used by read_morpho_matrix() (so "Procyon" is kept)
    rows <- .read_matrix_rows(char_data)
    species_names <- rows$taxa
    full_characters <- rows$seqs

  } else if (is.data.frame(char_data) || is.matrix(char_data)) {
    # Extract species names and character data from data frame/matrix
    species_names <- char_data[, 1]
    full_characters <- char_data[, 2]
  } else {
    stop("Character data must be a data frame, matrix, or a valid file path")
  }
  
  # Get tree in Newick format if it's not already
  if (class(tree)[1] == "phylo") {
    tree_newick <- write.tree(tree)
  } else if (is.character(tree)) {
    tree_newick <- tree
  } else {
    stop("Tree must be a phylo object or a Newick string")
  }
  
  # Optional outgroup: re-root the tree on it and move its row to the first position,
  # because TNT uses the first taxon of the matrix as the outgroup
  if (!is.null(outgroup) && length(outgroup) && nzchar(outgroup[1])) {
    outgroup <- outgroup[1]
    idx <- match(outgroup, species_names)
    if (is.na(idx)) stop("Outgroup '", outgroup, "' not found in the matrix.")
    tr_og <- if (class(tree)[1] == "phylo") tree else ape::read.tree(text = tree_newick)
    tree_newick <- write.tree(set_outgroup(tr_og, outgroup))
    ord <- c(idx, setdiff(seq_along(species_names), idx))
    species_names <- species_names[ord]
    full_characters <- full_characters[ord]
  }

  # Process character matrix
  n_taxa <- length(species_names)
  n_chars <- count_tnt_chars(full_characters[1])
  
  # Validate all rows match this count
  lengths_all <- sapply(full_characters, count_tnt_chars)
  if (length(unique(lengths_all)) != 1) {
    stop("❌ Not all rows have the same number of TNT characters. Please fix malformed input.")
  }
  
  # Build TNT character block
  char_block <- c("xread", paste(n_chars, n_taxa), "")
  for (i in seq_len(n_taxa)) {
    char_block <- c(char_block, paste(species_names[i], full_characters[i]))
  }
  char_block <- c(char_block, "", ";", "proc /;", "comments 0", ";")
  
  # Build TNT tree block
  newick_tnt <- gsub(",", " ", tree_newick)
  tree_block <- c("tread", newick_tnt, ";", "proc /", ";")
  
  # Write files if paths provided
  if (!is.null(output_matrix_file)) {
    writeLines(char_block, output_matrix_file)
  }
  
  if (!is.null(output_tree_file)) {
    writeLines(tree_block, output_tree_file)
  }
  
  # Return results regardless
  return(list(
    char_block = char_block,
    tree_block = tree_block
  ))
}