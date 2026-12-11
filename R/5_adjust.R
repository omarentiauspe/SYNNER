#' Adjust Node Labels in a Synapomorphy Data Frame
#'
#' Ensures that node labels such as "Node 1", "Node 2", etc., remain correctly formatted
#' and consistent in a data frame or tibble. The function identifies and standardizes
#' entries labeled as nodes while leaving species names unchanged.
#'
#' @param df A data frame or tibble with a column named \code{Species} containing species or node labels.
#'
#' @return A data frame with the \code{Species} column cleaned and node labels standardized as \code{"Node X"}.
#'
#' @details This function is useful for maintaining a consistent node naming convention
#' (e.g., "Node 1", "Node 2") in TNT or phylogenetic output that includes both species and node labels.
#' It does not alter species names.
#'
#' @examples
#' \dontrun{
#' # Assuming synapomorphy_df was generated using parse_synapomorphies()
#' adjusted_df <- adjust_node_numbers(synapomorphy_df)
#' print(adjusted_df)
#' }
#'
#' @export

adjust_node_numbers <- function(df) {
  # Convert tibble to data.frame if necessary
  df <- as.data.frame(df)
  
  # Ensure Species column is treated as character
  df$Species <- as.character(df$Species)
  
  # Create a new column for adjusted node numbers without modifying them
  adjusted_species <- sapply(df$Species, function(species) {
    if (grepl("Node", species)) {
      # Keep the node number as is
      node_num <- as.integer(gsub("Node (\\d+)", "\\1", species))
      return(paste("Node", node_num))
    } else {
      return(species)
    }
  })
  
  # Assign the unchanged species/node names back to the dataframe
  df$Species <- adjusted_species
  
  return(df)
}
