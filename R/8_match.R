#' Get all descendants of a node in a phylogenetic tree
#'
#' Recursively retrieves descendants (tip or all nodes) of a specified node.
#'
#' @param tree A phylo object.
#' @param node Node number in the tree to find descendants of.
#' @param only_tips Logical; if TRUE, only return tip descendants, else all descendants.
#'
#' @return Integer vector of descendant node numbers.
#' @export

get_descendants <- function(tree, node, only_tips = FALSE) {
  descendants <- which(tree$edge[,1] == node)

  if (only_tips) {
    n_tips <- length(tree$tip.label)
    result <- tree$edge[descendants, 2][tree$edge[descendants, 2] <= n_tips]

    for (desc in tree$edge[descendants, 2][tree$edge[descendants, 2] > n_tips]) {
      result <- c(result, get_descendants(tree, desc, only_tips = TRUE))
    }
    return(result)
  } else {
    result <- tree$edge[descendants, 2]
    for (desc in result[result > length(tree$tip.label)]) {
      result <- c(result, get_descendants(tree, desc))
    }
    return(result)
  }
}

#' Compare nodes between two phylogenetic trees
#'
#' Creates a table matching internal nodes between two trees based on shared tip descendants.
#'
#' @param tree_ml A phylo object representing the maximum likelihood tree.
#' @param tree_tnt A phylo object representing the TnT tree.
#'
#' @return A data.frame with matching node info, descendant tips, and root status.
#'
#' @importFrom ape read.tree
#' @importFrom dplyr arrange
#' @export
#' @examples
#'
#' \dontrun{
#' library(ape)
#' tree_ml <- read.tree("tree.tre")
#' tree_tnt <- read.tree("OUTPUT_TREE.tre")
#' node_table <- compare_tree_nodes(tree_ml, tree_tnt)
#' print(node_table)
#' }
#'

compare_tree_nodes <- function(tree_ml, tree_tnt) {
  library(ape)
  library(dplyr)

  n_tips_ml <- length(tree_ml$tip.label)
  n_tips_tnt <- length(tree_tnt$tip.label)

  result_df <- data.frame(
    ml_node_id = integer(),
    tnt_node_id = integer(),
    tnt_node_label = character(),
    n_descendants = integer(),
    descendants = character(),
    is_root = logical(),
    stringsAsFactors = FALSE
  )

  get_tip_descendants_string <- function(tree, node) {
    descendants <- get_descendants(tree, node, only_tips = TRUE)
    descendant_labels <- tree$tip.label[descendants]
    paste(descendant_labels, collapse = ", ")
  }

  is_root_node <- function(tree, node) {
    !node %in% tree$edge[,2]
  }

  root_candidates_ml <- which(!((n_tips_ml+1):(n_tips_ml+tree_ml$Nnode)) %in% tree_ml$edge[,2])
  root_ml <- n_tips_ml + root_candidates_ml[1]

  root_candidates_tnt <- which(!((n_tips_tnt+1):(n_tips_tnt+tree_tnt$Nnode)) %in% tree_tnt$edge[,2])
  root_tnt <- n_tips_tnt + root_candidates_tnt[1]

  root_tnt_label <- tree_tnt$node.label[root_tnt - n_tips_tnt]

  for (i in 1:tree_ml$Nnode) {
    node_id_ml <- n_tips_ml + i
    descendants_ml <- get_descendants(tree_ml, node_id_ml, only_tips = TRUE)
    descendants_ml_set <- sort(descendants_ml)

    is_root <- is_root_node(tree_ml, node_id_ml)

    matching_tnt_node <- NA
    matching_tnt_label <- NA

    if (is_root) {
      matching_tnt_node <- root_tnt
      matching_tnt_label <- root_tnt_label
    } else {
      for (j in 1:tree_tnt$Nnode) {
        node_id_tnt <- n_tips_tnt + j
        if (is_root_node(tree_tnt, node_id_tnt)) next

        descendants_tnt <- get_descendants(tree_tnt, node_id_tnt, only_tips = TRUE)
        tip_map <- match(tree_tnt$tip.label[descendants_tnt], tree_ml$tip.label)
        descendants_tnt_mapped <- sort(tip_map)

        if (length(descendants_ml_set) == length(descendants_tnt_mapped) &&
            all(descendants_ml_set == descendants_tnt_mapped)) {
          matching_tnt_node <- node_id_tnt
          matching_tnt_label <- tree_tnt$node.label[j]
          break
        }
      }
    }

    result_df <- rbind(result_df, data.frame(
      ml_node_id = node_id_ml,
      tnt_node_id = matching_tnt_node,
      tnt_node_label = matching_tnt_label,
      n_descendants = length(descendants_ml_set),
      descendants = get_tip_descendants_string(tree_ml, node_id_ml),
      is_root = is_root,
      stringsAsFactors = FALSE
    ))
  }

  result_df <- result_df %>% arrange(n_descendants)

  result_df$tnt_newick_id <- NA
  for(i in 1:nrow(result_df)) {
    if(!is.na(result_df$tnt_node_label[i])) {
      result_df$tnt_newick_id[i] <- result_df$tnt_node_label[i]
    }
  }

  cat("Summary of TnT node labels:\n")
  if(!is.null(tree_tnt$node.label)) {
    node_labels <- data.frame(
      node_id = (n_tips_tnt + 1):(n_tips_tnt + tree_tnt$Nnode),
      label = tree_tnt$node.label,
      stringsAsFactors = FALSE
    )
    print(node_labels)
    cat("\n")
  } else {
    cat("No node labels found in tree_tnt\n\n")
  }

  return(result_df)
}

#' Transfer node labels from one tree to another based on node mapping
#'
#' Copies node labels from the TnT tree to the ML tree for matched nodes.
#'
#' @param tree_ml A phylo object (ML tree).
#' @param node_mapping Data frame from \code{compare_tree_nodes()} with node correspondences.
#'
#' @return A phylo object (ML tree) with transferred node labels.
#' @export
#'
#' @examples
#' \dontrun{
#' tree_ml <- read.tree("tree.tre")
#' tree_tnt <- read.tree("OUTPUT_TREE.tre")
#' node_table <- compare_tree_nodes(tree_ml, tree_tnt)
#' tree_ml_with_labels <- transfer_node_labels(tree_ml, node_table)
#' plot(tree_ml_with_labels, show.node.label = TRUE)
#' }
transfer_node_labels <- function(tree_ml, node_mapping) {
  tree_result <- tree_ml

  if (is.null(tree_result$node.label)) {
    tree_result$node.label <- rep("", tree_result$Nnode)
  }

  for (i in 1:nrow(node_mapping)) {
    ml_node_index <- node_mapping$ml_node_id[i] - length(tree_ml$tip.label)
    if (ml_node_index > 0 && ml_node_index <= tree_ml$Nnode) {
      if (!is.na(node_mapping$tnt_newick_id[i])) {
        tree_result$node.label[ml_node_index] <- node_mapping$tnt_newick_id[i]
      }
    }
  }

  tree_result
}
