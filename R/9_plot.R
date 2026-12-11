#' Plot Phylogenetic Tree with Character State Changes (Synapomorphies)
#'
#' @description
#' Creates a phylogenetic tree visualization with character state changes
#' (synapomorphies) displayed as colored circles on branches. The function identifies
#' different types of character changes (autapomorphic, synapomorphic, homoplastic),
#' scales branch lengths based on the number of character changes, and exports a
#' detailed classification table to CSV.
#'
#' @param tree A phylogenetic tree object (class "phylo" from the ape package).
#' @param adjusted_df A data frame containing character state change information with
#'   columns: Character (numeric), State_From (character state code), State_To 
#'   (character state code), and a species/node identifier column.
#' @param species_col Character string specifying the column name in \code{adjusted_df}
#'   that contains species names or node identifiers. Default is "Species".
#' @param output_csv Character string. Filename for the CSV output containing character
#'   type classifications, including node numbers and terminal taxa. Default is 
#'   "character_types.csv".
#' @param branch_scaling_factor Numeric. Multiplier for adjusting branch lengths based
#'   on character count. Formula: new_length = original_length * (1 + count * factor).
#'   Default is 0.2.
#' @param plot_width Numeric. Width of the plot in inches for both screen and PDF output.
#'   Default is 10.
#' @param plot_height Numeric. Height of the plot in inches for both screen and PDF output.
#'   Default is 8.
#' @param pdf_output Character string or NULL. If provided, saves the plot as a PDF
#'   to this filename. If NULL, no PDF is generated. Default is NULL.
#' @param circle_size_factor Numeric. Scaling factor for circle radius representing
#'   character changes, relative to the x-axis range. Default is 0.012.
#' @param label_offset Numeric. Vertical offset multiplier for state labels relative
#'   to circle radius. Positive values move labels away from circles. Default is 1.5.
#' @param circle_text_size_factor Numeric. Multiplier for text size of character
#'   numbers displayed inside circles. Default is 1.0.
#' @param label_text_size_factor Numeric. Multiplier for text size of state labels
#'   (State_From and State_To) displayed above and below circles. Default is 1.0.
#' @param tip_label_size_factor Numeric. Multiplier for text size of tip labels
#'   (species names) on the tree. Default is 1.8.
#' @param ladderize Logical. If TRUE, ladderizes the tree (rotates nodes to create
#'   a more organized appearance with longer branches on top). Default is TRUE.
#' @param extract_node Optional node identifier (character or numeric) to extract a
#'   specific clade for plotting. Can be a node label, "Node N" format, or node number.
#'   Default is NULL (plot full tree).
#' @param show_legend Logical indicating whether to display a legend explaining the
#'   color coding and annotation system. Default is FALSE.
#' @param show_node_labels Logical. If TRUE, the internal node labels of \code{tree}
#'   (the numbers that \dQuote{Node k} in \code{adjusted_df} refers to) are written
#'   next to their nodes, as in the Step 5 tree preview of the TNT pipeline. If the
#'   tree has no node labels, the nodes are numbered 1..Nnode. Default is FALSE.
#' @param plot_title Character string used as the main title of the plot. Default is
#'   \code{"Phylogenetic Tree with Character State Changes"}. Use \code{""} or
#'   \code{NULL} for no title.
#' @param title_size_factor Numeric. Multiplier for the title text size. Default is 1.0.
#' @param node_label_size_factor Numeric. Multiplier for the text size of node labels.
#'   Default is 1.0.
#'
#' @details
#' The function performs the following operations:
#' \enumerate{
#'   \item \strong{Character Classification}: Identifies homoplastic characters by
#'     counting identical state transitions across the tree
#'   \item \strong{Apomorphy Type Determination}: Classifies each character change into:
#'     \itemize{
#'       \item \emph{Autapomorphic}: Unique character changes occurring at terminal
#'         nodes (tips) or internal nodes with only one descendant
#'       \item \emph{Synapomorphic, unique}: Shared derived characters at internal
#'         nodes with multiple descendants, occurring only once in the tree
#'       \item \emph{Homoplastic, private}: Multiple changes of the same character
#'         within a clade, including reversions
#'       \item \emph{Homoplastic, non-private}: Independent origins of the same
#'         character state in different clades
#'     }
#'   \item \strong{Branch Length Adjustment}: Modifies branch lengths proportionally
#'     to the number of character changes, making character-rich branches visually longer
#'   \item \strong{Visualization}: Plots the tree with colored circles on branches,
#'     where each circle represents a character change
#'   \item \strong{Data Export}: Writes a comprehensive CSV file containing character
#'     classifications, node numbers, and terminal taxa information
#' }
#'
#' @section Node Identifier Format:
#' Node identifiers in \code{adjusted_df} can be specified as:
#' \itemize{
#'   \item \strong{Tip labels}: Exact matches to \code{tree$tip.label}
#'   \item \strong{"Node X" format}: Where X is a node number (e.g., "Node 15")
#'   \item \strong{Direct node labels}: Exact matches to \code{tree$node.label}
#' }
#'
#' @section Color Scheme:
#' Character changes are color-coded by type:
#' \itemize{
#'   \item \strong{Green (RGB: 0, 128, 0)}: Autapomorphic characters
#'   \item \strong{Orange (RGB: 255, 165, 0)}: Synapomorphic, unique characters
#'   \item \strong{Crimson (RGB: 220, 20, 60)}: Homoplastic, private characters
#'   \item \strong{Navy Blue (RGB: 25, 25, 112)}: Homoplastic, non-private characters
#'   \item \strong{Dark Gray}: Unknown/unclassified characters
#' }
#'
#' @section Circle Annotations:
#' Each circle displays:
#' \itemize{
#'   \item \strong{Inside circle}: Character number (white text)
#'   \item \strong{Above circle}: Previous state (State_From, regular font)
#'   \item \strong{Below circle}: New state (State_To, bold font)
#' }
#'
#' @section CSV Output:
#' The exported CSV contains the following columns:
#' \itemize{
#'   \item \code{Character}: Character number
#'   \item \code{State_From}: Previous character state
#'   \item \code{State_To}: New character state
#'   \item \code{type}: Basic classification ("synapomorphy" or "homoplastic")
#'   \item \code{count}: Number of times this state transition occurs
#'   \item \code{apomorphy_type}: Detailed classification (see Details section)
#'   \item \code{node_number}: Internal node number in the phylo object
#'   \item \code{terminals}: Comma-separated list of descendant tip labels
#' }
#'
#' @return
#' Invisibly returns a list with two elements:
#' \describe{
#'   \item{tree}{Modified phylogenetic tree object with adjusted branch lengths}
#'   \item{character_types}{Data frame containing character classifications
#'     (same as exported CSV)}
#' }
#'
#' @section Side Effects:
#' \itemize{
#'   \item Plots tree to the current graphics device (if one exists)
#'   \item Writes character classification table to CSV file
#'   \item If \code{pdf_output} is specified, creates a PDF file
#'   \item Modifies graphical parameters temporarily (restored on exit)
#' }
#'
#' @note
#' \itemize{
#'   \item The function requires the \code{ape} package for phylogenetic tree handling
#'   \item Branch lengths are modified in-place; original tree is not altered
#'   \item For trees without branch lengths, unit lengths are assigned automatically
#'   \item Multiple circles on the same branch are distributed evenly along the branch
#'   \item The legend is automatically positioned in the bottom-right corner
#' }
#'
#' @examples
#' \dontrun{
#' # Load required package
#' library(ape)
#'
#' # Create example tree with node labels
#' tree <- read.tree(text = "((A:0.1,B:0.2):0.15,(C:0.3,D:0.1):0.2);")
#' tree$node.label <- c("1", "2")
#'
#' # Create example character state change data
#' char_data <- data.frame(
#'   Species = c("A", "Node 1", "C", "D"),
#'   Character = c(1, 2, 1, 3),
#'   State_From = c(0, 0, 0, 1),
#'   State_To = c(1, 1, 1, 2),
#'   stringsAsFactors = FALSE
#' )
#'
#' # Plot with default settings
#' result <- plot_tree_with_synapomorphies(
#'   tree = tree,
#'   adjusted_df = char_data
#' )
#'
#' # Plot with custom settings and PDF output
#' result <- plot_tree_with_synapomorphies(
#'   tree = tree,
#'   adjusted_df = char_data,
#'   species_col = "Species",
#'   branch_scaling_factor = 0.45,
#'   plot_width = 20,
#'   plot_height = 20,
#'   circle_size_factor = 0.009,
#'   label_offset = 2,
#'   circle_text_size_factor = 1.5,
#'   label_text_size_factor = 1.5,
#'   tip_label_size_factor = 1.5,
#'   ladderize = TRUE,
#'   pdf_output = "phylogeny_with_characters.pdf"
#' )
#'
#' # Access results
#' modified_tree <- result$tree
#' character_info <- result$character_types
#'
#' # View character classifications
#' print(character_info)
#' }
#'
#' @seealso
#' \code{\link[ape]{plot.phylo}} for basic tree plotting,
#' \code{\link[ape]{extract.clade}} for clade extraction,
#' \code{\link[ape]{ladderize}} for tree ladderization
#'
#' @author Mille Sabords
#' @export

plot_tree_with_synapomorphies <- function(tree, adjusted_df, species_col = "Species",
                                          output_csv = "character_types.csv",
                                          branch_scaling_factor = 0.2,
                                          plot_width = 10, plot_height = 8,
                                          pdf_output = NULL,
                                          circle_size_factor = 0.012,
                                          label_offset = 1.5,
                                          circle_text_size_factor = 1.0,
                                          label_text_size_factor = 1.0,
                                          tip_label_size_factor = 1.8,
                                          ladderize = TRUE,
                                          extract_node = NULL,
                                          show_legend = FALSE,
                                          show_node_labels = FALSE,
                                          node_label_size_factor = 1.0,
                                          plot_title = "Phylogenetic Tree with Character State Changes",
                                          title_size_factor = 1.0)
{
  
  # ============================================================================
  # BLOCK 1: IDENTIFY HOMOPLASTIC CHARACTERS
  # ============================================================================
  
  adjusted_df$transition_key <- paste(adjusted_df$Character, adjusted_df$State_From, adjusted_df$State_To, sep = "_")
  
  transition_counts <- table(adjusted_df$transition_key)
  
  character_types <- data.frame(
    transition_key = names(transition_counts),
    count = as.numeric(transition_counts),
    type = ifelse(transition_counts > 1, "homoplastic", "synapomorphy"),
    stringsAsFactors = FALSE
  )
  
  character_types$Character <- as.numeric(gsub("^(\\d+)_.*$", "\\1", character_types$transition_key))
  character_types$State_From <- gsub("^\\d+_(\\d+)_\\d+$", "\\1", character_types$transition_key)
  character_types$State_To <- gsub("^\\d+_\\d+_(\\d+)$", "\\1", character_types$transition_key)
  
  adjusted_df$is_homoplastic <- adjusted_df$transition_key %in% character_types$transition_key[character_types$type == "homoplastic"]
  
  
  # ============================================================================
  # BLOCK 2: DEFINE HELPER FUNCTIONS
  # ============================================================================
  
  determine_apomorphy_type <- function(node_identifier, character_num, state_to, tree, adjusted_df, species_col) {
    n_tips <- length(tree$tip.label)
    node_pattern <- "^Node\\s+(\\d+)$"
    
    # Get node number
    node_num <- NA
    if (node_identifier %in% tree$tip.label) {
      node_num <- which(tree$tip.label == node_identifier)
    } else {
      if (grepl(node_pattern, node_identifier)) {
        node_number_text <- sub(node_pattern, "\\1", node_identifier)
        if (!is.null(tree$node.label) && node_number_text %in% tree$node.label) {
          label_index <- which(tree$node.label == node_number_text)
          node_num <- n_tips + label_index
        } else {
          node_number <- as.numeric(node_number_text)
          if (node_number > 0 && node_number <= tree$Nnode) {
            node_num <- n_tips + node_number
          }
        }
      } else if (!is.null(tree$node.label) && node_identifier %in% tree$node.label) {
        label_index <- which(tree$node.label == node_identifier)
        node_num <- n_tips + label_index
      }
    }
    
    if (is.na(node_num)) {
      return("unknown")
    }
    
    # Get all descendants of this node
    descendants <- c()
    if (node_num <= n_tips) {
      descendants <- node_num
    } else {
      descendants <- which(tree$tip.label %in% extract.clade(tree, node_num)$tip.label)
    }
    
    # Get all tips that are NOT descendants of this node
    non_descendants <- setdiff(1:n_tips, descendants)
    
    # Get all character changes for this character across all nodes
    same_character_changes <- adjusted_df[adjusted_df$Character == character_num, ]
    
    # Check if there are any reversions within the clade (descendants)
    has_reversion_in_clade <- FALSE
    for (i in 1:nrow(same_character_changes)) {
      change_node_identifier <- same_character_changes[[species_col]][i]
      change_state_to <- same_character_changes$State_To[i]
      
      # Get node number for this change
      change_node_num <- NA
      if (change_node_identifier %in% tree$tip.label) {
        change_node_num <- which(tree$tip.label == change_node_identifier)
      } else {
        if (grepl(node_pattern, change_node_identifier)) {
          change_node_number_text <- sub(node_pattern, "\\1", change_node_identifier)
          if (!is.null(tree$node.label) && change_node_number_text %in% tree$node.label) {
            label_index <- which(tree$node.label == change_node_number_text)
            change_node_num <- n_tips + label_index
          } else {
            change_node_number <- as.numeric(change_node_number_text)
            if (change_node_number > 0 && change_node_number <= tree$Nnode) {
              change_node_num <- n_tips + change_node_number
            }
          }
        } else if (!is.null(tree$node.label) && change_node_identifier %in% tree$node.label) {
          label_index <- which(tree$node.label == change_node_identifier)
          change_node_num <- n_tips + label_index
        }
      }
      
      if (!is.na(change_node_num) && change_node_num != node_num) {
        if (change_node_num <= n_tips) {
          if (change_node_num %in% descendants && change_state_to != state_to) {
            has_reversion_in_clade <- TRUE
            break
          }
        } else {
          change_descendants <- which(tree$tip.label %in% extract.clade(tree, change_node_num)$tip.label)
          if (any(change_descendants %in% descendants) && change_state_to != state_to) {
            has_reversion_in_clade <- TRUE
            break
          }
        }
      }
    }
    
    if (has_reversion_in_clade) {
      return("Homoplastic, private")
    }
    
    # Check if this exact state change (to the same state) occurs in non-descendants
    non_descendant_nodes <- c()
    for (i in 1:nrow(same_character_changes)) {
      change_node_identifier <- same_character_changes[[species_col]][i]
      change_state_to <- same_character_changes$State_To[i]
      
      if (change_state_to == state_to) {
        change_node_num <- NA
        if (change_node_identifier %in% tree$tip.label) {
          change_node_num <- which(tree$tip.label == change_node_identifier)
        } else {
          if (grepl(node_pattern, change_node_identifier)) {
            change_node_number_text <- sub(node_pattern, "\\1", change_node_identifier)
            if (!is.null(tree$node.label) && change_node_number_text %in% tree$node.label) {
              label_index <- which(tree$node.label == change_node_number_text)
              change_node_num <- n_tips + label_index
            } else {
              change_node_number <- as.numeric(change_node_number_text)
              if (change_node_number > 0 && change_node_number <= tree$Nnode) {
                change_node_num <- n_tips + change_node_number
              }
            }
          } else if (!is.null(tree$node.label) && change_node_identifier %in% tree$node.label) {
            label_index <- which(tree$node.label == change_node_identifier)
            change_node_num <- n_tips + label_index
          }
        }
        
        if (!is.na(change_node_num) && change_node_num != node_num) {
          if (change_node_num <= n_tips) {
            if (change_node_num %in% non_descendants) {
              non_descendant_nodes <- c(non_descendant_nodes, change_node_num)
            }
          } else {
            change_descendants <- which(tree$tip.label %in% extract.clade(tree, change_node_num)$tip.label)
            if (any(change_descendants %in% non_descendants)) {
              non_descendant_nodes <- c(non_descendant_nodes, change_descendants[change_descendants %in% non_descendants])
            }
          }
        }
      }
    }
    
    # Determine apomorphy type
    if (length(non_descendant_nodes) == 0) {
      same_state_changes <- same_character_changes[same_character_changes$State_To == state_to, ]
      if (nrow(same_state_changes) == 1) {
        if (node_num <= n_tips) {
          return("Autapomorphic")
        } else {
          if (length(descendants) == 1) {
            return("Autapomorphic")
          } else {
            return("Synapomorphic, unique")
          }
        }
      } else {
        return("Homoplastic, private")
      }
    } else {
      return("Homoplastic, non-private")
    }
  }
  
  get_node_info <- function(node_identifier, tree, species_col) {
    n_tips <- length(tree$tip.label)
    node_pattern <- "^Node\\s+(\\d+)$"
    node_num <- NA
    terminals <- ""
    
    if (node_identifier %in% tree$tip.label) {
      node_num <- which(tree$tip.label == node_identifier)
      terminals <- node_identifier
    } else {
      if (grepl(node_pattern, node_identifier)) {
        node_number_text <- sub(node_pattern, "\\1", node_identifier)
        if (!is.null(tree$node.label) && node_number_text %in% tree$node.label) {
          label_index <- which(tree$node.label == node_number_text)
          node_num <- n_tips + label_index
        } else {
          node_number <- as.numeric(node_number_text)
          if (node_number > 0 && node_number <= tree$Nnode) {
            node_num <- n_tips + node_number
          }
        }
      } else if (!is.null(tree$node.label) && node_identifier %in% tree$node.label) {
        label_index <- which(tree$node.label == node_identifier)
        node_num <- n_tips + label_index
      }
      
      if (!is.na(node_num) && node_num > n_tips) {
        tryCatch({
          clade <- extract.clade(tree, node_num)
          terminals <- paste(clade$tip.label, collapse = ", ")
        }, error = function(e) {
          terminals <- "Error extracting clade"
        })
      }
    }
    
    return(list(node_num = node_num, terminals = terminals))
  }
  
  
  # ============================================================================
  # BLOCK 3: CATEGORIZE APOMORPHIES ON FULL TREE
  # ============================================================================
  
  adjusted_df$apomorphy_type <- sapply(1:nrow(adjusted_df), function(i) {
    determine_apomorphy_type(
      adjusted_df[[species_col]][i],
      adjusted_df$Character[i],
      adjusted_df$State_To[i],
      tree,
      adjusted_df,
      species_col
    )
  })
  
  character_types$apomorphy_type <- sapply(1:nrow(character_types), function(i) {
    matching_rows <- which(adjusted_df$transition_key == character_types$transition_key[i])
    if (length(matching_rows) > 0) {
      return(adjusted_df$apomorphy_type[matching_rows[1]])
    } else {
      return("unknown")
    }
  })
  
  character_types$node_number <- sapply(1:nrow(character_types), function(i) {
    matching_rows <- which(adjusted_df$transition_key == character_types$transition_key[i])
    if (length(matching_rows) > 0) {
      node_identifier <- adjusted_df[[species_col]][matching_rows[1]]
      node_info <- get_node_info(node_identifier, tree, species_col)
      return(node_info$node_num)
    } else {
      return(NA)
    }
  })
  
  character_types$terminals <- sapply(1:nrow(character_types), function(i) {
    matching_rows <- which(adjusted_df$transition_key == character_types$transition_key[i])
    if (length(matching_rows) > 0) {
      node_identifier <- adjusted_df[[species_col]][matching_rows[1]]
      node_info <- get_node_info(node_identifier, tree, species_col)
      return(node_info$terminals)
    } else {
      return("")
    }
  })
  
  output_df <- character_types[, c("Character", "State_From", "State_To", "type", "count", "apomorphy_type", "node_number", "terminals")]
  write.csv(output_df, file = output_csv, row.names = FALSE)
  
  
  # ============================================================================
  # BLOCK 4: EXTRACT SPECIFIC NODE (IF REQUESTED)
  # ============================================================================
  
  if (!is.null(extract_node)) {
    n_tips <- length(tree$tip.label)
    node_pattern <- "^Node\\s+(\\d+)$"
    
    node_to_extract <- NA
    
    if (extract_node %in% tree$tip.label) {
      stop("extract_node must be an internal node, not a tip")
    }
    else if (grepl(node_pattern, extract_node)) {
      node_number_text <- sub(node_pattern, "\\1", extract_node)
      if (!is.null(tree$node.label) && node_number_text %in% tree$node.label) {
        label_index <- which(tree$node.label == node_number_text)
        node_to_extract <- n_tips + label_index
      } else {
        node_number <- as.numeric(node_number_text)
        if (node_number > 0 && node_number <= tree$Nnode) {
          node_to_extract <- n_tips + node_number
        }
      }
    }
    else if (!is.null(tree$node.label) && extract_node %in% tree$node.label) {
      label_index <- which(tree$node.label == extract_node)
      node_to_extract <- n_tips + label_index
    }
    else if (is.numeric(extract_node)) {
      if (extract_node > n_tips && extract_node <= (n_tips + tree$Nnode)) {
        node_to_extract <- extract_node
      }
    }
    
    if (is.na(node_to_extract)) {
      stop(paste("Could not identify node:", extract_node))
    }
    
    # Get ancestral node (parent of selected node)
    ancestral_node <- tree$edge[tree$edge[, 2] == node_to_extract, 1]
    
    # Extract clade with sister group
    tree_with_sister <- extract.clade(tree, ancestral_node)
    
    # Extract clade using selected node only
    tree_selected <- extract.clade(tree, node_to_extract)
    
    # Identify sister group tips
    sister_tips <- tree_with_sister$tip.label[!tree_with_sister$tip.label %in% tree_selected$tip.label]
    
    # Check if sister group has more than one tip
    if (length(sister_tips) > 1) {
      # Keep only one tip as outgroup
      tips_to_drop <- sister_tips[-1]
      tree <- drop.tip(tree_with_sister, tips_to_drop)
      
      # Rename the remaining sister tip to "outgroup"
      outgroup_tip <- sister_tips[1]
      tree$tip.label <- gsub(paste0("^", outgroup_tip, "$"), "Outgroup", tree$tip.label)
      
      message(paste("Extracted clade with", length(tree_selected$tip.label), "tips plus 'outgroup' as external reference"))
    } else {
      # Use tree_with_sister as is (single tip sister group)
      tree <- tree_with_sister
      if (length(sister_tips) == 1) {
        tree$tip.label <- gsub(paste0("^", sister_tips[1], "$"), "Outgroup", tree$tip.label)
        message(paste("Extracted clade with", length(tree_selected$tip.label), "tips plus 'outgroup' as external reference"))
      }
    }
    
    valid_tips <- tree$tip.label
    
    # Filter adjusted_df to valid tips and nodes, excluding "outgroup"
    adjusted_df <- adjusted_df[adjusted_df[[species_col]] %in% valid_tips[valid_tips != "Outgroup"] | 
                                 sapply(adjusted_df[[species_col]], function(x) {
                                   if (x %in% valid_tips[valid_tips != "outgroup"]) return(TRUE)
                                   
                                   if (grepl(node_pattern, x)) {
                                     node_number_text <- sub(node_pattern, "\\1", x)
                                     if (!is.null(tree$node.label) && node_number_text %in% tree$node.label) {
                                       return(TRUE)
                                     }
                                   } else if (!is.null(tree$node.label) && x %in% tree$node.label) {
                                     return(TRUE)
                                   }
                                   return(FALSE)
                                 }), ]
    
    # Suppress apomorphies for the extracted clade root
    n_tips_new <- length(tree$tip.label)
    extracted_root_node <- n_tips_new + 1
    
    adjusted_df <- adjusted_df[!sapply(adjusted_df[[species_col]], function(x) {
      if (x %in% tree$tip.label) return(FALSE)
      
      if (grepl(node_pattern, x)) {
        node_num <- as.numeric(sub(node_pattern, "\\1", x))
        return(node_num == extracted_root_node - n_tips_new)
      }
      
      if (!is.null(tree$node.label) && x %in% tree$node.label) {
        node_index <- which(tree$node.label == x)
        return(node_index == 1)
      }
      
      return(FALSE)
    }), ]
    
    message("Suppressed apomorphies for the extracted root node and outgroup branch")
    
    # Filter character_types to match extracted clade
    character_types <- character_types[character_types$transition_key %in% adjusted_df$transition_key, ]
    
    # Re-export filtered CSV
    output_df <- character_types[, c("Character", "State_From", "State_To", "type", "count", "apomorphy_type", "node_number", "terminals")]
    write.csv(output_df, file = output_csv, row.names = FALSE)
  } 
  
  # ============================================================================
  # BLOCK 5: LADDERIZE TREE
  # ============================================================================
  
  if (ladderize) {
    tree <- ladderize(tree, right = TRUE)
  }
  
  
  # ============================================================================
  # BLOCK 6: MODIFY BRANCH LENGTHS BASED ON CHARACTER COUNTS
  # ============================================================================
  
  n_tips <- length(tree$tip.label)
  n_nodes <- n_tips + tree$Nnode
  
  node_mapping <- list()
  node_pattern <- "^Node\\s+(\\d+)$"
  node_identifiers <- adjusted_df[[species_col]][grepl(node_pattern, adjusted_df[[species_col]])]
  
  for (node_id in unique(node_identifiers)) {
    node_number_text <- sub(node_pattern, "\\1", node_id)
    node_number <- as.numeric(node_number_text)
    
    if (!is.null(tree$node.label) && node_number_text %in% tree$node.label) {
      label_index <- which(tree$node.label == node_number_text)
      actual_node_num <- n_tips + label_index
      node_mapping[[node_id]] <- actual_node_num
    } else {
      if (node_number > 0 && node_number <= tree$Nnode) {
        actual_node_num <- n_tips + node_number
        node_mapping[[node_id]] <- actual_node_num
      }
    }
  }
  
  node_character_counts <- rep(0, dim(tree$edge)[1])
  
  for (i in 1:nrow(adjusted_df)) {
    node_identifier <- adjusted_df[[species_col]][i]
    
    node_num <- NA
    
    if (node_identifier %in% tree$tip.label) {
      node_num <- which(tree$tip.label == node_identifier)
    }
    else if (node_identifier %in% names(node_mapping)) {
      node_num <- node_mapping[[node_identifier]]
    }
    else if (!is.null(tree$node.label) && node_identifier %in% tree$node.label) {
      label_index <- which(tree$node.label == node_identifier)
      node_num <- n_tips + label_index
    }
    
    if (!is.na(node_num)) {
      edge_idx <- which(tree$edge[, 2] == node_num)
      if (length(edge_idx) > 0) {
        node_character_counts[edge_idx] <- node_character_counts[edge_idx] + 1
      }
    }
  }
  
  modified_tree <- tree
  original_lengths <- tree$edge.length
  
  if (is.null(original_lengths) || all(is.na(original_lengths))) {
    original_lengths <- rep(1, dim(tree$edge)[1])
    min_length <- 0.5
  } else {
    valid_lengths <- original_lengths[is.finite(original_lengths) & original_lengths > 0]
    
    if (length(valid_lengths) > 0) {
      min_length <- min(valid_lengths) * 0.5
    } else {
      min_length <- 0.5
    }
    
    original_lengths[!is.finite(original_lengths) | original_lengths <= 0] <- min_length
  }
  
  new_lengths <- original_lengths * (1 + node_character_counts * branch_scaling_factor)
  new_lengths[!is.finite(new_lengths) | new_lengths <= 0] <- min_length
  
  modified_tree$edge.length <- new_lengths
  
  
  # ============================================================================
  # BLOCK 7: DEFINE PLOTTING FUNCTION
  # ============================================================================
  
  plot_phylo_with_characters <- function() {
    layout(matrix(1, 1, 1))
    # Margins (in lines) are shrunk automatically if the current device is too
    # small for them, which avoids "figure margins too large" errors.
    mar <- c(4, 4, 2, 8)
    din <- graphics::par("din"); csi <- graphics::par("csi")
    if (csi > 0 && all(is.finite(din))) {
      maxw <- 0.45 * din[1] / csi; maxh <- 0.45 * din[2] / csi
      if (sum(mar[c(2, 4)]) > maxw) mar[c(2, 4)] <- mar[c(2, 4)] * maxw / sum(mar[c(2, 4)])
      if (sum(mar[c(1, 3)]) > maxh) mar[c(1, 3)] <- mar[c(1, 3)] * maxh / sum(mar[c(1, 3)])
    }
    par(mar = mar)
    
    plot.phylo(modified_tree,
               show.tip.label = TRUE,
               show.node.label = FALSE,
               cex = 0.9 * tip_label_size_factor,
               type = "phylogram",
               edge.width = 2,
               direction = "rightwards",
               node.depth = 2,
               x.lim = NULL,
               y.lim = NULL,
               label.offset = 0.03 * max(modified_tree$edge.length))
    
    node_coords <- list(
      x = get("last_plot.phylo", envir = .PlotPhyloEnv)$xx,
      y = get("last_plot.phylo", envir = .PlotPhyloEnv)$yy
    )
    
    node_synapomorphies <- vector("list", n_nodes)
    
    for (i in 1:nrow(adjusted_df)) {
      node_identifier <- adjusted_df[[species_col]][i]
      character_num <- adjusted_df$Character[i]
      state_from <- adjusted_df$State_From[i]
      state_to <- adjusted_df$State_To[i]
      is_homoplastic <- adjusted_df$is_homoplastic[i]
      apomorphy_type <- adjusted_df$apomorphy_type[i]
      
      node_num <- NA
      
      if (node_identifier %in% tree$tip.label) {
        node_num <- which(tree$tip.label == node_identifier)
      }
      else if (node_identifier %in% names(node_mapping)) {
        node_num <- node_mapping[[node_identifier]]
      }
      else if (!is.null(tree$node.label) && node_identifier %in% tree$node.label) {
        label_index <- which(tree$node.label == node_identifier)
        node_num <- n_tips + label_index
      }
      
      if (is.na(node_num)) {
        warning(paste("Could not match species to tree labels:", node_identifier))
        next
      }
      
      if (node_num > n_nodes || node_num < 1) {
        warning(paste("Invalid node number:", node_num))
        next
      }
      
      synapomorphy <- list(
        character = character_num,
        from = state_from,
        to = state_to,
        is_homoplastic = is_homoplastic,
        apomorphy_type = apomorphy_type
      )
      
      node_synapomorphies[[node_num]] <- c(node_synapomorphies[[node_num]], list(synapomorphy))
    }
    
    circle_positions <- list()
    
    max_x_range <- max(node_coords$x) - min(node_coords$x)
    circle_radius <- circle_size_factor * max_x_range
    
    apomorphy_colors <- list(
      "Autapomorphic" = rgb(0, 128, 0, maxColorValue = 255),
      "Synapomorphic, unique" = rgb(255, 165, 0, maxColorValue = 255),
      "Homoplastic, private" = rgb(220, 20, 60, maxColorValue = 255),
      "Homoplastic, non-private" = rgb(25, 25, 112, maxColorValue = 255),
      "unknown" = "darkgray"
    )
    
    for (node_num in 1:n_nodes) {
      synapomorphies <- node_synapomorphies[[node_num]]
      
      if (length(synapomorphies) > 0) {
        base_x <- node_coords$x[node_num]
        base_y <- node_coords$y[node_num]
        
        if (!is.null(extract_node) && node_num == (n_tips + 1)) next
        
        base_x <- node_coords$x[node_num]
        base_y <- node_coords$y[node_num]
        
        is_root <- node_num == (n_tips + 1)
        parent_node <- NA
        
        if (!is_root) {
          edge_idx <- which(tree$edge[, 2] == node_num)
          if (length(edge_idx) > 0) {
            parent_node <- tree$edge[edge_idx, 1]
          }
        }
        
        for (i in 1:length(synapomorphies)) {
          synapomorphy <- synapomorphies[[i]]
          character_num <- synapomorphy$character
          state_from <- synapomorphy$from
          state_to <- synapomorphy$to
          is_homoplastic <- synapomorphy$is_homoplastic
          apomorphy_type <- synapomorphy$apomorphy_type
          
          if (!is.na(parent_node)) {
            parent_x <- node_coords$x[parent_node]
            branch_length <- base_x - parent_x
            
            if (length(synapomorphies) > 1) {
              segment_position <- i / (length(synapomorphies) + 1)
              x <- parent_x + segment_position * branch_length
            } else {
              x <- parent_x + 0.5 * branch_length
            }
            y <- base_y
          } else {
            if (node_num <= n_tips) {
              x <- base_x - 0.05 * max(node_coords$x)
              y <- base_y
            } else {
              x <- base_x - 0.03 * max(node_coords$x)
              y <- base_y
            }
          }
          
          circle_color <- apomorphy_colors[[apomorphy_type]]
          if (is.null(circle_color)) {
            circle_color <- apomorphy_colors[["unknown"]]
          }
          
          symbols(x, y, circles = circle_radius,
                  inches = FALSE, bg = circle_color, fg = circle_color, add = TRUE)
          
          base_text_size <- min(0.7, 58 * circle_radius/max_x_range)
          circle_text_size <- base_text_size * circle_text_size_factor
          label_text_size <- base_text_size * label_text_size_factor
          
          text(x, y, labels = character_num, col = "white", cex = circle_text_size)
          
          from_y_position <- y + (label_offset * circle_radius)
          text(x, from_y_position, labels = state_from,
               col = "black", cex = label_text_size)
          
          to_y_position <- y - (label_offset * circle_radius)
          text(x, to_y_position, labels = state_to,
               col = "black", cex = label_text_size, font = 2)
          
          circle_positions[[length(circle_positions) + 1]] <- list(x = x, y = y)
        }
      }
    }
    
    if (isTRUE(show_node_labels) && tree$Nnode > 0) {
      nl <- tree$node.label
      if (is.null(nl) || length(nl) != tree$Nnode) nl <- as.character(seq_len(tree$Nnode))
      nl[is.na(nl) | !nzchar(nl)] <- ""
      node_ids <- n_tips + seq_len(tree$Nnode)
      lab_cex <- 0.9 * node_label_size_factor
      # label sits just right of the node, centred on its height (no branch runs there
      # except a middle child of a polytomy), on a light box so it stays legible
      lx <- node_coords$x[node_ids] + 0.006 * max_x_range
      ly <- node_coords$y[node_ids]
      keep <- nzchar(nl)
      if (any(keep)) {
        w <- graphics::strwidth(nl[keep], cex = lab_cex); h <- graphics::strheight("0", cex = lab_cex)
        graphics::rect(lx[keep] - 0.15 * h, ly[keep] - 0.7 * h, lx[keep] + w + 0.15 * h, ly[keep] + 0.7 * h,
                       col = grDevices::adjustcolor("white", 0.8), border = "gray60", lwd = 0.5)
        graphics::text(lx[keep], ly[keep], labels = nl[keep], adj = c(0, 0.5), cex = lab_cex,
                       col = "gray20", font = 3)
      }
    }
    
    if (isTRUE(show_legend)) {
      base_text_size <- min(0.7, 58 * circle_radius / max_x_range)
      legend_circle_text_size <- base_text_size * circle_text_size_factor
      legend_label_text_size <- base_text_size * label_text_size_factor
      
      text_legend_info <- legend("bottomright",
                                 legend = c("Autapomorphic, unique",
                                            "Synapomorphic, unique",
                                            "Homoplastic, private",
                                            "Homoplastic, non-private"),
                                 pch = 19,
                                 col = c(apomorphy_colors[["Autapomorphic"]],
                                         apomorphy_colors[["Synapomorphic, unique"]],
                                         apomorphy_colors[["Homoplastic, private"]],
                                         apomorphy_colors[["Homoplastic, non-private"]]),
                                 bty = "n",
                                 cex = 0.9 * tip_label_size_factor)
      
      legend_x <- text_legend_info$rect$left + (text_legend_info$rect$w / 2)
      legend_y <- text_legend_info$rect$top + (text_legend_info$rect$h * 0.7)
      
      legend_circle_radius <- circle_radius * 2.5
      symbols(legend_x, legend_y, circles = legend_circle_radius,
              inches = FALSE, bg = "lightgray", fg = "black", add = TRUE, lwd = 2)
      
      text(legend_x, legend_y, labels = "Character", col = "black",
           cex = legend_circle_text_size * 0.9, font = 1)
      
      legend_from_y <- legend_y + (label_offset * legend_circle_radius)
      text(legend_x, legend_from_y, labels = "Previous state",
           col = "black", cex = legend_label_text_size * 1.2, font = 1)
      
      legend_to_y <- legend_y - (label_offset * legend_circle_radius)
      text(legend_x, legend_to_y, labels = "New state",
           col = "black", cex = legend_label_text_size * 1.2, font = 2)
    }
    
    # Title: any text the user supplies; NULL, NA or "" draw no title.
    if (!is.null(plot_title) && length(plot_title) >= 1 && !is.na(plot_title[1]) && nzchar(plot_title[1])) {
      title(main = plot_title[1], cex.main = 1.2 * title_size_factor)
    }
  }
  
  
  # ============================================================================
  # BLOCK 8: GENERATE OUTPUT
  # ============================================================================
  
  old_par <- par(no.readonly = TRUE)
  on.exit(try(par(old_par), silent = TRUE), add = TRUE)
  
  if (!is.null(pdf_output)) {
    pdf(file = pdf_output, width = plot_width, height = plot_height)
    plot_phylo_with_characters()
    dev.off()
    message(paste("PDF output saved to:", pdf_output))
  }
  
  if (!is.null(dev.list())) {
    try(dev.size(width = plot_width, height = plot_height), silent = TRUE)
    plot_phylo_with_characters()
  }
  
  invisible(list(tree = modified_tree, character_types = output_df))
}

