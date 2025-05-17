#SYNNER tutorial use

setwd("~/Documents/programs/R/new_proj/tutorial_3")

library(SYNNER)
library(ape)
library(dplyr)

#1. create a TNT infile

char_data <- read.table("matrix.txt", stringsAsFactors = FALSE) 
tree <- read.tree("tree.tre")
result <- create_tnt_files(char_data, tree, "matrix.tnt", "tree.tnt")

#2. write a TNT script

write_tnt_script()

#3. Run a TNT analysis
#3.1 Define TNT path and script file

tnt_path <- "/home/omarneto/Documents/programs/TNT/tnt-linux/TNT-bin/tnt"
working_dir <- path.expand("~/Documents/programs/R/new_proj/tutorial_3")
script_file <- "SYNNER.tnt"

#3.2 Run TNT

run_tnt(tnt_path, script_file, working_dir)

#4. Parse synapomorphies
#4.1 Set the file path

file_path <- "~/Documents/programs/R/new_proj/tutorial_3/SYNNER-LOG.txt"

#4.2 Parse synapomorphies

synapomorphy_df <- parse_synapomorphies(file_path)

#5. Adjust dataset

adjusted_df <- adjust_node_numbers(synapomorphy_df)

#6. Clean dataset

clean_tagged_tree("OUTPUT.nex", "OUTPUT_mod.tre")

#7. Convert dataset

process_tree_file("OUTPUT_mod.tre", "OUTPUT_TREE.tre", include_tip_values = FALSE)

#7.1 Visualize results

tree <- read.tree("OUTPUT_TREE.tre")
plot(tree, main = "Phylogenetic Tree with Node Values")
nodelabels()  # Annotates nodes with labels (e.g., bootstrap values)

#8. Match tips
#8.1 Compare

tree_ml <- read.tree("tree.tre")
tree_tnt <- read.tree("OUTPUT_TREE.tre")
node_table <- compare_tree_nodes(tree_ml, tree_tnt)
print(node_table)

#8.2 Analyze

tree_ml_with_labels <- transfer_node_labels(tree_ml, node_table)
plot(tree_ml_with_labels, show.node.label = TRUE)


#9. Plot
plot_tree_with_synapomorphies(tree_ml_with_labels, adjusted_df, species_col = "Species", 
                              branch_scaling_factor = 0.4, plot_width = 20, plot_height = 15,
                              circle_size_factor = 0.009,  # Smaller circles for large plots
                              label_offset = +1.2,        # Place labels below circles
                              circle_text_size_factor = 1.6,  # Default size for text inside circles
                              label_text_size_factor = 1.2,   # Slightly larger text for state labels
                              tip_label_size_factor = 1.5,    # Reduce tip label size for dense trees
                              pdf_output = "phylogeny_with_characters.pdf")