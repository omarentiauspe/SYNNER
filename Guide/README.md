
# A tutorial for SYNNER #

SYNNER is an R-pipeline designed to manipulate .txt style morphological matrices and Newick phylogenetic trees, convert them in .tnt format, run a TNT analysis for character optimization, 
classify the output and plot the results in high-resolution .pdf files. This should assist in reproducing higher quality .pdf or .png format figures of optimized phylogenies intended for publication, as well as allowing a higher degree of user freedom in manipulating graphic content of figures.

This pipeline may work on two different phases: first, an R-independent phase, in which all analyses may be ran from outside the R environment. This phase includes steps 1-3. And second, an R-dependent phase, which runs entirely within R, from steps 4-9. Since SYNNER was developed and tested within Unix / MacOS, it is possible that users may experience difficulties when running commands in Windows. 

# The guide #

![image](https://github.com/omarentiauspe/SYNNER/blob/main/Guide/figure_tutorial.png)

# Downloading sample data #

Only two files are needed to run SYNNER - a phylogenetic tree in Newick format and a phenotypic matrix. Here, we will test the implementation of SYNNER on a subsamples of the total evidence TNT topology and phenotypic matrix provided by Zaher et al. (2023). This matrix contains 785 characters and 14 terminal reptile taxa. The matrix is a modified PHYLIP format, as its header information was manually removed. I have subsampled the Elapoidea clade, which contains 14 terminals. This file is available as ["matrix.txt"](https://github.com/omarentiauspe/SYNNER/blob/main/Guide/matrix.txt) in this folder. As for its phylogeny, I have pruned the bayesian inference phylogenetic tree of that same work, which is provided here as ["tree.tre"](https://github.com/omarentiauspe/SYNNER/blob/main/Guide/tree.tre).

While both large and medium subsamples work well in this pipeline, I find it infeasible to print a topology with over 785 plotted characters for representation in an A4 sheet, as it will result in either superimposed characters or a large figure; rather, these should be seen as supplementary material, or visual aids in the phenotypic trace history of characters over clades.

# Installation #

SYNNER, on its latest version, can be installed directly from Github.

```install.packages("https://github.com/omarentiauspe/SYNNER/releases/download/Phylogenetics/SYNNER_0.0.0.9000.tar.gz", repos = NULL, type = "source")```


# R-independent analyses #

The steps below can be executed from R environment or outside. 

# Reading libraries #

After downloading the two files, set your directory, load SYNNER and its two dependencies.

Setting the directory **[Keep in mind, this is my personal directory]**:

``` setwd("~/Documents/programs/R/new_proj/tutorial_3")``` 

Loading libraries:

```library(SYNNER)``` 
``` library(ape)``` 
``` library(dplyr)``` 

# 1. Converting infiles into TNT data #

First, you will need to convert regular .txt matrices and .tre topologies into TNT format. While this is purely optional, I personally had a hard time doing this manually; hence why this step was added. 

Read your matrix:

```char_data <- read.table("matrix.txt", stringsAsFactors = FALSE)``` 

Read your tree:

```tree <- read.tree("tree.tre")```

Use the function "create_tnt_files" to convert your files into TNT format.

```result <- create_tnt_files(char_data, tree, "matrix.tnt", "tree.tnt")```

# 2. Writing the SYNNER .tnt script #

This step uses a single function to write a .tnt script. This script will be read by the TNT software in your OS later.

```write_tnt_script()```

It should produce a file in your Rdir entitled ```SYNNER.tnt```, which contains 25 command-lines to TNT.

# 3. Running TNT #

In this step, we will set paths and use the ```SYNNER.tnt``` script to run our TNT analysis, within R environment. Keep in mind, this function was tested solely within Linux / Mac OS. You can still do it 
manually, by pasting the contents of ```SYNNER.tnt``` within TNT.

Set your TNT path **[Keep in mind, this is my personal directory]**:

```tnt_path <- "/home/omarneto/Documents/programs/TNT/tnt-linux/TNT-bin/tnt"```

Set your current Rdir **[Keep in mind, this is my personal directory]**:

```working_dir <- path.expand("~/Documents/programs/R/new_proj/tutorial_3")```

Set your SYNNER file, which should be in your Rdir:

```script_file <- "SYNNER.tnt"```

In order to run TNT, now use the following function:

```run_tnt(tnt_path, script_file, working_dir)```

# R-dependent analyses #

The steps below need to be executed within R environment. 

# 4. Parse synapomorphies #

This function will read within one of the output files, namely ```SYNNER-LOG.txt```, and extract the optimized phenotypic characters into an R-tibble.

Set your SYNNER-LOG directory **[Keep in mind, this is my personal directory]**:

```file_path <- "~/Documents/programs/R/new_proj/tutorial_3/SYNNER-LOG.txt"```

```synapomorphy_df <- parse_synapomorphies(file_path)```

# 5. Adjust dataset #

In order to convert the tibble into a working dataframe, we will employ the function below.

```adjusted_df <- adjust_node_numbers(synapomorphy_df)```

# 6. Assigning trees #

The function below will extract a phylogenetic tree from the ```OUTPUT.nex``` file, and create a new file with node and tip labels in TNT style.

```clean_tagged_tree("OUTPUT.nex", "OUTPUT_mod.tre")```

# 7. Clean tree #

The step below will import the tree into R, containing only node labels, as tip labels can not be read by ape.

```process_tree_file("OUTPUT_mod.tre", "OUTPUT_TREE.tre", include_tip_values = FALSE)```

If you want to visualize the ape node values, use the code below.

```tree <- read.tree("OUTPUT_TREE.tre")```

```plot(tree, main = "Phylogenetic Tree with Node Values")```

```nodelabels()  # Annotates nodes with labels (e.g., bootstrap values)```

# 8. Transfer node labels #

This step will allow you to transfer your TNT node labels into the original newick tree, which can be read by ape and manipulated within R.

```tree_ml <- read.tree("tree.tre")```

```tree_tnt <- read.tree("OUTPUT_TREE.tre")```

```node_table <- compare_tree_nodes(tree_ml, tree_tnt)```

```print(node_table)```

Now, based on this table, transfer node labels.

```tree_ml_with_labels <- transfer_node_labels(tree_ml, node_table)```

```plot(tree_ml_with_labels, show.node.label = TRUE)```

# 9. Plotting # 

In this final step, we will use a function to plot our phylogenetic tree with optimized phenotypic characters. They will be optimized as either "apomorphic" or "homoplastic", depending on how many times
they appear on your topology. As you will see, this function has several parameters for user customization.

```plot_tree_with_synapomorphies(tree_ml_with_labels,```        ```#Phylogenetic tree with TNT labels```

```adjusted_df,```        ```#Adjusted dataframe, modified from SYNNER-LOG.txt```

```species_col = "Species",```        ```#Species object ```

```branch_scaling_factor = 0.45,```        ```#Parameter for elongating or reducing branch lenght```

```plot_width = 20, plot_height = 15,```        ```#Parameter for output PDF size```

```circle_size_factor = 0.010,```        ```# Smaller circles for large plots```

```label_offset = +1.2,```        ```# Place labels above (+) or below (-) circles```

```circle_text_size_factor = 1.5,```        ```# Default size for text inside circles```

```label_text_size_factor = 1.5,```        ```# Slightly larger text for state labels```

```tip_label_size_factor = 1.5,```        ```# Reduce tip label size for dense trees```

```pdf_output = "phylogeny_with_characters.pdf")```        ```#Output PDF```


# 10. Your output #

As you can see below, you will have optimized phenotypic characters plotted over branches. These plots can be customized, and will make the branch grow horizontally as they are plotted. An additional
file, ```character_types.csv```, will also display your characters, the state they were, the state they became, if they are homoplastic or apomorphic, and how many times they appear. All functions used by SYNNER are annotated and (mostly) modular; feel free to inspect our .R files and modify them to your own needs.

![image](https://github.com/omarentiauspe/SYNNER/blob/main/Guide/phylogeny_with_characters.jpg)
