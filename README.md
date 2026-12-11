# SYNNER

**Optimize morphological characters on a phylogenetic tree and plot the changes (synapomorphies) on it.**

SYNNER takes a phenotypic matrix and a tree, works out where each character changes, and draws the result as publication-ready figures. You can run it from R or through a point-and-click Shiny app.

Two ways to optimize:

- **Native** – a parsimony optimizer written in R. No other software needed.
- **TNT** – runs TNT (`apo`) for you and reads its output. Needs a TNT binary.

By Omar M. Entiauspe-Neto.

---

## Install

From R, directly from GitHub:

```r
install.packages("remotes")                      # once
remotes::install_github("omarentiauspe/SYNNER")  # also installs ape, dplyr, shiny, tidyr, tibble
```

Then:

```r
library(SYNNER)
run_shiny()   # opens the app
```

Native mode needs only R. TNT mode also needs [TNT](https://www.lillo.org.ar/phylogeny/tnt/) installed on your computer.

---

## What you need

| File | Format |
|---|---|
| Matrix | Phylip or TNT. States are digits `0`-`9`; `?` = missing, `-` = inapplicable, `[01]` = polymorphism |
| Tree | Newick (or TNT) |

Test data ships with the package (**Test data 1** and **Test data 2**). In the app, tick *Use packaged test data* in Step 1.

---

## The pipeline (app tabs)

| Step | Tab | What it does | Native | TNT |
|---|---|---|:-:|:-:|
| 1 | **Files** | Choose the matrix, tree, working folder, optimization method and (optionally) an outgroup. | ✔ | ✔ |
| 2 | **Matrix & Trace** | View and edit the matrix. Click any character to see its history drawn over the tree, with parsimony score, CI and RI. | ✔ | ✔ |
| 3 | **Script** | Convert files to TNT format and write the TNT script. | – | ✔ |
| 4 | **Run TNT** | Run the script in TNT. | – | ✔ |
| 5 | **Parse Results** | Read TNT's output into tables of changes per branch and a tree with node labels. | – | ✔ |
| 6 | **Plot Tree** | Draw the tree with all character changes on its branches and export a PDF. | ✔ | ✔ |
| 7 | **Start Over** | Clear the session and begin again. | ✔ | ✔ |

With **Native**, steps 3-5 are hidden: go from Step 1 straight to Step 2 or Step 6.

### Step 2 in more detail

- Step through characters with the arrows, by typing a number, or by clicking the matrix.
- Branches are coloured by state. Ambiguous nodes are shown as pies. Bars mark changes present in every most-parsimonious reconstruction.
- Choose *all most-parsimonious states*, **ACCTRAN** (changes as close to the root as possible) or **DELTRAN** (as close to the tips as possible).
- Export one PDF per character, or all characters at once.
- **Edit mode**: change states, add or remove characters, name characters and states, undo, then export the edited matrix as Phylip and the names as CSV. Your original files are never changed.

### Step 6 in more detail

Title, size, node labels, legend, ladderized tree, branch scaling, text sizes, and extracting a single clade are all adjustable, with a live preview.

---

## Use it from R

Same pipeline, no app:

```r
library(SYNNER)

# 1-5. Optimize (native; add ambiguous = "acctran" or "deltran", and outgroup = "taxon")
r <- synner_optimize("tree.tre", "matrix.phy", method = "native")

# ...or with TNT
r <- synner_optimize("tree.tre", "matrix.phy", method = "tnt", tnt_path = "/path/to/tnt")

# 6. Plot the changes on the tree
plot_tree_with_synapomorphies(r$tree, r$changes, pdf_output = "out.pdf",
                              show_node_labels = TRUE, plot_title = "My tree")

# Trace one character (Step 2)
su <- trace_setup("tree.tre", "matrix.phy", outgroup = "Taxon_name", char_base = 1)
tr <- trace_character(su, 12, mode = "all")   # or "acctran", "deltran"
plot_character_trace(tr)
```

Edit a matrix from R: `read_morpho_matrix()`, `matrix_set_state()`, `matrix_add_character()`, `matrix_remove_character()`, `matrix_set_char_name()`, `matrix_set_state_name()`, `write_phylip_matrix()`.

The manual TNT steps are also available as functions: `create_tnt_files()`, `write_tnt_script()`, `run_tnt()`, `parse_synapomorphies()`, `adjust_node_numbers()`, `clean_tagged_tree()`, `process_tree_file()`, `transfer_node_labels()`.

---

## Notes

- The native optimizer is exact on bifurcating and polytomous trees and handles polymorphisms, `?` and `-`.
- Tree length does not depend on the root. The outgroup only changes where changes sit near the root.
- Letter states are not supported; use digits `0`-`9`.
- The TNT route needs a TNT binary and has not been run in automated tests.
- Tests: `devtools::test()`.
- Make your own test data: `Rscript inst/scripts/generate_test_data.R --ntaxa 14 --nchars 785 --outdir sim`.

---

## Citation

Entiauspe-Neto, O.M. (2025). *SYNNER: an R/Shiny package for parsimony character optimization* GitHub: https://github.com/omarentiauspe/SYNNER

License: MIT
