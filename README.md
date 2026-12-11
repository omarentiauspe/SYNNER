# SYNNER

**Optimize morphological characters on a phylogenetic tree and plot the resulting changes (apomorphies) on it.**

![SYNNER](https://github.com/omarentiauspe/SYNNER/blob/main/SYNNER.png)

SYNNER (SYNapomorphy braNch plottER) is an R package for mapping discrete morphological characters onto a fixed topology and drawing the result. It reads a character matrix and a tree, optimizes each character by parsimony (with a native R implementation or with TNT's `apo`), tabulates the changes branch by branch, and produces figures for publication. Every step is available as an R function and through a Shiny interface, so no R scripting is required.

Main features:

- Native parsimony optimizer in R, exact on binary and polytomous trees, with all-MPR, ACCTRAN and DELTRAN reconstructions.
- Optional TNT route (`apo`), parsed back into R.
- Character-by-character tracing with tree length, CI and RI.
- Matrix editing (states, characters, character and state names) with Phylip export.
- PDF figures with control over plot size, scaling, labels, legend and clade extraction.

---

## Scope

SYNNER **does not search for trees**. It optimizes characters on a topology you supply (from TNT, MrBayes, IQ-TREE, RAxML or elsewhere). Topologies should not have branch lengths. 

| | |
|---|---|
| Character type | Discrete, unordered (non-additive) |
| Weights | Equal |
| States | Digits `0`-`9`. Letters are rejected with an error |
| Coding | `?` missing, `-` inapplicable (both treated as any observed state), `[01]` polymorphism |
| Trees | One tree at a time, binary or with polytomies, rooted by an outgroup if you choose |

---

## Installation

```r
install.packages("remotes")                      # once
remotes::install_github("omarentiauspe/SYNNER")  # installs ape, dplyr, shiny, tidyr, tibble if missing
library(SYNNER)
```

R (>= 3.5.0) is the only requirement for the native optimizer. The TNT route also needs a [TNT](https://www.lillo.org.ar/phylogeny/tnt/) binary.

Launch the interface (it starts in your current working directory):

```r
run_shiny()
```

---

## Input

| File | Format |
|---|---|
| Matrix | Phylip (`ntaxa nchars` header, then one row per taxon) or TNT. Polymorphisms as `[01]` |
| Tree | Newick (or TNT). Tip labels must match the matrix |

Two datasets ship with the package (`inst/extdata`): Test data 1 and Test data 2 (14 taxa; Test data 1 has 785 characters). In the app, tick *Use packaged test data* in Step 1. Further simulated datasets can be generated with `inst/scripts/generate_test_data.R`.

---

## Quick start - Graphic User Interface

```r
library(SYNNER)

# Use the point-and-click interface: tick "Use packaged test data" in Step 1
run_shiny()

# 1. On "Step 1", select "Native MP" under Optimization Method.

# 2. Click on "Use packaged test data".

# 3. Click on "Run Native Optimization".

# 4. On "Step 6", click on "Generate Plot".
```

## Quick start - Command-line 

```r
# For a command-line implementation, follow the pipeline below.
library(SYNNER)
# Test data 1 shipped with the package (14 taxa, 785 characters)
tree_file   <- system.file("extdata", "test_tree.tre",   package = "SYNNER")
matrix_file <- system.file("extdata", "test_matrix.phy", package = "SYNNER")

# 1. Optimize (native). ambiguous = "none" (default), "acctran" or "deltran"
r <- synner_optimize(tree_file, matrix_file, method = "native")

head(r$changes)   # Species, Character, State_From, State_To

# 2. Plot all changes on the tree (writes the PDF to the working directory)
plot_tree_with_synapomorphies(r$tree,
                              r$changes,                           # table of changes
                              species_col = "Species",
                              branch_scaling_factor = 0.45,        # elongate or reduce branch length
                              plot_width = 20, plot_height = 15,   # output PDF size (inches)
                              circle_size_factor = 0.010,          # smaller circles for large plots
                              label_offset = +1.2,                 # labels above (+) or below (-) circles
                              circle_text_size_factor = 1.5,       # text inside circles
                              label_text_size_factor = 1.5,        # state labels
                              tip_label_size_factor = 1.5,         # tip labels
                              ladderize = FALSE,                   # keep the input topology order
                              pdf_output = "phylogeny_with_characters.pdf")

# 3. Trace a single character (numbering starts at 0, as in TNT; char_base = 1 for R-style)
su <- trace_setup(tree_file, matrix_file, outgroup = "Afronatrix_anoscopus")
tr <- trace_character(su, 12, mode = "all")   # "all", "acctran" or "deltran"
tr$length; tr$ci; tr$ri; tr$changes
plot_character_trace(tr)

```

With your own data, replace `tree_file` and `matrix_file` with the paths to your files. The same pipeline with TNT:

```r
r <- synner_optimize(tree_file, matrix_file, method = "tnt", tnt_path = "/path/to/tnt")
```

---

## The pipeline

The Shiny app follows the steps below. Each step corresponds to R functions, listed in the last column.

| Step | Tab | Purpose | Native | TNT | R functions |
|:-:|---|---|:-:|:-:|---|
| 1 | Files | Select matrix, tree, working folder, method and outgroup | ✔ | ✔ | `read_morpho_matrix()`, `set_outgroup()` |
| 2 | Matrix & Trace | Inspect and edit the matrix; trace each character on the tree | ✔ | ✔ | `format_matrix_table()`, `trace_setup()`, `trace_character()`, `plot_character_trace()`, `matrix_*()` |
| 3 | Script | Convert inputs to TNT format and write the TNT script | | ✔ | `create_tnt_files()`, `write_tnt_script()` |
| 4 | Run TNT | Execute the script | | ✔ | `run_tnt()` |
| 5 | Parse Results | Parse TNT's synapomorphy listing and rebuild the labelled tree | | ✔ | `parse_synapomorphies()`, `adjust_node_numbers()`, `clean_tagged_tree()`, `process_tree_file()`, `transfer_node_labels()` |
| 6 | Plot Tree | Draw the tree with all changes and export | ✔ | ✔ | `plot_tree_with_synapomorphies()` |
| 7 | Start Over | Clear the session | ✔ | ✔ | |

With the native optimizer, Steps 3-5 are hidden. `synner_optimize()` runs Steps 1 to 5 in one call.

---

## Native optimizer

- **Algorithm.** Two-pass (Fitch-type) optimization, generalized to polytomies: a node takes the states present in the largest number of its descendants and adds *k* minus that count in steps. Polymorphisms are treated as state sets. `?` and `-` take every observed state.
- **Reconstructions.**
  - `all`: the union of states over all most-parsimonious reconstructions (MPRs). Ambiguous nodes are drawn as pies and their branches in grey. Changes found in every MPR are marked with bars. The state set of a node is a union, so not every combination of states at different ambiguous nodes is itself an MPR.
  - `acctran`: one MPR with each change placed as close to the root as possible (reversals preferred to parallelisms).
  - `deltran`: one MPR with each change placed as close to the tips as possible (parallelisms preferred to reversals).
  ACCTRAN and DELTRAN differ only in where ambiguous changes are placed, never in the number of steps.
- **`ambiguous = "none"`** (default) reports only unambiguous changes, as TNT does.
- **Outgroup.** `outgroup = c("taxon", ...)` roots the tree on a taxon or clade. Tree length is independent of the root; the placement of changes on the branches next to the root is not.
- **Indices.** Per character, CI = (*s* − 1) / *steps* and RI = (*g* − *steps*) / (*g* − (*s* − 1)), where *s* is the number of states and *g* is the number of taxa scored minus the size of the commonest state. Both are `NA` when a tip is polymorphic.
- **One engine.** `trace_character()` and `native_optimize()` share the same code, so lengths and changes in the trace view match the tables.

### Validation

The test suite (`devtools::test()`) compares the optimizer against an independent brute-force enumeration of every MPR, on binary and polytomous trees, with polymorphisms and missing data. It also checks ACCTRAN placement, the outgroup option, the matrix parser and the test-data generator.

---

## TNT route

SYNNER writes `matrix.tnt`, `tree.tnt` and a script that calls TNT's `apo` on your tree, runs it, and parses the "Synapomorphies common to 1 trees" block of the log. Notes:

- TNT roots on the first terminal of its matrix. With an outgroup, SYNNER moves it to the first row and re-roots the tree on it (a single terminal only).
- `ambiguous` has no effect on this route; the listing is whatever TNT reports.
- The trace view (Step 2) always uses the native optimizer.
- The TNT route requires a TNT binary and was not run in the automated tests.

---

## Matrix editing

In Step 2, *Edit mode* lets you:

- change a state (`0`-`9`, `?`, `-`, `[01]`);
- add or remove characters (the rest are renumbered);
- name characters and states; names appear in tooltips, tables, plot titles and legends;
- undo, or reset all edits.

Edits live in the session and are used by every trace, table and PDF in Step 2. Export the result with *Export matrix* (Phylip) and *Export matrix data* (character and state names, `.csv`). *Import matrix data* restores the edited character states and names in a later session. The same operations exist in R: `matrix_set_state()`, `matrix_add_character()`, `matrix_remove_character()`, `matrix_set_char_name()`, `matrix_set_state_name()`, `write_phylip_matrix()`. This allows users to continuously work on phenotypic matrices within R environment. 

---

## Output

- **Table of changes** (`r$changes`, also exported as `.csv`/`.tsv`): `Species` (the tip or `Node k` below the branch), `Character`, `State_From`, `State_To`. Node numbers match those printed on the plots.
- **Labelled tree** (`r$tree`) ready for plotting.
- **Figure.** `plot_tree_with_synapomorphies()` writes a PDF (`pdf_output`). Adjustable: title, width and height, branch scaling, circle and text sizes, node labels, legend, ladderizing, and extraction of a single clade (`extract_node`). It uses base R graphics, so you can open another device (for example `png()`) before calling it.
- **Per-character PDFs.** One character or all characters (one page each) from Step 2.

Printing all 785 characters on one A4 tree is rarely legible. For large matrices, plot a subset or extract a clade, and use the per-character traces as supplementary material.

---

## Citation

Entiauspe-Neto, O.M. (2025). *SYNNER: an R/Shiny package for parsimony character optimization.* Under review at Evolutionary Bioinformatics. https://github.com/omarentiauspe/SYNNER

The TNT pipeline should also cite:
Goloboff, P. A., & Morales, M. E. (2023). TNT version 1.6, with a graphical interface for MacOS and Linux, including new routines in parallel. *Cladistics*, 39(2), 144-153.

## License

MIT
