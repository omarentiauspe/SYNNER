# SYNNER

Optimize morphological characters over a phylogenetic tree and plot the character
changes (synapomorphies) on it. Optimization can be done with **TNT** (`apo`) or with
a **native parsimony optimizer written in R** (no TNT needed).

The **Step 2: Matrix & Trace** tab shows the phenotypic matrix (with a show/hide toggle button) and
the optimization of each character, one at a time, drawn over the tree as a *Trace Character History*
(see below). Base R graphics only: no additional packages.

```r
library(SYNNER)
r <- synner_optimize("tree.tre", "matrix.phy", method = "native")                      # no TNT needed
r <- synner_optimize("tree.tre", "matrix.phy", method = "native", ambiguous = "acctran",
                     outgroup = "Afronatrix_anoscopus")                                  # ACCTRAN + outgroup
r <- synner_optimize("tree.tre", "matrix.phy", method = "tnt", tnt_path = "/path/tnt")
r <- synner_optimize("tree.tre", "matrix.phy", method = "native", ambiguous = "deltran")   # DELTRAN
plot_tree_with_synapomorphies(r$tree, r$changes, pdf_output = "out.pdf", show_node_labels = TRUE,
                              plot_title = "My own title")   # "" or NULL = no title
run_shiny()   # starts in the R working directory (shinyOptions(initial_wd = getwd())); Step 1: Native MP / TNT, optional outgroup; Native hides Steps 3-5 (Script, Run TNT, Parse Results; go straight to Step 2, Matrix & Trace, or Step 6, Plot Tree)
```

## Step 2: Matrix & Trace

In the app, the **Step 2: Matrix & Trace** tab uses the matrix and tree chosen in Step 1 (uploaded files or the packaged test
data, and the outgroup if one is selected). No optimization has to be run first.

* **Toggle button** (*Hide / Show phenotypic matrix*): shows the matrix: taxa in rows, characters
  in columns, `[01]` for polymorphisms (TNT format), `?` missing, `-` inapplicable; sticky headers, a window of 25-200 characters
  at a time, optional colouring of the cells by state. **Click a column header or any cell to trace that character.**
* **Trace character history**: step through the characters with the arrows, type a number, or click the matrix.
  The tree shows the state of every node:
  * *All most-parsimonious states* (default): branches and node circles are coloured by state; a node that
    takes more than one state in the most-parsimonious reconstructions (MPRs) is **ambiguous** and drawn as a pie, its branch grey;
    bars mark the changes that occur in every MPR.
  * *ACCTRAN* / *DELTRAN*: one MPR with all ambiguity resolved (changes toward the root / toward the tips).
  * Title `Character N` / `Parsimony Score: L` (tree length of that character), plus CI and RI, the list of changes,
    legend of the states, optional node numbers (`Node k`, the same numbers as in the CSV tables), tip states, branch lengths.
  * Hollow circle = tip scored `?`; pie at a tip = polymorphism.
  * **PDF** of the current character, or of **all characters** (one page each).
* **Edit mode** (tick *Edit mode* in the left panel): the matrix becomes editable. Your files are never changed;
  edits live in the session and every trace, table and PDF in this tab uses the edited matrix (Steps 1 and 3-6 still use the
  original files).
  * *Change a state*: click a cell (it turns into a small box, no window), type a digit `0`-`9`, `?` (missing), `-` (inapplicable) or a polymorphism in TNT
    format, e.g. `[01]`, and press Enter (Esc cancels). Edited cells are outlined in blue.
  * *Add / remove characters*: **Add character after selected** inserts a new character (every taxon gets the state typed
    in the box, `?` by default); **Remove selected** deletes the selected character (with confirmation) and renumbers the
    rest.
  * *Names*: give the selected character a name and name its states (`0` = "smooth", ...). Names appear as a tooltip on the
    column header, in the trace summary and changes table, and in the plot (title and legend).
  * **Undo** reverts the last change; **Reset all edits** returns to the original matrix (also undoable).
  * **Export matrix** writes the current matrix as a Phylip file (edited or not; polymorphisms as `[01]`).
    **Export matrix data** writes the character and state names to a .csv (e.g. `matrix_edited_names.csv`).
  * **Import matrix data** (in Edit mode) reads such a .csv back and replaces all names with its contents, so work can
    be continued later: export the matrix and the matrix data, and later load the matrix again (Step 1) and import the data.
* **Character numbering** follows Step 1 (TNT: starts at 0; or R style, starts at 1) and can be changed in the tab; the
  same character stays selected when you switch.
* The trace always uses the native optimizer (exact on polytomies), also when Steps 3-5 were run with TNT.

From R:
```r
tab <- format_matrix_table("matrix.phy", char_base = 1)               # the matrix as taxa x characters
su  <- trace_setup("tree.tre", "matrix.phy", outgroup = "Naja_sp", char_base = 1)
tr  <- trace_character(su, 12, mode = "all")                          # "all", "acctran" or "deltran"
tr$length; tr$ci; tr$ri; tr$changes                                   # steps, indices, changes
plot_character_trace(tr)                                              # tree with the traced character

# editing the matrix from R (same functions the app uses)
m <- read_morpho_matrix("matrix.phy")
m <- matrix_set_state(m, "Naja_sp", 3, "[01]")      # taxon, character position (1 = first), state
m <- matrix_add_character(m, after = 3, state = "?")
m <- matrix_remove_character(m, 1)
m <- matrix_set_char_name(m, 1, "Skull: shape"); m <- matrix_set_state_name(m, 1, "0", "round")
write_phylip_matrix(m, "matrix_edited.phy")
pdf("all.pdf", 11, 8); for (k in 1:su$mm$n_chars) plot_character_trace(trace_character(su, k)); dev.off()
```
`trace_character()` and `native_optimize()` share one engine, so the lengths and changes shown here are the ones in the tables.
CI = (states - 1) / steps and RI = (g - steps) / (g - (states - 1)), with g = taxa scored - size of the commonest state;
both are `NA` when a tip is polymorphic.
Reading a pie: the set of states of an ambiguous node is the union over all MPRs, so not every combination of the
states shown at different ambiguous nodes is itself an MPR.

## What the native optimizer does

* **Exact parsimony on any tree.** Two-pass optimization per character (Fitch on binary trees),
  generalised so that **polytomies** are handled exactly: a node takes the states present in the
  largest number of descendants and adds *k − that count* steps. Polymorphisms (`[01]`) are state sets;
  `?` and `-` take every observed state.
* **`ambiguous = "none"`** (default, TNT-like): only unambiguous changes are reported.
* **`ambiguous = "acctran"`**: true accelerated transformation. Every ambiguity is resolved so that each change
  sits on the most rootward branch possible (reversals are preferred to parallelisms); the result is always a
  most-parsimonious reconstruction (number of changes = tree length).
* **`ambiguous = "deltran"`**: delayed transformation, the mirror image of ACCTRAN. Among all most-parsimonious
  reconstructions it returns the one whose changes sit as close to the tips as possible (parallelisms are preferred
  to reversals). ACCTRAN and DELTRAN differ only in *where* ambiguous changes go, never in the number of steps.
* **`outgroup = c("taxon", ...)`**: roots the tree on a taxon or a clade before optimizing (`set_outgroup()`).
  Tree length does not depend on the root; the placement of changes on the branches next to the root does.
  TNT roots on the first taxon of its matrix; for `method = "tnt"` the outgroup is written first in the matrix
  and the tree is re-rooted on it (one taxon only). The TNT route itself needs a TNT binary and was not run in testing.
* **Matrix parsing.** Header/command lines are recognised by their *exact first word* (`xread`, `nstates`,
  `ccode`, `proc`, `comments`), so taxa such as `Procyon_lotor` are kept. A taxon named exactly `proc` is
  indistinguishable from the TNT command and is dropped.
* **Numeric states only (0-9).** Letter states are rejected with an explicit error (the pipeline identifies
  characters and states by number, as TNT's listing does).

## Installation (loads all dependencies)
```r
source("install_SYNNER.R")   # installs ape, dplyr, shiny, tidyr, tibble if missing, installs the package, attaches everything
run_shiny()
```
Two packaged datasets ship in `inst/extdata`: **Test data 1** (`test_matrix.phy` + `test_tree.tre`) and
**Test data 2** (`test2_matrix.phy` + `test2_tree.tre`). In the app, tick "Use packaged test data" directly under the
input files in Step 1 and choose Test data 1 or 2.

## Tests and test data

```r
testthat::test_local()          # or: devtools::test()
```
The suite compares the optimizer with an independent brute-force enumeration of every most-parsimonious
reconstruction (binary and polytomous trees, polymorphisms, missing data), checks ACCTRAN placement,
the outgroup option (including the Shiny Step 1 server), the matrix parser and the data generator.

To create new test data shaped like the shipped example (same file formats, simulated characters with
phylogenetic signal, ~37% missing, states 0-4):
```sh
Rscript inst/scripts/generate_test_data.R --ntaxa 14 --nchars 785 --seed 1 --outdir sim --prefix sim
# options: --missing P  --polymorphism P  --polytomies N  --maxstates N  --rate R
```
or from R: `source(system.file("scripts", "generate_test_data.R", package = "SYNNER")); generate_test_data(ntaxa = 20, outdir = tempdir())`.
