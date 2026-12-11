# SYNNER

**Optimize morphological characters on a phylogenetic tree and plot the changes (apomorphies) on it.**

![image](https://github.com/omarentiauspe/SYNNER/blob/main/SYNNER.png)

SYNNER (SYNapomorphy braNch plottER) is an R package that provides a pipeline native algorithms for character parsing, optimization, and visualization. The package handles character matrices and trees, runs a native or TNT analysis for character optimization, and classifies and processes the output for a graphical representation. A Shiny-based graphical user interface (GUI) allows users to interact with the pipeline without command-line R scripting. Outputs include editable matrices, individual character tracing, and high-resolution .pdf and .png figures suitable for scientific publication, with expanded control over graphic elements such as branch subsampling, plot size, and legend display. 

Two ways to optimize:

- **Native** – a parsimony optimizer written in R. No other software needed.
- **TNT** – runs TNT (`apo`) for you and reads its output. Needs a TNT binary.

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

## Citation

Entiauspe-Neto, O.M. (2025). *SYNNER: an R/Shiny package for parsimony character optimization*. Under Review at Evolutionary Bioinformatics. GitHub: https://github.com/omarentiauspe/SYNNER

License: MIT
