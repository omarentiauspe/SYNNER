# SYNNER: Optimizing, classifying and plotting character state changes on phylogenetic trees

[![language](https://img.shields.io/badge/language-R-1f65b7?logo=r&logoColor=white)](https://www.r-project.org/)
[![author](https://img.shields.io/badge/author-O.M.%20Entiauspe--Neto-0a7bbb?logo=googlescholar&logoColor=white)](https://scholar.google.com/citations?user=Wxmqr_wAAAAJ&hl=en&oi=ao)
[![license](https://img.shields.io/badge/license-AGPL--3.0-2ea44f)](LICENSE)

![SYNNER](SYNNER.png)

**SYNNER** (SYNapomorphy braNch plottER) is an R package to map discrete phenotypic characters onto a fixed phylogenetic topology and plot the resulting character state changes changes (apomorphies). It includes (1) a native parsimony optimizer written in R, with all-MPR, ACCTRAN and DELTRAN reconstructions, or an interface to TNT (`apo`); (2) tracing of individual characters, with tree length, CI and RI; (3) editing and export of phenotypic matrices; and (4) publication-ready PDF figures. Every step runs from R or from a Shiny graphical interface.

Copyright (c) Omar M. Entiauspe-Neto 2026

## Cite

If you use **SYNNER**, please cite:

- Entiauspe-Neto OM (2025) SYNNER: an R/Shiny package for parsimony character optimization. Under review at Evolutionary Bioinformatics. https://github.com/omarentiauspe/SYNNER

If you use the TNT route, please also cite:

- Goloboff PA, Morales ME (2023) TNT version 1.6, with a graphical interface for MacOS and Linux, including new routines in parallel. Cladistics, 39(2), 144-153.

## Installation

**SYNNER** can be installed directly from GitHub:

```r
install.packages("remotes")                      # once
remotes::install_github("omarentiauspe/SYNNER")  # also installs ape, dplyr, shiny, tidyr, tibble
library(SYNNER)
run_shiny()                                      # opens the graphical interface
```

R (>= 3.5.0) is the only requirement for the native optimizer. The TNT route also needs a [TNT](https://www.lillo.org.ar/phylogeny/tnt/) binary.

## Usage

For detailed tutorials and examples, please refer to the [Guide](Guide/README.md):

- [Quick start](Guide/README.md#quick-start-graphical-interface): Running the packaged test data, from the graphical interface or from the command line.
- [The pipeline](Guide/README.md#the-pipeline): The seven steps of the interface and the R functions behind each one.
- [Native optimizer](Guide/README.md#native-optimizer): Fitch-type parsimony on polytomous trees, ACCTRAN, DELTRAN, outgroup rooting, CI and RI.
- [Matrix editing](Guide/README.md#matrix-editing): Changing states, adding or removing characters, naming characters and states, exporting matrices.
- [Output](Guide/README.md#output): Tables of changes, labelled trees and figures.

## License

SYNNER is released under the [Affero General Public License (AGPL) ](LICENSE).
