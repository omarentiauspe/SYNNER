# Installs SYNNER and ALL its dependencies, then loads them.
# Usage:  source("install_SYNNER.R")   (run from the folder containing this file, or the package folder)
deps <- c("ape", "dplyr", "shiny", "tidyr", "tibble")
need <- deps[!vapply(deps, requireNamespace, TRUE, quietly = TRUE)]
if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")
here <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
pkg <- if (file.exists(file.path(here, "DESCRIPTION"))) here else {
  tb <- list.files(here, "^SYNNER.*\\.tar\\.gz$", full.names = TRUE)
  if (!length(tb)) stop("Run from the package folder or next to the package .tar.gz")
  tb[1] }
install.packages(pkg, repos = NULL, type = "source")
for (p in c(deps, "SYNNER")) suppressPackageStartupMessages(library(p, character.only = TRUE))
message("SYNNER loaded with: ", paste(deps, collapse = ", "), ". Run run_shiny() to start.")
