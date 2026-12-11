#!/usr/bin/env Rscript
# ==============================================================================
# generate_test_data.R -- simulate test data shaped like inst/extdata
#
# Writes four files in the same formats as the shipped test data:
#   <prefix>_matrix.phy   Phylip matrix   ("ntaxa nchars" header, name + sequence rows)
#   <prefix>_matrix.tnt   TNT matrix      (xread ... proc /; comments 0 ;)
#   <prefix>_tree.tre     Newick tree
#   <prefix>_tree.tnt     TNT tree        (tread ... proc / ;)
#
# Characters are simulated on a random tree under an equal-rates Mk-like model, so
# they carry real phylogenetic signal (not noise). The defaults reproduce the
# shape of the shipped example: 14 taxa, 785 characters, states 0-4, ~37% missing
# cells that are concentrated in some taxa/characters, no polymorphisms.
#
# Command line:
#   Rscript generate_test_data.R --ntaxa 14 --nchars 785 --seed 1 --outdir . \
#       --prefix sim --missing 0.37 --polymorphism 0 --polytomies 0
# From R:
#   source("generate_test_data.R"); generate_test_data(ntaxa = 20, outdir = tempdir())
#
# Options
#   --ntaxa N          number of terminals                          (default 14)
#   --nchars N         number of characters                         (default 785)
#   --seed N           random seed                                  (default 1)
#   --outdir DIR       output directory                             (default .)
#   --prefix STR       file name prefix                             (default sim)
#   --missing P        overall proportion of '?' cells (0-0.95)     (default 0.37)
#   --polymorphism P   proportion of observed cells written as [xy] (default 0)
#   --polytomies N     number of internal branches collapsed into polytomies (default 0)
#   --maxstates N      maximum number of states per character (2-10) (default 5)
#   --rate R           mean number of changes per branch per character (default 0.03, which gives
#                      about the same share of variable characters as the shipped example)
# ==============================================================================

suppressPackageStartupMessages(library(ape))

# Random "Genus_species" names (unique)
.random_names <- function(n) {
  syl <- c("a","e","i","o","u","ba","ca","da","fa","ga","la","ma","na","pa","ra","sa","ta","va","xe","zo",
           "chi","pho","tri","ly","cro","mi","ne","do")
  mk <- function(k) paste0(toupper(substr(p <- paste(sample(syl, k, TRUE), collapse = ""), 1, 1)), substring(p, 2))
  nm <- character(0)
  while (length(nm) < n) {
    cand <- paste0(mk(sample(2:3, 1)), "_", tolower(mk(sample(2:3, 1))))
    if (!cand %in% nm) nm <- c(nm, cand)
  }
  nm
}

# Missing-data mask with a target overall rate, concentrated in some taxa and characters
.missing_mask <- function(ntaxa, nchars, target) {
  if (target <= 0) return(matrix(FALSE, ntaxa, nchars))
  a <- rbeta(ntaxa, 1.2, 2.5); b <- rbeta(nchars, 0.8, 1.5)
  raw <- outer(a, b)
  f <- function(s) mean(pmin(0.97, s * raw)) - target
  s <- uniroot(f, c(1e-6, 1e4))$root
  matrix(runif(ntaxa * nchars) < pmin(0.97, s * raw), ntaxa, nchars)
}

#' Generate test data similar to the shipped example
#' @return (invisibly) a list with the tree, the character matrix and the written file paths
generate_test_data <- function(ntaxa = 14, nchars = 785, seed = 1, outdir = ".", prefix = "sim",
                               missing = 0.37, polymorphism = 0, polytomies = 0, maxstates = 5, rate = 0.03) {
  stopifnot(ntaxa >= 4, nchars >= 1, missing >= 0, missing <= 0.95, polymorphism >= 0, polymorphism < 1,
            maxstates >= 2, maxstates <= 10)
  set.seed(seed)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  # tree: random bifurcating topology, optionally with collapsed branches
  tree <- rtree(ntaxa, br = function(n) rexp(n, 5))
  tree$tip.label <- sample(.random_names(ntaxa))
  if (polytomies > 0) {
    internal <- which(tree$edge[, 2] > ntaxa)
    k <- sample(internal, min(polytomies, length(internal)))
    tree$edge.length[k] <- 0
    tree <- di2multi(tree)
  }
  tree$edge.length <- NULL
  tree <- reorder(tree, "cladewise")

  # characters: number of states ~ mostly binary, with some 3-5 state characters
  w <- c(0.62, 0.22, 0.10, 0.04, 0.02, rep(0.0033, 5))[seq_len(maxstates - 1)]
  ns <- sample(2:maxstates, nchars, TRUE, prob = w / sum(w))
  sim_tree <- tree; sim_tree$edge.length <- rep(1, nrow(tree$edge))
  grid <- matrix("", ntaxa, nchars, dimnames = list(tree$tip.label, NULL))
  for (j in seq_len(nchars)) {
    r <- rgamma(1, shape = 0.5, scale = rate / 0.5)                    # rate heterogeneity among characters
    grid[, j] <- as.character(rTraitDisc(sim_tree, model = "ER", k = ns[j], rate = max(r, 1e-4),
                                         states = as.character(0:(ns[j] - 1)), root.state = 1))
  }
  # polymorphisms (optional) and missing data
  if (polymorphism > 0) {
    poly <- matrix(runif(ntaxa * nchars) < polymorphism, ntaxa, nchars)
    for (idx in which(poly)) {
      s <- as.integer(grid[idx]); cand <- setdiff(0:(ns[(idx - 1) %/% ntaxa + 1] - 1), s)
      other <- cand[sample.int(length(cand), 1)]
      grid[idx] <- paste0("[", paste(sort(c(s, other)), collapse = ""), "]")
    }
  }
  grid[.missing_mask(ntaxa, nchars, missing)] <- "?"
  # every character must keep at least one observed state
  for (j in which(colSums(grid != "?") == 0)) grid[sample(ntaxa, 1), j] <- "0"

  seqs <- apply(grid, 1, paste, collapse = "")                          # one string per taxon
  seqs <- seqs[order(names(seqs))]                                      # matrix rows in alphabetical order, as in the example
  files <- file.path(outdir, paste0(prefix, c("_matrix.phy", "_matrix.tnt", "_tree.tre", "_tree.tnt")))
  names(files) <- c("matrix_phy", "matrix_tnt", "tree_newick", "tree_tnt")

  writeLines(c(paste(ntaxa, nchars), paste(names(seqs), seqs)), files[["matrix_phy"]])
  writeLines(c("xread", paste(nchars, ntaxa), "", paste(names(seqs), seqs), "", ";", "proc /;", "comments 0", ";"),
             files[["matrix_tnt"]])
  nwk <- write.tree(tree)
  writeLines(nwk, files[["tree_newick"]])
  writeLines(c("tread", gsub(",", " ", nwk), ";", "proc /", ";"), files[["tree_tnt"]])

  message(sprintf("Wrote %d taxa x %d characters (%.0f%% missing) to %s", ntaxa, nchars,
                  100 * mean(grid == "?"), normalizePath(outdir)))
  invisible(list(tree = tree, matrix = grid, files = files))
}

# ---- command-line entry point (only when run with Rscript, not when source()d) ----
if (sys.nframe() == 0L && !interactive()) {
  a <- commandArgs(trailingOnly = TRUE)
  opt <- list(ntaxa = 14, nchars = 785, seed = 1, outdir = ".", prefix = "sim",
              missing = 0.37, polymorphism = 0, polytomies = 0, maxstates = 5, rate = 0.03)
  i <- 1
  while (i <= length(a)) {
    key <- sub("^--", "", a[i])
    if (!grepl("^--", a[i]) || !key %in% names(opt) || i == length(a))
      stop("Usage: Rscript generate_test_data.R [--ntaxa N] [--nchars N] [--seed N] [--outdir DIR] ",
           "[--prefix STR] [--missing P] [--polymorphism P] [--polytomies N] [--maxstates N] [--rate R]")
    opt[[key]] <- if (key %in% c("outdir", "prefix")) a[i + 1] else as.numeric(a[i + 1])
    i <- i + 2
  }
  do.call(generate_test_data, opt)
}
