# Regression anchors on the shipped example (14 snake taxa x 785 characters).
# 284 steps / 180 unambiguous changes are the values produced by the previous
# package version (SYNNER Charlie 1.3.1) on this bifurcating tree; the engine is
# unchanged for binary trees, so they must not move.
test_that("shipped data: tree length and unambiguous changes are unchanged for binary trees", {
  tr <- ape::read.tree(extdata("test_tree.tre"))
  r <- native_optimize(tr, extdata("test_matrix.phy"))
  expect_equal(sum(r$lengths), 284)
  expect_equal(nrow(r$changes), 180)
  expect_equal(sum(r$lengths == 0), 644)
  expect_equal(r$changes[1:3, "Species"], c("Naja_sp", "Aparallactus_werneri", "Micrurus_fulvius"))
  expect_equal(r$changes[1:3, "Character"], c(1, 1, 3))
  expect_equal(unname(unlist(r$changes[1, c("State_From", "State_To")])), c(1L, 0L))
  expect_equal(names(r$changes), c("Species", "Character", "State_From", "State_To"))
})

test_that("shipped data: matrix given as a path or as an object gives the same result", {
  ref <- native_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"))
  expect_false(file.exists(extdata("test_matrix.tnt")))                  # packaged data is Phylip + Newick only
  mm <- read_morpho_matrix(extdata("test_matrix.phy"))                   # matrix object instead of a path
  expect_identical(native_optimize(extdata("test_tree.tre"), mm)$changes, ref$changes)
})

test_that("output is directly usable by the plotting function", {
  r <- native_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"))
  old <- setwd(tempdir()); pdf(NULL)                                     # the plot function writes a CSV into the working directory
  on.exit({ dev.off(); setwd(old) })
  expect_no_error(plot_tree_with_synapomorphies(r$tree, r$changes))
})

test_that("Test data 2 ships and runs: 14 taxa x 10 characters, taxa match the tree", {
  tr <- ape::read.tree(extdata("test2_tree.tre"))
  mm <- read_morpho_matrix(extdata("test2_matrix.phy"))
  expect_equal(mm$n_chars, 10)
  expect_setequal(mm$taxa, tr$tip.label)
  r <- native_optimize(tr, extdata("test2_matrix.phy"))
  expect_equal(length(r$lengths), 10)
})
