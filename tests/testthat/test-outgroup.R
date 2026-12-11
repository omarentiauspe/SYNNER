tree_txt <- "(((((Amphiesma_stolatum,Xenochrophis_piscator),Afronatrix_anoscopus),(Natrix_natrix,Thamnophis_marcianus)),(Coluber_constrictor,Lampropeltis_getula)),((((Laticauda_colubrina,Notechis_scutatus),Naja_sp),Micrurus_fulvius),((Aparallactus_werneri,Atractaspis_irregularis),Lycophidion_capense)));"

root_children_tips <- function(tr) {
  root <- setdiff(tr$edge[, 1], tr$edge[, 2])
  lapply(tr$edge[tr$edge[, 1] == root, 2], function(n)
    if (n <= length(tr$tip.label)) tr$tip.label[n] else tr$tip.label[ape::prop.part(tr)[[n - length(tr$tip.label)]]])
}

test_that("set_outgroup roots on a single taxon or a monophyletic group, and validates input", {
  tr <- ape::read.tree(text = tree_txt)
  r1 <- set_outgroup(tr, "Naja_sp")
  expect_true(any(vapply(root_children_tips(r1), identical, TRUE, "Naja_sp")))
  expect_equal(sort(r1$tip.label), sort(tr$tip.label))
  og <- c("Laticauda_colubrina", "Notechis_scutatus")
  r2 <- set_outgroup(tr, og)
  expect_true(any(vapply(root_children_tips(r2), function(x) setequal(x, og), TRUE)))
  expect_identical(set_outgroup(tr, NULL), tr)
  expect_error(set_outgroup(tr, "Not_a_taxon"), "not found")
  expect_error(set_outgroup(tr, tr$tip.label), "proper subset")
})

test_that("native_optimize with an outgroup: same tree length, rooted on the outgroup, tree and matrix unchanged otherwise", {
  tr <- ape::read.tree(text = tree_txt); mf <- extdata("test_matrix.phy")
  base <- native_optimize(tr, mf)
  for (og in c("Afronatrix_anoscopus", "Naja_sp")) {
    r <- native_optimize(tr, mf, outgroup = og)
    expect_equal(sum(r$lengths), sum(base$lengths))                         # length does not depend on the root
    expect_equal(r$lengths, base$lengths)
    expect_true(any(vapply(root_children_tips(r$tree), identical, TRUE, og)))
    expect_equal(r$tree$node.label, as.character(seq_len(r$tree$Nnode)))
    expect_true(all(r$changes$Species %in% c(r$tree$tip.label, paste("Node", seq_len(r$tree$Nnode)))))
  }
  # rooting TNT-style on the first matrix taxon changes only root-adjacent placements, not the bulk of the result
  r <- native_optimize(tr, mf, outgroup = "Afronatrix_anoscopus")
  expect_gt(nrow(r$changes), 0.9 * nrow(base$changes))
  expect_lt(nrow(r$changes), 1.1 * nrow(base$changes))
})

test_that("a multi-taxon outgroup is accepted when it forms a clade, and rejected for unknown taxa", {
  tr <- ape::read.tree(text = tree_txt); mf <- extdata("test_matrix.phy")
  og <- c("Aparallactus_werneri", "Atractaspis_irregularis", "Lycophidion_capense")
  r <- native_optimize(tr, mf, outgroup = og)
  expect_true(any(vapply(root_children_tips(r$tree), function(x) setequal(x, og), TRUE)))
  expect_error(native_optimize(tr, mf, outgroup = "nope"), "not found")
})

test_that("the outgroup also works with ACCTRAN and through synner_optimize()", {
  tf <- tempfile(fileext = ".tre"); writeLines(tree_txt, tf)
  r <- synner_optimize(tf, extdata("test_matrix.phy"), method = "native", ambiguous = "acctran", outgroup = "Naja_sp")
  expect_equal(nrow(r$changes), 284)
  expect_true(any(vapply(root_children_tips(r$tree), identical, TRUE, "Naja_sp")))
})

test_that("create_tnt_files(outgroup=) writes the outgroup first in the matrix and re-roots the tree", {
  tr <- ape::read.tree(text = tree_txt)
  res <- create_tnt_files(extdata("test_matrix.phy"), tr, format = "phylip", outgroup = "Naja_sp")
  first_row <- res$char_block[4]                                          # after "xread", "<nchar> <ntaxa>", ""
  expect_match(first_row, "^Naja_sp ")
  expect_equal(length(res$char_block[grepl("^[A-Z][a-z]+_[a-z]+ ", res$char_block)]), 14)
  tnt_tree <- ape::read.tree(text = gsub(" ", ",", res$tree_block[2]))
  expect_true(any(vapply(root_children_tips(tnt_tree), identical, TRUE, "Naja_sp")))
  expect_error(create_tnt_files(extdata("test_matrix.phy"), tr, format = "phylip", outgroup = "zzz"), "not found in the matrix")
  # default behaviour unchanged: original row order
  res0 <- create_tnt_files(extdata("test_matrix.phy"), tr, format = "phylip")
  expect_match(res0$char_block[4], "^Afronatrix_anoscopus ")
})
