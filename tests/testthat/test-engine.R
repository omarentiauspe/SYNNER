# Engine = exact parsimony for ONE character (Fitch on binary trees, generalised to polytomies)

check_engine_vs_bruteforce <- function(polytomous, n, seed) {
  set.seed(seed)
  for (i in seq_len(n)) {
    nt <- sample(5:7, 1); tr <- bf_random_tree(nt, polytomous)
    ns <- sample(2:3, 1); univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
    fo <- .optimize_character(.tree_index(tr), ts, univ); bf <- bf_mpr(tr, ts, univ)
    label <- sprintf("[trial %d: %s]", i, ape::write.tree(tr))
    expect_equal(fo$length, bf$length, label = paste("length", label))
    for (nd in (nt + 1):(nt + tr$Nnode))
      expect_identical(univ[fo$final[nd, ]], bf$sets[[nd]], label = paste("final set of node", nd, label))
    # reported changes (disjoint final sets) must be changes in EVERY MPR (soundness)
    disjoint <- vapply(seq_len(nrow(tr$edge)), function(e)
      !any(fo$final[tr$edge[e, 1], ] & fo$final[tr$edge[e, 2], ]), TRUE)
    expect_false(any(disjoint & !bf$always), label = paste("sound changes", label))
  }
}

test_that("binary trees: length, per-node state sets and unambiguous changes match brute force", {
  check_engine_vs_bruteforce(polytomous = FALSE, n = 60, seed = 11)
})

test_that("polytomous trees: length, per-node state sets and unambiguous changes match brute force", {
  check_engine_vs_bruteforce(polytomous = TRUE, n = 60, seed = 12)
})

test_that("polytomy lengths are exact (the old binary-only Fitch under-counted them)", {
  m1 <- write_lines_tmp(c("4 1", "A 0", "B 1", "C 2", "D 0"))
  expect_equal(native_optimize(ape::read.tree(text = "(A,B,C,D);"), m1)$lengths, 2)
  m2 <- write_lines_tmp(c("6 1", "A 0", "B 1", "C 2", "D 3", "E 4", "F 5"))
  expect_equal(native_optimize(ape::read.tree(text = "(A,B,C,D,E,F);"), m2)$lengths, 5)
  # polytomy with a clear majority: 0,0,0,1 -> one step, and the 1 is the change
  m3 <- write_lines_tmp(c("5 1", "A 0", "B 0", "C 0", "D 1", "E 0"))
  r <- native_optimize(ape::read.tree(text = "((A,B,C,D),E);"), m3)
  expect_equal(r$lengths, 1)
  expect_equal(r$changes$Species, "D"); expect_equal(r$changes$State_From, 0L); expect_equal(r$changes$State_To, 1L)
})

test_that("a tree with a basal polytomy (unrooted Newick) is handled", {
  m <- write_lines_tmp(c("6 1", "A 0", "B 0", "C 1", "D 1", "E 0", "F 1"))
  expect_equal(native_optimize(ape::read.tree(text = "((A,B),(C,D),(E,F));"), m)$lengths, 2)
})

test_that("missing and inapplicable symbols take every observed state; all-missing characters are skipped", {
  m <- write_lines_tmp(c("4 3", "A 0?1", "B 0?1", "C 0?2", "D 0?2"))
  r <- native_optimize(ape::read.tree(text = "((A,B),(C,D));"), m)
  expect_equal(r$lengths, c(0, 0, 1))
  m2 <- write_lines_tmp(c("4 1", "A 0", "B -", "C 1", "D 1"))   # '-' behaves like '?'
  expect_equal(native_optimize(ape::read.tree(text = "((A,B),(C,D));"), m2)$lengths, 1)
})

test_that("input validation", {
  m <- write_lines_tmp(c("2 1", "A 0", "B 1"))
  expect_error(native_optimize(ape::read.tree(text = "(A,C);"), m), "absent from matrix")
  expect_error(native_optimize(ape::read.tree(text = "(A,B);"), m, ambiguous = "bogus"))
})

test_that("char_base shifts the character numbering", {
  m <- write_lines_tmp(c("4 1", "A 0", "B 0", "C 1", "D 1"))
  tr <- ape::read.tree(text = "(((A,B),(C,D)),X);"); m <- write_lines_tmp(c("5 1", "A 0", "B 0", "C 1", "D 1", "X 0"))
  expect_equal(native_optimize(tr, m, char_base = 0)$changes$Character, 0)
  expect_equal(native_optimize(tr, m, char_base = 1)$changes$Character, 1)
})

test_that("node labels follow 'Node k' = k-th internal node", {
  tr <- ape::read.tree(text = "(((A,B),(C,D)),X);"); m <- write_lines_tmp(c("5 1", "A 0", "B 0", "C 1", "D 1", "X 0"))
  r <- native_optimize(tr, m)
  expect_equal(r$tree$node.label, as.character(seq_len(r$tree$Nnode)))
  expect_true(all(r$changes$Species %in% c(r$tree$tip.label, paste("Node", seq_len(r$tree$Nnode)))))
})

test_that("TNT-like rule is exact: a branch is reported if and only if EVERY MPR changes on it", {
  set.seed(7)
  for (poly in c(FALSE, TRUE)) for (i in 1:40) {
    nt <- sample(5:7, 1); tr <- bf_random_tree(nt, poly); ns <- sample(2:3, 1)
    univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
    ix <- .tree_index(tr); fo <- .optimize_character(ix, ts, univ); bf <- bf_mpr(tr, ts, univ)
    rule <- vapply(seq_len(nrow(tr$edge)), function(e)
      !any(fo$final[tr$edge[e, 1], ] & fo$final[tr$edge[e, 2], ]), TRUE)
    expect_identical(rule, bf$always)                                   # sound AND complete
    expect_identical(lapply(seq_len(ix$N), function(n) univ[fo$final[n, ]]), bf$sets)   # final sets = exact MPR state sets
  }
})
