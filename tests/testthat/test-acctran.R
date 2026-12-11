test_that("ACCTRAN moves an ambiguous change to the most rootward branch", {
  # ((A=1,B=?),C=0): the 0->1 change can sit on the branch to (A,B) or on tip A.
  m <- write_lines_tmp(c("3 1", "A 1", "B ?", "C 0"))
  tr <- ape::read.tree(text = "((A,B),C);")
  expect_equal(nrow(native_optimize(tr, m, "none")$changes), 0)            # ambiguous: not reported by default
  r <- native_optimize(tr, m, "acctran")$changes
  expect_equal(r$Species, "Node 2")                                         # accelerated: on the basal branch, not on tip A
  expect_equal(c(r$State_From, r$State_To), c(0L, 1L))
})

test_that("ACCTRAN prefers a reversal to parallel changes", {
  # (((A=1,B=0),C=1),D=0): gain on the branch to ((A,B),C) followed by a loss on B, instead of two independent gains/losses at the tips
  m <- write_lines_tmp(c("4 1", "A 1", "B 0", "C 1", "D 0"))
  r <- native_optimize(ape::read.tree(text = "(((A,B),C),D);"), m, "acctran")$changes
  expect_equal(sort(r$Species), c("B", "Node 2"))
  expect_equal(r$State_To[r$Species == "Node 2"], 1L)
  expect_equal(r$State_To[r$Species == "B"], 0L)
})

test_that("ACCTRAN always returns a most-parsimonious, tip-compatible reconstruction placed as early as possible", {
  set.seed(21)
  for (poly in c(FALSE, TRUE)) for (i in 1:40) {
    nt <- sample(5:7, 1); tr <- bf_random_tree(nt, poly); ns <- sample(2:3, 1)
    univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
    ix <- .tree_index(tr); fo <- .optimize_character(ix, ts, univ); bf <- bf_mpr(tr, ts, univ)
    lab <- univ[.acctran_states(ix, fo$prelim)]
    changed <- lab[tr$edge[, 1]] != lab[tr$edge[, 2]]
    expect_equal(sum(changed), bf$length)                                   # an MPR
    expect_true(all(mapply(function(l, s) l %in% s, lab[seq_len(nt)], ts))) # respects tip data / polymorphisms
    expect_equal(sum(bf$depth[tr$edge[, 2]][changed]), bf$min_depth_sum)   # accelerated: minimum total branch depth of all MPRs
  }
})

test_that("ACCTRAN on the shipped data: one change per step, no NA, superset of the unambiguous changes", {
  tr <- ape::read.tree(extdata("test_tree.tre")); mf <- extdata("test_matrix.phy")
  a <- native_optimize(tr, mf, "acctran"); n <- native_optimize(tr, mf, "none")
  expect_equal(nrow(a$changes), sum(a$lengths))
  expect_false(anyNA(a$changes))
  key <- function(d) paste(d$Species, d$Character, d$State_From, d$State_To)
  expect_true(all(key(n$changes) %in% key(a$changes)))
  expect_equal(a$lengths, n$lengths)
})

test_that("synner_optimize passes the ambiguity option through", {
  r <- synner_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"), method = "native", ambiguous = "acctran")
  expect_equal(nrow(r$changes), 284)
})

# ---------------------------------------------------------------- DELTRAN ----

test_that("DELTRAN delays an ambiguous change to the tips", {
  # ((A=1,B=?),C=0): the 0->1 change can sit on the branch to (A,B) or on tip A.
  m <- write_lines_tmp(c("3 1", "A 1", "B ?", "C 0"))
  tr <- ape::read.tree(text = "((A,B),C);")
  r <- native_optimize(tr, m, "deltran")$changes
  expect_equal(r$Species, "A")                                              # delayed: on tip A, not on the basal branch
  expect_equal(c(r$State_From, r$State_To), c(0L, 1L))
})

test_that("DELTRAN prefers parallel changes to a reversal (the opposite of ACCTRAN)", {
  # (((A=1,B=0),C=1),D=0): ACCTRAN = gain on ((A,B),C) + loss on B; DELTRAN = independent gains on A and C
  m <- write_lines_tmp(c("4 1", "A 1", "B 0", "C 1", "D 0"))
  tr <- ape::read.tree(text = "(((A,B),C),D);")
  r <- native_optimize(tr, m, "deltran")$changes
  expect_equal(sort(r$Species), c("A", "C"))
  expect_true(all(r$State_From == 0L & r$State_To == 1L))
  expect_equal(nrow(native_optimize(tr, m, "acctran")$changes), nrow(r))    # same number of steps
})

test_that("DELTRAN always returns a most-parsimonious, tip-compatible reconstruction with changes delayed as far as possible", {
  set.seed(22)
  for (poly in c(FALSE, TRUE)) for (i in 1:40) {
    nt <- sample(5:7, 1); tr <- bf_random_tree(nt, poly); ns <- sample(2:3, 1)
    univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
    ix <- .tree_index(tr); fo <- .optimize_character(ix, ts, univ); bf <- bf_mpr(tr, ts, univ)
    lab <- univ[.deltran_states(ix, fo$cost)]
    changed <- lab[tr$edge[, 1]] != lab[tr$edge[, 2]]
    expect_equal(sum(changed), bf$length)                                   # an MPR
    expect_true(all(mapply(function(l, s) l %in% s, lab[seq_len(nt)], ts))) # respects tip data / polymorphisms
    expect_equal(sum(bf$depth[tr$edge[, 2]][changed]), bf$max_depth_sum)   # delayed: maximum total branch depth of all MPRs
  }
})

test_that("ACCTRAN and DELTRAN differ in placement only, never in length; the unambiguous changes are in both", {
  tr <- ape::read.tree(extdata("test_tree.tre")); mf <- extdata("test_matrix.phy")
  a <- native_optimize(tr, mf, "acctran"); d <- native_optimize(tr, mf, "deltran"); n <- native_optimize(tr, mf, "none")
  expect_equal(nrow(d$changes), sum(d$lengths)); expect_false(anyNA(d$changes))
  expect_equal(d$lengths, a$lengths); expect_equal(d$lengths, n$lengths)
  # an unambiguous change lies on the same branch in every MPR; only its From label can differ,
  # because the parent state may itself be an ambiguous set that each method resolves differently
  bk <- function(x) paste(x$Species, x$Character)
  expect_true(all(bk(n$changes) %in% bk(d$changes)))
  expect_true(all(bk(n$changes) %in% bk(a$changes)))
})

test_that("synner_optimize passes 'deltran' through and invalid options are rejected", {
  r <- synner_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"), method = "native", ambiguous = "deltran")
  expect_equal(nrow(r$changes), 284)
  expect_error(native_optimize(ape::read.tree(extdata("test_tree.tre")), extdata("test_matrix.phy"), "bogus"))
})
