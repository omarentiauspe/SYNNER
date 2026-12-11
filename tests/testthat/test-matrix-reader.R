test_that("taxa whose names merely START with a command word are kept (Procyon, Commersonia, ...)", {
  f <- write_lines_tmp(c("xread", "6 1", "", "Procyon_lotor 0", "Procellaria 0", "Commersonia 1",
                         "Ccode_sp 1", "Nstates_sp 0", "Xreadia 1", "", ";", "proc /;", "comments 0", ";"), ".tnt")
  mm <- read_morpho_matrix(f)
  expect_equal(mm$taxa, c("Procyon_lotor", "Procellaria", "Commersonia", "Ccode_sp", "Nstates_sp", "Xreadia"))
  expect_equal(mm$n_chars, 1)
})

test_that("only exact command words are dropped: proc, proc /;, proc/;, xread, nstates, ccode, comments", {
  f <- write_lines_tmp(c("xread", "'a quoted comment'", "nstates 32;", "ccode + 0 1;", "2 1", "",
                         "Alpha 0", "Beta 1", ";", "proc /;", "PROC/;", "proc", "comments 0", "&[num]"), ".tnt")
  expect_equal(read_morpho_matrix(f)$taxa, c("Alpha", "Beta"))
})

test_that("a taxon named exactly 'proc' is (by design) treated as the TNT command", {
  f <- write_lines_tmp(c("3 1", "proc 0", "Procyon 0", "Other 1"))
  expect_equal(read_morpho_matrix(f)$taxa, c("Procyon", "Other"))
})

test_that("polymorphisms and missing symbols are parsed", {
  f <- write_lines_tmp(c("2 4", "A 0[01]?-", "B 1[12]10"))
  mm <- read_morpho_matrix(f)
  expect_equal(mm$chars$A[[2]], c("0", "1"))
  expect_equal(mm$chars$A[[3]], "?"); expect_equal(mm$chars$A[[4]], "-")
  expect_equal(mm$n_chars, 4)
})

test_that("letter states fail loudly instead of becoming NA", {
  f <- write_lines_tmp(c("2 2", "A 0a", "B 1B"))
  expect_error(read_morpho_matrix(f), "Unsupported state symbol")
})

test_that("rows with different numbers of characters are rejected", {
  expect_error(read_morpho_matrix(write_lines_tmp(c("2 3", "A 010", "B 01"))), "different numbers of characters")
})

test_that("the shipped matrices are Phylip files that read cleanly", {
  p <- read_morpho_matrix(extdata("test_matrix.phy"))
  expect_equal(p$n_chars, 785); expect_length(p$taxa, 14)
})

test_that("create_tnt_files reads files with the same filter (keeps Procyon, drops the header)", {
  f <- write_lines_tmp(c("2 2", "Procyon_lotor 01", "Canis 10"))
  tr <- ape::read.tree(text = "(Procyon_lotor,Canis);")
  res <- create_tnt_files(f, tr, format = "phylip")
  expect_true(any(grepl("^Procyon_lotor 01$", res$char_block)))
  expect_equal(res$char_block[1:2], c("xread", "2 2"))
})
