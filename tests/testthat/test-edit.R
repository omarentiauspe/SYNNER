# Editing the phenotypic matrix (12_edit.R) and its use in "Step 2: Matrix & Trace"

app_dir_t <- system.file("shiny", package = "SYNNER")

edit_fixture <- function() {
  f <- write_lines_tmp(c("3 3", "A 010", "B 1?1", "C 0[01]1"))
  read_morpho_matrix(f)
}

test_that("matrix_set_state accepts digits, ?, - and [01]; rejects anything else", {
  m <- edit_fixture()
  m2 <- matrix_set_state(m, "A", 1, "1")
  expect_equal(m2$chars$A[[1]], "1")
  expect_equal(matrix_set_state(m, 1, 2, "[10]")$chars$A[[2]], c("0", "1"))     # sorted, TNT bracket format
  expect_equal(matrix_set_state(m, "B", 3, "-")$chars$B[[3]], "-")
  expect_equal(matrix_set_state(m, "B", 3, " ? ")$chars$B[[3]], "?")
  expect_error(matrix_set_state(m, "A", 1, "x"), "not a valid state")
  expect_error(matrix_set_state(m, "A", 1, "{01}"), "not a valid state")
  expect_error(matrix_set_state(m, "A", 1, "12"), "not a valid state")
  expect_error(matrix_set_state(m, "A", 1, ""), "not a valid state")
  expect_error(matrix_set_state(m, "Z", 1, "0"), "Unknown taxon")
  expect_error(matrix_set_state(m, "A", 4, "0"), "between 1 and 3")
  expect_equal(m$chars$A[[1]], "0")                                              # the input is never modified
})

test_that("edited cells are flagged", {
  m <- matrix_set_state(edit_fixture(), "B", 2, "1")
  expect_equal(dim(m$edited), c(3, 3)); expect_equal(sum(m$edited), 1); expect_true(m$edited[2, 2])
})

test_that("adding a character inserts it after the chosen position for every taxon", {
  m <- edit_fixture()
  m <- matrix_set_char_name(m, 2, "second")
  a <- matrix_add_character(m, after = 1, state = "[01]")
  expect_equal(a$n_chars, 4)
  expect_equal(unname(format_matrix_table(a)["A", ]), c("0", "[01]", "1", "0"))
  expect_equal(a$char_names, c("", "", "second", ""))                            # names move with their characters
  expect_equal(length(a$state_names), 4); expect_equal(dim(a$edited), c(3, 4))
  expect_true(all(a$edited[, 2])); expect_false(any(a$edited[, -2]))
  expect_equal(unname(format_matrix_table(matrix_add_character(m, after = 0))["A", ]), c("?", "0", "1", "0"))
  expect_equal(unname(format_matrix_table(matrix_add_character(m))["A", ]), c("0", "1", "0", "?"))
  expect_error(matrix_add_character(m, after = 9), "between 0 and 3")
  expect_error(matrix_add_character(m, state = "z"), "not a valid state")
})

test_that("removing a character renumbers the rest and keeps names and flags in step", {
  m <- edit_fixture()
  m <- matrix_set_char_name(m, 3, "third"); m <- matrix_set_state_name(m, 3, "1", "present")
  m <- matrix_set_state(m, "A", 3, "0")
  r <- matrix_remove_character(m, 1)
  expect_equal(r$n_chars, 2)
  expect_equal(unname(format_matrix_table(r)["B", ]), c("?", "1"))
  expect_equal(r$char_names, c("", "third")); expect_equal(r$state_names[[2]], c("1" = "present"))
  expect_equal(dim(r$edited), c(3, 2)); expect_true(r$edited[1, 2])
  expect_error(matrix_remove_character(matrix_remove_character(r, 1), 1), "last remaining")
  expect_error(matrix_remove_character(m, 7), "between 1 and 3")
})

test_that("character and state names: set, clean, replace, remove", {
  m <- edit_fixture()
  m <- matrix_set_char_name(m, 1, "  Skull:\n shape  ")
  expect_equal(m$char_names[1], "Skull: shape")
  m <- matrix_set_state_name(m, 1, "0", "round"); m <- matrix_set_state_name(m, 1, "1", "flat")
  expect_equal(m$state_names[[1]], c("0" = "round", "1" = "flat"))
  m <- matrix_set_state_name(m, 1, "0", "oval"); expect_equal(unname(m$state_names[[1]]["0"]), "oval")
  m <- matrix_set_state_name(m, 1, "0", ""); expect_equal(names(m$state_names[[1]]), "1")   # empty name removes it
  expect_error(matrix_set_state_name(m, 1, "a", "x"), "0-9")
  expect_equal(nchar(matrix_set_char_name(m, 2, strrep("x", 500))$char_names[2]), 200)
})

test_that("write_phylip_matrix writes a Phylip file that reads back identically", {
  m <- edit_fixture(); m <- matrix_add_character(m, after = 3, state = "[012]")
  f <- tempfile(fileext = ".phy"); expect_equal(write_phylip_matrix(m, f), f)
  ln <- readLines(f)
  expect_equal(ln[1], "3 4"); expect_equal(ln[4], "C 0[01]1[012]")
  back <- read_morpho_matrix(f)
  expect_equal(back$taxa, m$taxa); expect_equal(back$n_chars, 4); expect_identical(back$chars, m$chars)
  # the shipped matrix survives a round trip
  p <- read_morpho_matrix(extdata("test_matrix.phy")); g <- tempfile(fileext = ".phy")
  write_phylip_matrix(p, g); expect_identical(read_morpho_matrix(g)$chars, p$chars)
})

test_that("write_matrix_names lists named characters and states", {
  m <- edit_fixture(); f <- tempfile(fileext = ".csv")
  write_matrix_names(m, f); expect_equal(nrow(utils::read.csv(f)), 0)
  m <- matrix_set_char_name(m, 2, "Eye"); m <- matrix_set_state_name(m, 2, "1", "large")
  m <- matrix_set_char_name(m, 3, "Tail")
  write_matrix_names(m, f, char_base = 0)
  d <- utils::read.csv(f, stringsAsFactors = FALSE)
  expect_equal(d$Character, c(1, 2)); expect_equal(d$Character_name, c("Eye", "Tail"))
  expect_equal(d$State_name[1], "large")
  expect_equal(d$Position, c(2, 3))
})

test_that("names survive export -> import (also into a fresh copy of the matrix)", {
  m <- edit_fixture()
  m <- matrix_set_char_name(m, 1, "Skull, shape; \"round\"")
  m <- matrix_set_state_name(m, 1, "0", "round, wide"); m <- matrix_set_state_name(m, 1, "1", "flat")
  m <- matrix_set_char_name(m, 3, "Tail")
  f <- tempfile(fileext = ".csv"); write_matrix_names(m, f)
  fresh <- matrix_import_names(edit_fixture(), f)
  expect_equal(fresh$char_names, m$char_names); expect_equal(fresh$state_names, m$state_names)
  expect_equal(attr(fresh, "report"), list(characters = 2L, states = 2L, skipped = 0L))
  # import REPLACES existing names
  other <- matrix_set_char_name(edit_fixture(), 2, "to be replaced")
  expect_equal(matrix_import_names(other, f)$char_names, m$char_names)
  # numbering base: matched by Position, so a different display base does not matter
  g <- tempfile(fileext = ".csv"); write_matrix_names(m, g, char_base = 0)
  expect_equal(matrix_import_names(edit_fixture(), g, char_base = 1)$char_names, m$char_names)
  # without a Position column, matched by Character and char_base
  d <- utils::read.csv(g, stringsAsFactors = FALSE, colClasses = "character"); d$Position <- NULL
  h <- tempfile(fileext = ".csv"); utils::write.csv(d, h, row.names = FALSE)
  expect_equal(matrix_import_names(edit_fixture(), h, char_base = 0)$char_names, m$char_names)
  # rows that do not fit are skipped, not fatal
  small <- matrix_remove_character(matrix_remove_character(edit_fixture(), 3), 2)
  r <- attr(matrix_import_names(small, f), "report"); expect_gt(r$skipped, 0)
  # not a names file
  bad <- tempfile(fileext = ".csv"); writeLines(c("a,b", "1,2"), bad)
  expect_error(matrix_import_names(edit_fixture(), bad), "not a names file")
  # an export with no names at all imports cleanly
  e <- tempfile(fileext = ".csv"); write_matrix_names(edit_fixture(), e)
  expect_equal(matrix_import_names(m, e)$char_names, rep("", 3))
})

test_that("an edited matrix is traced: the new state changes the result, names reach the plot data", {
  tr <- ape::read.tree(text = "((A,B),C);")
  f <- write_lines_tmp(c("3 1", "A 0", "B 0", "C 1"))
  m <- read_morpho_matrix(f)
  expect_equal(trace_character(trace_setup(tr, m), 0)$length, 1)
  m2 <- matrix_set_state(m, "A", 1, "1")                                         # A,C = 1 and B = 0: still one step
  m3 <- matrix_set_state(matrix_set_state(m, "A", 1, "1"), "B", 1, "1")          # all 1: no change
  expect_equal(trace_character(trace_setup(tr, m3), 0)$length, 0)
  m4 <- matrix_set_state_name(matrix_set_char_name(m, 1, "Eye"), 1, "1", "large")
  res <- trace_character(trace_setup(tr, m4), 0)
  expect_equal(res$char_name, "Eye"); expect_equal(unname(res$state_names["1"]), "large")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  expect_no_error(plot_character_trace(res))                                      # legend/title with names
  expect_no_error(plot_character_trace(trace_character(trace_setup(tr, m2), 0)))  # and without
})

test_that("the app: add a character, name it, undo, reset (no modal needed)", {
  skip_if_not_installed("shiny")
  shiny::testServer(app = app_dir_t, {
    session$setInputs(use_test_data = TRUE, test_set = "2",
                      format = "phylip", tree_format = "newick", opt_method = "native", outgroup = NULL,
                      trace_base = "1", trace_mode = "all", matrix_block = "50", matrix_color = FALSE,
                      toggle_matrix = 0, trace_char = 3, edit_mode = TRUE,
                      edit_new_state = "0", edit_state_pick = "0", edit_state_name = "", edit_char_name = "")
    expect_match(output$matrix_range, "14 taxa x 10 characters")
    expect_match(output$edit_status, "Original matrix")
    session$setInputs(matrix_cell_edit = list(c = 1, t = 1, v = "[10]", r = 1))   # edited in place, no window
    expect_match(as.character(output$matrix_table$html), "class='p e' data-c='1'>[01]</td>", fixed = TRUE)
    session$setInputs(matrix_cell_edit = list(c = 1, t = 1, v = "x", r = 2))      # invalid: ignored
    expect_match(as.character(output$matrix_table$html), "class='p e' data-c='1'>[01]</td>", fixed = TRUE)
    session$setInputs(edit_undo = 1)
    expect_match(output$edit_status, "Original matrix")
    session$setInputs(edit_add = 1)                                              # after character 3
    expect_match(output$matrix_range, "14 taxa x 11 characters")
    expect_match(output$edit_status, "Edited matrix in use")
    expect_match(as.character(output$matrix_table$html), "class='s0 e'", fixed = TRUE)
    session$setInputs(trace_char = 4, edit_char_name = "New char")
    session$setInputs(edit_char_name_save = 1)
    expect_match(as.character(output$matrix_table$html), "title='New char'", fixed = TRUE)
    expect_match(output$trace_info, "Character 4: New char")
    nf <- tempfile(fileext = ".csv")                                             # a names file saved earlier
    m0 <- SYNNER::read_morpho_matrix(system.file("extdata", "test2_matrix.phy", package = "SYNNER"))
    m0 <- SYNNER::matrix_set_char_name(SYNNER::matrix_add_character(m0, after = 3), 4, "Saved name")
    SYNNER::write_matrix_names(m0, nf, char_base = 1)
    session$setInputs(edit_reset = 1)
    expect_false(grepl("New char", output$trace_info, fixed = TRUE))
    session$setInputs(names_import = data.frame(name = "n.csv", size = 1, type = "text/csv", datapath = nf))
    expect_match(output$trace_info, "Character 4: Saved name")                   # imported back
    session$setInputs(edit_undo = 1)                                             # undo the import
    session$setInputs(edit_undo = 1)                                             # undo the reset
    expect_match(output$edit_status, "11 characters")
    session$setInputs(edit_undo = 1)                                             # undoes the name
    expect_false(grepl("title='New char'", as.character(output$matrix_table$html), fixed = TRUE))
    session$setInputs(edit_reset = 1)
    expect_match(output$matrix_range, "14 taxa x 10 characters")
    expect_match(output$edit_status, "Original matrix")
  })
})

test_that("matrix_table_html marks edited cells and names characters; cells know their taxon", {
  skip_if_not_installed("shiny")
  env <- new.env(parent = globalenv())
  for (e in parse(file.path(app_dir_t, "app.R")))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(as.character(e[[2]]), "matrix_table_html")) eval(e, env)
  tab <- matrix(c("0", "[01]", "?", "1"), 2, 2, dimnames = list(c("A", "B"), c("1", "2")))
  ed <- matrix(c(FALSE, TRUE, FALSE, FALSE), 2, 2)
  h <- as.character(env$matrix_table_html(tab, 1:2, char_names = c("Eye", ""), edited = ed))
  expect_match(h, "<th data-c='1' title='Eye'>1</th>", fixed = TRUE)
  expect_match(h, "<th data-c='2'>2</th>", fixed = TRUE)
  expect_match(h, "<td class='p e' data-c='1'>[01]</td>", fixed = TRUE)
  expect_match(h, "<tr data-t='2'>", fixed = TRUE); expect_match(h, "synnerClick(event)", fixed = TRUE)
  expect_false(grepl("editable", h, fixed = TRUE))
  expect_match(as.character(env$matrix_table_html(tab, 1:2, editable = TRUE)), "class='synner-mx editable'", fixed = TRUE)
})
