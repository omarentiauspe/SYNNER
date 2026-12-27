toy <- function() {
  f <- tempfile(fileext = ".phy"); writeLines(c("3 4", "A 0101", "B 1111", "C 0000"), f)
  read_morpho_matrix(f)
}

test_that("several characters can be removed at once", {
  m <- matrix_set_char_name(toy(), 4, "last")
  r <- matrix_remove_character(m, c(3, 1, 3))
  expect_equal(r$n_chars, 2L)
  expect_equal(unlist(r$chars$A), c("1", "1"))
  expect_equal(r$char_names, c("", "last"))
  expect_error(matrix_remove_character(m, 1:4), "last remaining")
  expect_error(matrix_remove_character(m, c(1, 9)), "between 1 and 4")
})

test_that("a block of cells can be set at once", {
  r <- matrix_set_state(toy(), c("A", "C"), c(2, 4), "[01]")
  expect_equal(r$chars$A[[4]], c("0", "1"))
  expect_equal(r$chars$B[[2]], "1")
  expect_equal(sum(r$edited), 4)
})

test_that("the app selects, edits, removes and undoes several characters", {
  env <- new.env()
  suppressMessages(sys.source(system.file("shiny", "app.R", package = "SYNNER"), env))
  shiny::testServer(env$server_trace, {
    session$setInputs(use_test_data = TRUE, test_set = "1", format = "phylip", tree_format = "newick",
                      opt_method = "native", trace_base = "0", trace_char = 0, edit_mode = TRUE)
    n <- mm()$n_chars
    pick <- function(c, toggle = FALSE, range = FALSE)
      session$setInputs(matrix_char_select = list(c = c, toggle = toggle, range = range, r = runif(1)))
    pick(2); pick(4, range = TRUE); pick(8, toggle = TRUE)
    expect_equal(marked(), c(3L, 4L, 5L, 9L))
    expect_match(output$edit_selection, "4 characters selected: 2-4, 8")
    pick(3, toggle = TRUE)
    expect_equal(marked(), c(3L, 5L, 9L))
    session$setInputs(edit_bulk_state = "?", edit_bulk_apply = 1)
    expect_equal(sum(mm()$edited), 3 * length(mm()$taxa))
    session$setInputs(edit_remove = 1); session$setInputs(edit_remove_ok = 1)
    expect_equal(mm()$n_chars, n - 3)
    expect_length(marked(), 0)
    session$setInputs(edit_undo = 1)
    expect_equal(mm()$n_chars, n)
    pick(1); pick(5, toggle = TRUE); session$setInputs(edit_mode = FALSE)
    expect_length(marked(), 0)
  })
})

test_that("a typed state reaches all selected cells as one Undo step", {
  env <- new.env()
  suppressMessages(sys.source(system.file("shiny", "app.R", package = "SYNNER"), env))
  shiny::testServer(env$server_trace, {
    session$setInputs(use_test_data = TRUE, test_set = "1", format = "phylip", tree_format = "newick",
                      opt_method = "native", trace_base = "0", trace_char = 0, edit_mode = TRUE)
    session$setInputs(matrix_cells_set = list(t = list(3, 4, 3), c = list(0, 0, 1), v = "1"))
    expect_equal(sum(mm()$edited), 3)
    expect_equal(mm()$chars[[4]][[1]], "1")
    session$setInputs(edit_undo = 1)
    expect_equal(sum(mm()$edited), 0)
  })
})
