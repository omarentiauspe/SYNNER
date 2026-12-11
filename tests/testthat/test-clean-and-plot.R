test_that("clean_tagged_tree is silent on a TNT file without a final newline", {
  f <- tempfile(fileext = ".nex"); out <- tempfile(fileext = ".tre")
  cat("#NEXUS\nbegin trees;\ntree tagged_tree = [&U] (a,b);\n(a,(b,c));\ntree tnt_1 = [&U] (a,b);\nend;", file = f)   # no trailing newline
  expect_no_warning(clean_tagged_tree(f, out))
  expect_equal(readLines(out), "(a,(b,c));")
})

test_that("plot_tree_with_synapomorphies can draw node labels", {
  r <- native_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"), "deltran")
  f <- tempfile(fileext = ".pdf"); csv <- tempfile(fileext = ".csv")
  for (nl in c(FALSE, TRUE)) {
    expect_no_error(plot_tree_with_synapomorphies(r$tree, r$changes, output_csv = csv, pdf_output = f,
                                                  show_node_labels = nl, node_label_size_factor = 1.2))
    expect_true(file.exists(f))
  }
  tr <- r$tree; tr$node.label <- NULL                                    # no labels: falls back to 1..Nnode
  expect_no_error(plot_tree_with_synapomorphies(tr, r$changes, output_csv = csv, pdf_output = f, show_node_labels = TRUE))
})

test_that("run_shiny hands the R working directory to the app", {
  expect_true("initial_wd" %in% names(formals(run_shiny)))
  expect_identical(formals(run_shiny)$initial_wd, quote(getwd()))
})
