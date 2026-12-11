# Drives the real Shiny server (inst/shiny/app.R) headlessly with shiny::testServer
skip_if_not_installed("shiny")
app_dir <- system.file("shiny", package = "SYNNER")

root_child_tips <- function(file) {
  tr <- ape::read.tree(file); root <- setdiff(tr$edge[, 1], tr$edge[, 2])
  ch <- tr$edge[tr$edge[, 1] == root, 2]; tr$tip.label[ch[ch <= length(tr$tip.label)]]
}

test_that("the app file parses and offers an outgroup selector in Step 1", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_no_error(parse(file.path(app_dir, "app.R")))
  expect_true(any(grepl('selectizeInput\\("outgroup"', src)))
  expect_false(any(grepl("Echelon", src)))                                # fully renamed: standalone package
})

test_that("Step 1, native route: outgroup + ACCTRAN reach the optimizer", {
  wd <- tempfile(); dir.create(wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "native", working_dir_step1 = wd,
                      native_ambig = "acctran", native_base = "0", outgroup = "Naja_sp")
    session$setInputs(run_native_btn = 1)
    expect_match(output$status_step1, "Tree rooted on outgroup: Naja_sp")
    expect_match(output$status_step1, "284 changes; tree length = 284")
  })
  expect_equal(root_child_tips(file.path(wd, "native_tree_with_labels.tre")), "Naja_sp")
  expect_equal(nrow(read.csv(file.path(wd, "native_synapomorphies.csv"))), 284)
})

test_that("Step 1, native route without outgroup keeps the tree as given", {
  wd <- tempfile(); dir.create(wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "native", working_dir_step1 = wd,
                      native_ambig = "none", native_base = "0", outgroup = NULL)
    session$setInputs(run_native_btn = 1)
    expect_match(output$status_step1, "180 changes; tree length = 284")
    expect_false(grepl("rooted on outgroup", output$status_step1))
  })
})

test_that("Step 1, TNT route: outgroup is first in the TNT matrix and the tree is re-rooted on it", {
  wd <- tempfile(); dir.create(wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "tnt", working_dir_step1 = wd,
                      output_matrix_name = "matrix.tnt", output_tree_name = "tree.tnt",
                      outgroup = c("Naja_sp", "Micrurus_fulvius"))
    session$setInputs(create_files = 1)
    expect_match(output$status_step1, "re-rooted on outgroup 'Naja_sp'")
    expect_match(output$status_step1, "only the first selected taxon")
  })
  mtx <- readLines(file.path(wd, "matrix.tnt"))
  expect_equal(mtx[1:2], c("xread", "785 14")); expect_match(mtx[4], "^Naja_sp ")
  expect_equal(root_child_tips(file.path(wd, "tree_rooted.tre")), "Naja_sp")
  tnt_tree <- readLines(file.path(wd, "tree.tnt"))
  expect_equal(tnt_tree[c(1, 3)], c("tread", ";"))
})

test_that("Step 1, TNT route without outgroup writes the original row order and tree", {
  wd <- tempfile(); dir.create(wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "tnt", working_dir_step1 = wd,
                      output_matrix_name = "matrix.tnt", output_tree_name = "tree.tnt", outgroup = NULL)
    session$setInputs(create_files = 1)
  })
  expect_match(readLines(file.path(wd, "matrix.tnt"))[4], "^Afronatrix_anoscopus ")
  expect_false(file.exists(file.path(wd, "tree_rooted.tre")))
})

# ------------------------------------------------------- changes in v1.0.1 ----

test_that("download matrix / download tree are gone; test data sits right under the input files", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_false(any(grepl("download_matrix|download_tree\\b|Download Matrix|Download Tree\"", src)))
  i_files <- grep('fileInput\\("tree_file"', src); i_test <- grep('checkboxInput\\("use_test_data"', src)
  i_out <- grep('h4\\("Outgroup"\\)', src)
  expect_true(i_test > i_files && i_test < i_out)
  expect_false(any(grepl('h4\\("Test Data"\\)', src)))
})

test_that("'Use ... Directory' buttons go to the R working directory captured by shinyOptions(initial_wd)", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_false(any(grepl("value = getwd\\(\\)", src)))                   # nothing falls back to the app folder
  expect_true(any(grepl('getShinyOption\\("initial_wd"', src)))
  wd <- tempfile(); dir.create(wd); wd <- normalizePath(wd)
  old <- shiny::getShinyOption("initial_wd"); on.exit(shiny::shinyOptions(initial_wd = old), add = TRUE)
  shiny::shinyOptions(initial_wd = wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(opt_method = "native", use_current_dir_step1 = 1)
    expect_equal(normalizePath(data$upload_directory), wd)
  })
})

test_that("Step 1, native route: DELTRAN reaches the optimizer", {
  wd <- tempfile(); dir.create(wd)
  shiny::testServer(app = app_dir, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "native", working_dir_step1 = wd,
                      native_ambig = "deltran", native_base = "0", outgroup = NULL)
    session$setInputs(run_native_btn = 1)
    expect_match(output$status_step1, "284 changes; tree length = 284")
  })
  expect_equal(nrow(read.csv(file.path(wd, "native_synapomorphies.csv"))), 284)
})

test_that("the plot offers node labels", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_true(any(grepl('checkboxInput\\("show_node_labels"', src)))
  expect_equal(sum(grepl("show_node_labels = isTRUE", src)), 3)          # preview, render and PDF download
})

# ------------------------------------------------ plot title and Start Over ----

test_that("the plot title is editable and reaches every plot call", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_true(any(grepl('textInput\\("plot_title"', src)))
  expect_equal(sum(grepl("plot_title = (input\\$plot_title|title_debounced\\(\\))", src)), 3)   # generate, preview, PDF
})

test_that("plot_tree_with_synapomorphies accepts any title, or none", {
  r <- native_optimize(extdata("test_tree.tre"), extdata("test_matrix.phy"), "acctran")
  csv <- tempfile(fileext = ".csv")
  titles <- list("My own title", "", NULL, NA_character_)
  for (tt in titles) {
    f <- tempfile(fileext = ".pdf")
    expect_no_error(plot_tree_with_synapomorphies(r$tree, r$changes, output_csv = csv, pdf_output = f, plot_title = tt))
    expect_true(file.exists(f))
  }
  expect_identical(formals(plot_tree_with_synapomorphies)$plot_title, "Phylogenetic Tree with Character State Changes")  # default unchanged
  # the title really is drawn: two titles give different pages, "" and NULL give the same page
  pg <- function(tt) { f <- tempfile(fileext = ".pdf")
    plot_tree_with_synapomorphies(r$tree, r$changes, output_csv = csv, pdf_output = f, plot_title = tt)
    paste(readBin(f, "raw", file.size(f)), collapse = "") }
  expect_false(identical(pg("Title A very long and distinct"), pg("")))
})

test_that("Step 7 'Start Over' tab exists and is visible in both routes", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_true(any(grepl('tabPanel\\("Step 7: Start Over"', src)))
  expect_false(any(grepl('c\\("Step 3: Script".*Step 7', src)))         # only Steps 3-5 are hidden in native mode
})

# app-level helpers (defined at the top level of app.R, so testServer's expression cannot see them)
app_env <- new.env(); suppressMessages(sys.source(file.path(app_dir, "app.R"), app_env))
fresh_state <- app_env$fresh_state; track_file <- app_env$track_file

test_that("Start Over clears all shared state", {
  shiny::testServer(app = app_dir, {
    session$setInputs(opt_method = "native", reset_delete_files = FALSE)
    data$synapo_df <- data.frame(a = 1); data$current_tree <- ape::rtree(4); data$native_res <- list(x = 1)
    data$step5_complete <- TRUE; data$step1_message <- "old run"; data$plot_trigger <- 0.5
    session$setInputs(start_over_btn = 1)                              # opens the confirmation only
    expect_true(data$step5_complete)
    session$setInputs(confirm_start_over = 1)
    expect_null(data$synapo_df); expect_null(data$current_tree); expect_null(data$native_res)
    expect_null(data$plot_trigger); expect_false(data$step5_complete)
    expect_equal(data$step1_message, "Upload files to begin")           # same as a fresh session
    fresh <- fresh_state(); now <- shiny::isolate(shiny::reactiveValuesToList(data))
    expect_true(is.character(now$upload_directory) && nzchar(now$upload_directory))   # back to the launch directory
    # (its value comes from the app's own top-level initial_wd, which differs between this test's two app loads)
    for (n in setdiff(union(names(now), names(fresh)), "upload_directory"))           # every other field equals its fresh-session value
      expect_identical(now[[n]], fresh[[n]], label = paste("field", n))   # (an extra field must be back to NULL)
  })
})

test_that("Start Over deletes session files only when asked, and only those it wrote", {
  d <- tempfile(); dir.create(d)
  mine <- file.path(d, "native_synapomorphies.csv"); other <- file.path(d, "my_original_matrix.phy")
  writeLines("x", mine); writeLines("y", other)
  shiny::testServer(app = app_dir, {
    session$setInputs(opt_method = "native", reset_delete_files = FALSE)
    track_file(data, mine)
    session$setInputs(confirm_start_over = 1)
    expect_true(file.exists(mine))                                      # box unticked: nothing deleted
    track_file(data, mine)
    session$setInputs(reset_delete_files = TRUE)
    session$setInputs(confirm_start_over = 2)
    expect_false(file.exists(mine))                                     # ticked: tracked file removed
    expect_true(file.exists(other))                                     # untracked file untouched
  })
})

test_that("after a TNT run, Step 6 file boxes follow the TNT outputs, not an earlier native run", {
  src <- readLines(file.path(app_dir, "app.R"))
  expect_true(any(grepl('updateTextInput\\(session, "plot_synapo_file", value = basename\\(csv_path\\)\\)', src)))
  expect_true(any(grepl('updateTextInput\\(session, "plot_tree_file", value = input\\$final_tree_output\\)', src)))
})
