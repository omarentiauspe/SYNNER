gen_script <- system.file("scripts", "generate_test_data.R", package = "SYNNER")
gen_env <- new.env()

test_that("the generator script ships with the package and sources without side effects", {
  expect_true(nzchar(gen_script))
  sys.source(gen_script, envir = gen_env)
  expect_true(is.function(gen_env$generate_test_data))
})

test_that("generated data has the same four formats as inst/extdata and is readable", {
  sys.source(gen_script, envir = gen_env)
  d <- tempfile(); suppressMessages(res <- gen_env$generate_test_data(ntaxa = 14, nchars = 200, seed = 3, outdir = d, prefix = "x"))
  expect_true(all(file.exists(res$files)))
  expect_equal(names(res$files), c("matrix_phy", "matrix_tnt", "tree_newick", "tree_tnt"))
  phy <- readLines(res$files[["matrix_phy"]]); tnt <- readLines(res$files[["matrix_tnt"]])
  expect_equal(phy[1], "14 200")                                          # Phylip header: ntaxa nchars
  expect_equal(tnt[1:2], c("xread", "200 14"))                            # TNT header: nchars ntaxa
  expect_equal(tail(tnt, 4), c(";", "proc /;", "comments 0", ";"))
  expect_equal(readLines(res$files[["tree_tnt"]])[c(1, 3, 4, 5)], c("tread", ";", "proc /", ";"))
  mp <- read_morpho_matrix(res$files[["matrix_phy"]]); mt <- read_morpho_matrix(res$files[["matrix_tnt"]])
  expect_identical(mt$chars[mp$taxa], mp$chars)
  expect_equal(mp$n_chars, 200); expect_setequal(mp$taxa, ape::read.tree(res$files[["tree_newick"]])$tip.label)
  # the TNT tree is the Newick tree with spaces instead of commas
  expect_equal(gsub(" ", ",", readLines(res$files[["tree_tnt"]])[2]), readLines(res$files[["tree_newick"]]))
  # matrix rows are alphabetical, like the shipped example
  expect_equal(mp$taxa, sort(mp$taxa))
  # and the whole pipeline runs on it
  r <- native_optimize(res$files[["tree_newick"]], res$files[["matrix_phy"]])
  expect_gt(sum(r$lengths), 0); expect_equal(length(r$lengths), 200)
})

test_that("generated data resembles the example: states 0-4, '?' at the requested rate, informative characters", {
  sys.source(gen_script, envir = gen_env)
  suppressMessages(res <- gen_env$generate_test_data(ntaxa = 14, nchars = 785, seed = 1, outdir = tempfile()))
  cells <- as.vector(res$matrix)
  expect_equal(mean(cells == "?"), 0.37, tolerance = 0.05)
  expect_true(all(cells %in% c("?", as.character(0:4))))
  r <- native_optimize(res$files[["tree_newick"]], res$files[["matrix_phy"]])
  expect_gt(mean(r$lengths > 0), 0.05); expect_lt(mean(r$lengths > 0), 0.6)
})

test_that("generator options: seed reproducibility, polymorphisms, polytomies, missing rate", {
  sys.source(gen_script, envir = gen_env)
  g <- function(...) suppressMessages(gen_env$generate_test_data(outdir = tempfile(), ...))
  a <- g(ntaxa = 8, nchars = 50, seed = 9); b <- g(ntaxa = 8, nchars = 50, seed = 9); c <- g(ntaxa = 8, nchars = 50, seed = 10)
  expect_identical(a$matrix, b$matrix); expect_false(identical(a$matrix, c$matrix))
  p <- g(ntaxa = 8, nchars = 120, seed = 2, polymorphism = 0.1, missing = 0.1)
  expect_true(any(grepl("\\[", p$matrix)))
  mm <- read_morpho_matrix(p$files[["matrix_phy"]])
  expect_true(any(vapply(unlist(mm$chars, recursive = FALSE), length, 1L) > 1))      # parsed as multi-state sets
  q <- g(ntaxa = 12, nchars = 30, seed = 5, polytomies = 4)
  expect_true(any(table(q$tree$edge[, 1]) > 2))                                      # really polytomous
  expect_no_error(native_optimize(q$files[["tree_newick"]], q$files[["matrix_phy"]]))
  z <- g(ntaxa = 6, nchars = 40, seed = 1, missing = 0)
  expect_false(any(z$matrix == "?"))
})

test_that("polytomous generated data: native length equals exhaustive brute force", {
  sys.source(gen_script, envir = gen_env)
  suppressMessages(res <- gen_env$generate_test_data(ntaxa = 7, nchars = 12, seed = 4, outdir = tempfile(), polytomies = 2,
                                                   maxstates = 3, rate = 0.3))
  expect_true(any(table(res$tree$edge[, 1]) > 2))
  r <- native_optimize(res$files[["tree_newick"]], res$files[["matrix_phy"]])
  tr <- r$tree; mm <- read_morpho_matrix(res$files[["matrix_phy"]])
  bf <- vapply(seq_len(mm$n_chars), function(k) {
    raw <- lapply(tr$tip.label, function(t) mm$chars[[t]][[k]])
    miss <- vapply(raw, function(x) any(x == "?"), TRUE); univ <- sort(unique(unlist(raw[!miss])))
    if (!length(univ)) return(0)
    bf_mpr(tr, lapply(seq_along(raw), function(i) if (miss[i]) univ else raw[[i]]), univ)$length }, 0)
  expect_equal(as.numeric(r$lengths), bf)
})

test_that("the command-line interface works", {
  skip_on_cran()
  d <- tempfile()
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
          c(shQuote(gen_script), "--ntaxa", "9", "--nchars", "40", "--seed", "2", "--outdir", shQuote(d), "--prefix", "cli"),
          stdout = TRUE, stderr = TRUE))
  expect_true(all(file.exists(file.path(d, c("cli_matrix.phy", "cli_matrix.tnt", "cli_tree.tre", "cli_tree.tnt")))))
  expect_equal(readLines(file.path(d, "cli_matrix.phy"))[1], "9 40")
  bad <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(gen_script), "--bogus", "1"), stdout = TRUE, stderr = TRUE))
  expect_true(any(grepl("Usage", bad)))
})
