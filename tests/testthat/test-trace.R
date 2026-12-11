# Matrix table + "trace character history" (11_trace.R) and its tab in the Shiny app

mat_from_tips <- function(tr, ts, ns) {
  tok <- vapply(ts, function(s) if (length(s) == ns) "?" else if (length(s) > 1) paste0("[", paste(s, collapse = ""), "]") else s, "")
  write_lines_tmp(c(paste(length(tr$tip.label), 1), paste(tr$tip.label, tok)))
}
chg_depth_sum <- function(tr, trace) {                       # summed depth of the branches that carry a change
  e <- tr$edge; depth <- integer(max(e)); for (i in seq_len(nrow(e))) depth[e[i, 2]] <- depth[e[i, 1]] + 1L
  st <- apply(trace$sets, 1, function(r) which(r)[1])
  sum(depth[e[, 2]][st[e[, 1]] != st[e[, 2]]])
}

test_that("format_matrix_table lays the matrix out as taxa x characters with the chosen numbering", {
  m <- write_lines_tmp(c("3 4", "A 01[01]?", "B 1-02", "C 0000"))
  tab <- format_matrix_table(m)
  expect_equal(dim(tab), c(3, 4)); expect_equal(rownames(tab), c("A", "B", "C"))
  expect_equal(colnames(tab), as.character(0:3))
  expect_equal(unname(tab["A", ]), c("0", "1", "[01]", "?"))
  expect_equal(unname(tab["B", ]), c("1", "-", "0", "2"))
  expect_equal(colnames(format_matrix_table(m, char_base = 1)), as.character(1:4))
  one <- format_matrix_table(write_lines_tmp(c("2 1", "A 0", "B 1")))        # a single character
  expect_equal(dim(one), c(2, 1))
})

test_that("state colours are fixed per state symbol", {
  cl <- state_colors(c("2", "0")); expect_named(cl, c("2", "0"))
  expect_equal(unname(state_colors("0")), unname(state_colors()["0"]))
  expect_length(unique(state_colors()), 10)
})

test_that("trace 'all' = exact per-node state sets (brute force), and the reported changes are sound", {
  for (poly in c(FALSE, TRUE)) {
    set.seed(if (poly) 22 else 21)
    for (i in 1:40) {
      nt <- sample(5:7, 1); tr <- bf_random_tree(nt, poly); ns <- sample(2:3, 1)
      univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
      if (all(lengths(ts) == ns)) next                      # everything missing: nothing to trace
      su <- trace_setup(tr, mat_from_tips(tr, ts, ns)); res <- trace_character(su, 0, "all")
      bf <- bf_mpr(tr, ts, univ); lab <- sprintf("[trial %d: %s]", i, ape::write.tree(tr))
      expect_equal(res$length, bf$length, label = paste("length", lab))
      for (nd in (nt + 1):(nt + tr$Nnode)) {
        got <- colnames(res$sets)[res$sets[nd, ]]; want <- bf$sets[[nd]]
        expect_identical(got, want[want %in% colnames(res$sets)], label = paste("node", nd, lab))
      }
      rep_nodes <- res$changes$Branch
      expect_true(all(rep_nodes %in% c(res$tree$tip.label, paste("Node", seq_len(res$tree$Nnode)))))
      expect_lte(nrow(res$changes), res$length)
    }
  }
})

test_that("ACCTRAN / DELTRAN traces are single most-parsimonious reconstructions with extreme change depth", {
  for (poly in c(FALSE, TRUE)) {
    set.seed(if (poly) 32 else 31)
    for (i in 1:40) {
      nt <- sample(5:7, 1); tr <- bf_random_tree(nt, poly); ns <- sample(2:3, 1)
      univ <- as.character(0:(ns - 1)); ts <- bf_random_tips(nt, ns)
      if (all(lengths(ts) == ns)) next
      su <- trace_setup(tr, mat_from_tips(tr, ts, ns)); bf <- bf_mpr(tr, ts, univ)
      a <- trace_character(su, 0, "acctran"); d <- trace_character(su, 0, "deltran")
      for (r in list(a, d)) {
        expect_true(all(rowSums(r$sets) == 1))                    # one state per node
        expect_equal(nrow(r$changes), bf$length)                  # an MPR: changes = tree length
      }
      expect_equal(chg_depth_sum(su$tree, a), bf$min_depth_sum)   # changes as close to the root as possible
      expect_equal(chg_depth_sum(su$tree, d), bf$max_depth_sum)   # ... and as close to the tips as possible
    }
  }
})

test_that("trace_character agrees with native_optimize on the shipped data (all modes, with and without outgroup)", {
  tf <- extdata("test_tree.tre"); mf <- extdata("test_matrix.phy")
  for (og in list(NULL, "Naja_sp")) for (amb in c("none", "acctran", "deltran")) {
    nat <- native_optimize(tf, mf, amb, char_base = 1, outgroup = og)
    su <- trace_setup(tf, mf, outgroup = og, char_base = 1)
    mode <- c(none = "all", acctran = "acctran", deltran = "deltran")[[amb]]
    for (k in c(1:60, 540:560, 780:785)) {
      tr <- trace_character(su, k, mode); a <- nat$changes[nat$changes$Character == k, ]
      expect_equal(tr$length, nat$lengths[k], label = paste("length", k, amb))
      if (mode == "all") expect_identical(sort(tr$changes$Branch), sort(a$Species), label = paste("changes", k))
      else expect_identical(sort(paste(tr$changes$Branch, tr$changes$State_From, tr$changes$State_To)),
                            sort(paste(a$Species, a$State_From, a$State_To)), label = paste("changes", k, amb))
    }
  }
})

test_that("character numbering, indices and errors", {
  m <- write_lines_tmp(c("4 3", "A 010", "B 011", "C 100", "D 101"))
  tr <- ape::read.tree(text = "((A,B),(C,D));")
  s0 <- trace_setup(tr, m, char_base = 0); s1 <- trace_setup(tr, m, char_base = 1)
  expect_equal(trace_character(s0, 2)$length, trace_character(s1, 3)$length)
  expect_equal(trace_character(s1, 3)$character, 3)
  expect_error(trace_character(s0, 3), "between 0 and 2")
  expect_error(trace_character(s1, 0), "between 1 and 3")
  expect_error(trace_character(s0, 1.5), "whole number")
  expect_error(trace_setup(ape::read.tree(text = "((A,B),(C,Z));"), m), "absent from matrix")
})

test_that("CI and RI: simple cases by hand", {
  m <- write_lines_tmp(c("4 2", "A 00", "B 01", "C 10", "D 11"))
  tr <- ape::read.tree(text = "((A,B),(C,D));")
  su <- trace_setup(tr, m)
  x <- trace_character(su, 0)                       # 0,0,1,1: one step, perfect
  expect_equal(x$length, 1); expect_equal(x$ci, 1); expect_equal(x$ri, 1)
  y <- trace_character(su, 1)                       # 0,1,0,1: two steps, as bad as it gets
  expect_equal(y$length, 2); expect_equal(y$ci, 0.5); expect_equal(y$ri, 0)
  p <- trace_setup(tr, write_lines_tmp(c("4 1", "A [01]", "B 1", "C 0", "D 0")))
  pp <- trace_character(p, 0)                       # a polymorphic tip: indices are not defined
  expect_equal(pp$length, 1); expect_true(is.na(pp$ci)); expect_true(is.na(pp$ri))
})

test_that("invariant and unscored characters", {
  m <- write_lines_tmp(c("3 2", "A 1?", "B 1?", "C 1-"))
  su <- trace_setup(ape::read.tree(text = "((A,B),C);"), m)
  inv <- trace_character(su, 0); expect_equal(inv$length, 0); expect_equal(inv$univ, "1"); expect_equal(nrow(inv$changes), 0)
  none <- trace_character(su, 1); expect_length(none$univ, 0); expect_equal(none$length, 0)
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot_character_trace(inv)); expect_no_error(plot_character_trace(none))
})

test_that("the plot draws every mode and option, on binary, polytomous and branch-length trees", {
  m <- write_lines_tmp(c("6 1", "A 0", "B 1", "C 2", "D [01]", "E ?", "F 0"))
  trees <- list(ape::read.tree(text = "(((A,B),(C,D)),(E,F));"),
                ape::read.tree(text = "((A,B,C,D),E,F);"),
                ape::read.tree(text = "(((A:1,B:2):1,(C:1,D:1):2):1,(E:3,F:1):1);"))
  pdf(NULL); on.exit(dev.off())
  for (tr in trees) {
    su <- trace_setup(tr, m)
    for (mode in c("all", "acctran", "deltran")) {
      res <- trace_character(su, 0, mode)
      expect_no_error(plot_character_trace(res))
      expect_no_error(plot_character_trace(res, branch_colors = FALSE, show_changes = FALSE, show_node_ids = TRUE,
                                           show_tip_states = TRUE, use_branch_lengths = TRUE, ladderize = FALSE,
                                           tip_label_size = 1.4, node_size = 1.5, title = FALSE, legend = FALSE))
    }
  }
  xy <- plot_character_trace(trace_character(trace_setup(trees[[3]], m), 0), use_branch_lengths = TRUE)
  expect_equal(length(xy$x), 6 + 5)
  expect_error(plot_character_trace(list()), "from trace_character")
})

test_that("a 150-taxon tree draws (labels shrink instead of failing)", {
  set.seed(5); nt <- 150; tr <- ape::rtree(nt); tr$tip.label <- paste0("Taxon_number_", seq_len(nt))
  m <- write_lines_tmp(c(paste(nt, 1), paste(tr$tip.label, sample(0:3, nt, TRUE))))
  pdf(NULL); on.exit(dev.off())
  expect_no_error(plot_character_trace(trace_character(trace_setup(tr, m), 0, "acctran")))
})

# ---- Shiny: the "Matrix & Trace" tab ---------------------------------------------------------
app_dir_t <- system.file("shiny", package = "SYNNER")

test_that("the app has the Step 2: Matrix & Trace tab with the matrix toggle button", {
  src <- readLines(file.path(app_dir_t, "app.R"))
  expect_true(any(grepl('tabPanel\\("Step 2: Matrix & Trace"', src)))
  expect_true(any(grepl('actionButton\\("toggle_matrix"', src)))
  expect_false(any(grepl("Foxtrot", src)))
})

test_that("Matrix & Trace: matrix view, character selection and tracing reach the engine", {
  skip_if_not_installed("shiny")
  shiny::testServer(app = app_dir_t, {
    session$setInputs(use_test_data = TRUE, test_set = "1",
                      format = "phylip", tree_format = "newick", opt_method = "native", outgroup = NULL,
                      trace_base = "1", trace_mode = "all", matrix_block = "50", matrix_color = FALSE,
                      toggle_matrix = 0, trace_char = 56)
    expect_match(output$matrix_range, "14 taxa x 785 characters. Showing characters 51 to 100")
    html <- as.character(output$matrix_table$html)
    expect_match(html, "data-c='56'", fixed = TRUE); expect_match(html, "Afronatrix anoscopus", fixed = TRUE)
    expect_match(output$trace_info, "Character 56   \\|   states: 1, 2, 3   \\|   steps \\(tree length\\): 4")
    expect_match(output$trace_info, "CI = 0.500")
    # ACCTRAN: 4 changes = tree length; the table lists them
    session$setInputs(trace_mode = "acctran")
    expect_match(as.character(output$trace_changes), "Laticauda_colubrina", fixed = TRUE)
    # a click on the matrix, the toggle and the paging buttons run without error
    session$setInputs(matrix_char_click = 70, toggle_matrix = 1, matrix_next = 1, matrix_prev = 1)
    expect_no_error(output$matrix_range)
    # TNT numbering: character 55 is the same character as 56 in 1-based numbering
    session$setInputs(trace_base = "0", trace_char = 55, trace_mode = "all")
    expect_match(output$trace_info, "Character 55   \\|")
  })
})

test_that("Matrix & Trace: no data yet gives a friendly message, not a crash", {
  skip_if_not_installed("shiny")
  shiny::testServer(app = app_dir_t, {
    session$setInputs(use_test_data = FALSE, opt_method = "native", trace_base = "0", trace_mode = "all",
                      matrix_block = "50", matrix_color = FALSE, trace_char = 0)
    expect_error(output$matrix_range, "Load a matrix and a tree")
  })
})

test_that("matrix_table_html escapes taxon names and carries the character numbers", {
  skip_if_not_installed("shiny")
  env <- new.env(parent = globalenv())                                  # load just that helper from app.R
  for (e in parse(file.path(app_dir_t, "app.R")))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(as.character(e[[2]]), "matrix_table_html")) eval(e, env)
  tab <- matrix(c("0", "[01]", "?", "-"), 2, 2, dimnames = list(c("A<b>", "B_c"), c("7", "8")))
  h <- as.character(env$matrix_table_html(tab, 1:2, colored = TRUE))
  expect_match(h, "A&lt;b&gt;", fixed = TRUE); expect_match(h, "B c", fixed = TRUE)
  expect_match(h, "class='synner-matrix colored'", fixed = TRUE)
  expect_match(h, "<td class='p' data-c='7'>[01]</td>", fixed = TRUE)
  expect_match(h, "<td class='q' data-c='8'>?</td>", fixed = TRUE)
  expect_match(h, "<td class='s0' data-c='7'>0</td>", fixed = TRUE)
  expect_match(h, "<td class='g' data-c='8'>-</td>", fixed = TRUE)
})
