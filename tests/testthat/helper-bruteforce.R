# Independent reference implementation used by the tests: exhaustive enumeration of every
# most-parsimonious reconstruction (MPR) of ONE character on a small tree. It shares no code
# with the package, so agreement is a real check of the Sankoff/Fitch + ACCTRAN engine.

bf_mpr <- function(tree, tipsets, states) {
  nt <- length(tree$tip.label); N <- nt + tree$Nnode
  internal <- (nt + 1):N
  grid <- as.matrix(expand.grid(rep(list(states), length(internal)), stringsAsFactors = FALSE))
  tipgrid <- as.matrix(expand.grid(tipsets, stringsAsFactors = FALSE))
  depth <- integer(N)
  for (e in seq_len(nrow(tree$edge))) depth[tree$edge[e, 2]] <- depth[tree$edge[e, 1]] + 1L
  best <- Inf; recs <- list()
  for (ti in seq_len(nrow(tipgrid))) for (gi in seq_len(nrow(grid))) {
    lab <- as.character(c(tipgrid[ti, ], grid[gi, ]))
    ch <- sum(lab[tree$edge[, 1]] != lab[tree$edge[, 2]])
    if (ch < best) { best <- ch; recs <- list(lab) } else if (ch == best) recs[[length(recs) + 1]] <- lab
  }
  M <- do.call(rbind, recs)
  dsum <- apply(M, 1, function(l) sum(depth[tree$edge[, 2]][l[tree$edge[, 1]] != l[tree$edge[, 2]]]))
  list(length = best,
       sets = lapply(seq_len(N), function(i) sort(unique(M[, i]))),      # states a node takes in some MPR
       always = vapply(seq_len(nrow(tree$edge)), function(e)             # branch changes in EVERY MPR
         all(M[, tree$edge[e, 1]] != M[, tree$edge[e, 2]]), TRUE),
       min_depth_sum = min(dsum), max_depth_sum = max(dsum), depth = depth)
}

# random cladewise tree with tips t1..tn; polytomous = collapse a random share of internal branches
bf_random_tree <- function(nt, polytomous = FALSE) {
  tr <- ape::rtree(nt); tr$tip.label <- paste0("t", seq_len(nt))
  if (polytomous) {
    ie <- which(tr$edge[, 2] > nt)
    k <- sample(ie, max(1, floor(length(ie) * runif(1, 0.2, 0.7))))
    tr$edge.length[k] <- 0; tr <- ape::di2multi(tr)
  }
  ape::reorder.phylo(tr, "cladewise")
}

# random tip state sets: mostly single states, some polymorphic, some missing (= all states)
bf_random_tips <- function(nt, ns) lapply(seq_len(nt), function(i) {
  r <- runif(1)
  if (r < 0.2) as.character(0:(ns - 1))
  else if (r < 0.3) as.character(sort(sample(0:(ns - 1), 2)))
  else as.character(sample(0:(ns - 1), 1))
})

write_lines_tmp <- function(lines, ext = ".phy") { f <- tempfile(fileext = ext); writeLines(lines, f); f }
extdata <- function(f) system.file("extdata", f, package = "SYNNER")
