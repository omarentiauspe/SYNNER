# ==============================================================================
# SYNNER: phenotypic-matrix view and "trace character history"
# ==============================================================================
#
# Two views of the data, built on the native parsimony engine of
# 10_native.R and on base graphics only (no additional packages):
#
#   * format_matrix_table()   the character matrix as a taxa x characters table
#   * trace_setup() / trace_character() / plot_character_trace()
#                             the optimization of ONE character over the tree,
#                             node by node, drawn as a "Trace Character History"
#                             (Parsimony Ancestral States)
#
# The tracing uses exactly the same engine, tree preparation (outgroup, cladewise
# order, "Node k" numbering) and tie-breaking rules as native_optimize(), so what
# is drawn here is what native_optimize() reports in its tables.
# ==============================================================================

# Colours of the character states. The colour belongs to the state SYMBOL, so a
# state keeps its colour from one character to the next (0 red, 1 blue, 2 green, ...).
.STATE_COLORS <- c("0" = "#E41A1C", "1" = "#1F3FE0", "2" = "#22B33B", "3" = "#FF9F1C",
                   "4" = "#8E44AD", "5" = "#17BECF", "6" = "#8C564B", "7" = "#E377C2",
                   "8" = "#BCBD22", "9" = "#FFD92F")
.AMBIGUOUS_COLOR <- "#9AA0A6"   # branch colour where the reconstruction is ambiguous

#' Colours used for the character states
#'
#' The same colours are used in the matrix view and in the character-history
#' trace: a state keeps its colour for every character (0 red, 1 blue, 2 green,
#' 3 orange, 4 purple, 5 cyan, 6 brown, 7 pink, 8 olive, 9 yellow).
#'
#' @param states Character vector of state symbols (\code{"0"}-\code{"9"}).
#'   Default: all ten.
#' @return A named character vector of colours.
#' @export
state_colors <- function(states = names(.STATE_COLORS)) {
  states <- as.character(states)
  out <- .STATE_COLORS[states]
  out[is.na(out)] <- "#7F7F7F"
  names(out) <- states
  out
}

#' The phenotypic matrix as a taxa x characters table
#'
#' Rows are taxa (in matrix order), columns are characters. A cell holds the
#' state symbol; polymorphisms are written \code{[01]} (TNT format); missing data
#' \code{?} and inapplicable \code{-} are kept as they are.
#'
#' @param matrix_file Matrix file path (Phylip/TNT/txt) or an object from
#'   \code{read_morpho_matrix()}.
#' @param char_base Number of the first character in the column names: 0 (TNT) or 1 (R).
#' @return A character matrix with taxon names as row names and character numbers as column names.
#' @export
format_matrix_table <- function(matrix_file, char_base = 0) {
  mm <- if (is.character(matrix_file)) read_morpho_matrix(matrix_file) else matrix_file
  one <- function(s) if (length(s) == 1) s else paste0("[", paste(s, collapse = ""), "]")
  tab <- do.call(rbind, lapply(mm$chars, function(ch) vapply(ch, one, "")))
  dimnames(tab) <- list(mm$taxa, as.character(seq_len(mm$n_chars) - 1 + char_base))
  tab
}

#' Prepare a tree and a matrix for tracing characters
#'
#' Does once what is common to every character: reads the inputs, roots the tree
#' on the outgroup (optional), puts it in cladewise order and numbers the internal
#' nodes 1..Nnode (so "Node k" is the same node as in \code{native_optimize()} and in
#' the Step 6 plot). The result is passed to \code{trace_character()}.
#'
#' @param tree An \code{ape::phylo} tree (polytomies allowed) or a Newick file path.
#' @param matrix_file Matrix file path (Phylip/TNT/txt) or an object from \code{read_morpho_matrix()}.
#' @param outgroup Optional tip label(s) to root the tree on (see \code{set_outgroup()}).
#' @param char_base Number of the first character: 0 (TNT numbering, default) or 1 (R numbering).
#' @return An object of class \code{synner_trace_setup}.
#' @export
trace_setup <- function(tree, matrix_file, outgroup = NULL, char_base = 0) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (inherits(tree, "multiPhylo")) stop("Please supply a single tree.")
  mm <- if (is.character(matrix_file)) read_morpho_matrix(matrix_file) else matrix_file
  miss <- setdiff(tree$tip.label, mm$taxa)
  if (length(miss)) stop("Taxa in tree absent from matrix: ", paste(miss, collapse = ", "))
  if (length(outgroup)) tree <- set_outgroup(tree, outgroup)
  tree <- ape::reorder.phylo(tree, "cladewise")
  tree$node.label <- as.character(seq_len(tree$Nnode))
  structure(list(tree = tree, ix = .tree_index(tree), mm = mm,
                 char_base = char_base, outgroup = outgroup),
            class = "synner_trace_setup")
}

#' Trace the history of one character over the tree
#'
#' Optimizes a single character on the tree (the same exact parsimony engine as
#' \code{native_optimize()}) and returns the state of every node (a "Trace Character History" with the
#' "Parsimony Ancestral States" reconstruction).
#'
#' \describe{
#'   \item{\code{"all"}}{every node shows \emph{all} states it takes in at least one
#'     most-parsimonious reconstruction (MPR). Nodes with more than one state are
#'     ambiguous. Changes listed: those that occur in every MPR.}
#'   \item{\code{"acctran"}}{one MPR, changes as close to the root as possible.}
#'   \item{\code{"deltran"}}{one MPR, changes as close to the tips as possible.}
#' }
#' Tree length (\code{length}) is the same in the three modes.
#'
#' @param setup An object from \code{trace_setup()}.
#' @param character Character number, in the numbering given by \code{char_base} of \code{trace_setup()}.
#' @param mode \code{"all"} (default), \code{"acctran"} or \code{"deltran"}.
#' @return A list of class \code{synner_trace}: \code{character}, \code{mode}, \code{tree},
#'   \code{univ} (states observed), \code{sets} (logical matrix, one row per node - tips first -
#'   and one column per state), \code{observed} (state set of each tip as scored in the matrix),
#'   \code{missing} (tips scored \code{?}/\code{-}), \code{length} (steps), \code{ci}, \code{ri}
#'   (consistency and retention index of the character; \code{NA} when a tip is polymorphic or
#'   the index is undefined; computed on the taxa scored for the character),
#'   \code{n_ambiguous} (internal nodes with more than one state) and \code{changes} (data frame
#'   Branch, State_From, State_To; \code{Branch} names the node below the branch).
#' @export
trace_character <- function(setup, character, mode = c("all", "acctran", "deltran")) {
  mode <- match.arg(mode)
  if (!inherits(setup, "synner_trace_setup")) stop("'setup' must come from trace_setup().")
  n <- setup$mm$n_chars; base <- setup$char_base
  k <- character - base + 1
  if (length(k) != 1 || is.na(k) || k != round(k) || k < 1 || k > n)
    stop("Character must be a whole number between ", base, " and ", base + n - 1, ".")
  tree <- setup$tree; ix <- setup$ix; nt <- ix$nt; N <- ix$N
  edge <- tree$edge
  node_name <- c(tree$tip.label, paste("Node", seq_len(tree$Nnode)))
  raw <- lapply(tree$tip.label, function(t) setup$mm$chars[[t]][[k]])
  names(raw) <- tree$tip.label
  is_miss <- vapply(raw, function(x) any(x %in% c("?", "-")), TRUE)
  is_poly <- !is_miss & lengths(raw) > 1
  univ <- sort(unique(unlist(raw[!is_miss])))
  out <- list(character = character, index = k, mode = mode, tree = tree, univ = univ,
              observed = raw, missing = is_miss, polymorphic = is_poly,
              length = 0L, ci = NA_real_, ri = NA_real_, n_ambiguous = 0L,
              sets = matrix(FALSE, N, length(univ), dimnames = list(node_name, univ)),
              changes = data.frame(Branch = character(), State_From = character(),
                                   State_To = character(), stringsAsFactors = FALSE))
  class(out) <- "synner_trace"
  # optional names given in the matrix editor (see matrix_edit)
  cn <- setup$mm$char_names; sn <- setup$mm$state_names
  out$char_name <- if (length(cn) >= k && !is.na(cn[k])) cn[k] else ""
  out$state_names <- if (length(sn) >= k) sn[[k]] else character()
  if (!length(univ)) return(out)                       # character not scored in any taxon

  tipsets <- lapply(seq_len(nt), function(i) if (is_miss[i]) univ else raw[[i]])
  fo <- .optimize_character(ix, tipsets, univ)
  K <- length(univ)
  if (mode == "all") {
    sets <- fo$final                                   # states of each node in at least one MPR
    chg <- which(vapply(seq_len(nrow(edge)), function(e)
      !any(sets[edge[e, 1], ] & sets[edge[e, 2], ]), TRUE))   # change in EVERY MPR
  } else {
    st <- if (mode == "acctran") .acctran_states(ix, fo$prelim) else .deltran_states(ix, fo$cost)
    sets <- matrix(FALSE, N, K); sets[cbind(seq_len(N), st)] <- TRUE
    chg <- which(st[edge[, 1]] != st[edge[, 2]])
  }
  dimnames(sets) <- list(node_name, univ)
  show <- function(r) paste(univ[r], collapse = "/")
  out$sets <- sets
  out$length <- as.integer(fo$length)
  out$n_ambiguous <- if (mode == "all" && tree$Nnode > 0)
    sum(rowSums(sets[(nt + 1):N, , drop = FALSE]) > 1) else 0L
  out$changes <- data.frame(
    Branch = node_name[edge[chg, 2]],
    State_From = vapply(chg, function(e) show(sets[edge[e, 1], ]), ""),
    State_To   = vapply(chg, function(e) show(sets[edge[e, 2], ]), ""),
    stringsAsFactors = FALSE)
  # CI / RI of the character: m = states - 1 (fewest possible steps), g = most steps
  # an unordered character can need (taxa scored minus the size of the commonest state)
  if (!any(is_poly) && K >= 1) {
    scored <- unlist(raw[!is_miss]); m <- K - 1; g <- length(scored) - max(table(scored))
    out$ci <- if (out$length > 0) m / out$length else NA_real_
    out$ri <- if (g > m) (g - out$length) / (g - m) else NA_real_
  }
  out
}

#' @export
print.synner_trace <- function(x, ...) {
  cat("Character ", x$character, " (", .trace_mode_label(x$mode), ")\n", sep = "")
  if (!length(x$univ)) { cat("  not scored in any taxon\n"); return(invisible(x)) }
  cat("  states: ", paste(x$univ, collapse = ", "), "   steps: ", x$length,
      "   CI: ", .fmt_idx(x$ci), "   RI: ", .fmt_idx(x$ri), "\n", sep = "")
  if (nrow(x$changes)) print(x$changes, row.names = FALSE) else cat("  no changes reported\n")
  invisible(x)
}

.fmt_idx <- function(v) if (is.na(v)) "NA" else formatC(v, format = "f", digits = 3)

.trace_mode_label <- function(mode) switch(mode,
  all     = "all most-parsimonious states",
  acctran = "ACCTRAN: changes as close to the root as possible",
  deltran = "DELTRAN: changes as close to the tips as possible")

# ------------------------------------------------------------------------------
# Drawing
# ------------------------------------------------------------------------------

# Coordinates of a rectangular tree. Children keep the order of the edge matrix,
# so a ladderized tree comes out ladderized. Tips are numbered top to bottom; an
# internal node sits halfway between its first and last child (as in ape).
#   x: branch lengths if requested and usable, else a cladogram (tips aligned)
.tree_layout <- function(tree, use_lengths = FALSE) {
  nt <- length(tree$tip.label); N <- nt + tree$Nnode
  e <- tree$edge
  kids <- split(e[, 2], factor(e[, 1], levels = seq_len(N)))
  root <- setdiff(e[, 1], e[, 2])[1]
  pre <- integer(0); stack <- root                      # pre-order, children in edge order
  while (length(stack)) {
    nd <- stack[1]; stack <- stack[-1]; pre <- c(pre, nd); stack <- c(kids[[nd]], stack)
  }
  tips <- pre[pre <= nt]
  y <- numeric(N); y[tips] <- rev(seq_along(tips))
  for (nd in rev(pre[pre > nt])) y[nd] <- mean(range(y[kids[[nd]]]))
  el <- tree$edge.length
  use_lengths <- isTRUE(use_lengths) && !is.null(el) && all(is.finite(el)) && all(el >= 0) && any(el > 0)
  x <- numeric(N)
  if (use_lengths) {
    len <- numeric(N); len[e[, 2]] <- el
    for (nd in pre[pre != root]) x[nd] <- x[e[match(nd, e[, 2]), 1]] + len[nd]
  } else {
    h <- numeric(N)                                     # branches from the node to its furthest tip
    for (nd in rev(pre[pre > nt])) h[nd] <- max(h[kids[[nd]]]) + 1
    x <- h[root] - h
  }
  list(x = x, y = y, root = root, nt = nt, N = N, tips = tips, branch_lengths = use_lengths)
}

# One circle (or a pie, when several states share a node), drawn in user coordinates;
# rx, ry are the radii in x and y units so that it looks round on the device.
.draw_pie <- function(x, y, rx, ry, cols, border = "black", lwd = 0.9) {
  k <- length(cols); n <- 28
  if (k == 1) {
    th <- seq(0, 2 * pi, length.out = n * 2 + 1)
    graphics::polygon(x + rx * cos(th), y + ry * sin(th), col = cols, border = border, lwd = lwd)
  } else for (j in seq_len(k)) {
    th <- pi / 2 + seq(2 * pi * (j - 1) / k, 2 * pi * j / k, length.out = n)
    graphics::polygon(c(x, x + rx * cos(th)), c(y, y + ry * sin(th)), col = cols[j], border = border, lwd = lwd)
  }
}

#' Draw a traced character on the tree
#'
#' Base-graphics plot of a result of \code{trace_character()}: branches coloured by
#' the state they carry, a circle at every node (a pie when the node is ambiguous,
#' hollow for a tip scored \code{?}), bars on the branches where the character
#' changes, a legend of the states and the title \dQuote{Character N / Parsimony
#' Score: L}. Colours follow \code{state_colors()}.
#'
#' @param trace A result of \code{trace_character()}.
#' @param branch_colors Colour the branches by state (grey where ambiguous). If \code{FALSE}, black branches.
#' @param show_changes Draw a bar across each branch that carries a change.
#' @param show_node_ids Write the node numbers (\dQuote{Node k} of the tables) next to the nodes.
#' @param show_tip_states Append the state scored in the matrix to each tip label.
#' @param use_branch_lengths Use the tree's branch lengths when it has them; otherwise a cladogram.
#' @param ladderize Ladderize the drawing (as in the Step 6 plot); node numbers are not affected.
#' @param tip_label_size Multiplier of the tip-label size (labels shrink automatically on large trees).
#' @param node_size Multiplier of the circle size.
#' @param title Draw the title (\dQuote{Character N}, \dQuote{Parsimony Score: L}).
#' @param legend Draw the legend of the states.
#' @return Invisibly, the node coordinates (list \code{x}, \code{y}).
#' @export
plot_character_trace <- function(trace, branch_colors = TRUE, show_changes = TRUE,
                                 show_node_ids = FALSE, show_tip_states = FALSE,
                                 use_branch_lengths = FALSE, ladderize = TRUE,
                                 tip_label_size = 1, node_size = 1, title = TRUE, legend = TRUE) {
  if (!inherits(trace, "synner_trace")) stop("'trace' must come from trace_character().")
  tr <- trace$tree
  if (isTRUE(ladderize)) tr <- ape::ladderize(tr, right = TRUE)
  lay <- .tree_layout(tr, use_branch_lengths)
  nt <- lay$nt; N <- lay$N; edge <- tr$edge
  x <- lay$x; y <- lay$y
  univ <- trace$univ; K <- length(univ)
  cols <- state_colors(univ)
  sets <- trace$sets
  has_poly <- any(trace$polymorphic); has_miss <- any(trace$missing)
  show_ambig <- trace$mode == "all" && trace$n_ambiguous > 0

  op <- graphics::par(mar = c(1, 1, if (isTRUE(title)) 6.2 else 1, 1), xpd = FALSE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::plot.new()
  pin <- graphics::par("pin")

  # ---- geometry in inches: left strip (legend + root stem), tree, tip labels ----------
  disp <- gsub("_", " ", tr$tip.label)
  if (isTRUE(show_tip_states)) {
    obs <- vapply(tr$tip.label, function(t) { s <- trace$observed[[t]]
      if (any(s %in% c("?", "-"))) s[1] else if (length(s) > 1) paste0("[", paste(s, collapse = ""), "]") else s }, "")
    disp <- paste0(disp, "   [", obs, "]")
  }
  row_in <- pin[2] / nt
  cex_lab <- tip_label_size * min(1, 0.85 * row_in / graphics::strheight("Mg", units = "inches", cex = 1, font = 3))
  cex_lab <- max(cex_lab, 0.3)
  univ_lab <- vapply(univ, function(s) {
    nm <- unname(trace$state_names[s])
    if (length(nm) == 1 && !is.na(nm) && nzchar(nm)) paste0(s, " = ", nm) else s }, "")
  leg_txt <- c(univ_lab, if (show_ambig) "ambiguous", if (has_miss) "missing (?)")
  leg_in <- if (isTRUE(legend) && K > 0)
    max(graphics::strwidth(c("States", leg_txt), units = "inches", cex = 0.95)) + 0.6 else 0
  stem_in <- 0.25
  node_r <- min(0.085 * node_size, 0.42 * row_in)      # circle radius, inches
  tip_r  <- 0.7 * node_r
  repeat {
    lab_in <- max(graphics::strwidth(disp, units = "inches", cex = cex_lab, font = 3)) + tip_r + 0.15
    avail <- pin[1] - leg_in - stem_in - lab_in
    if (avail >= 0.35 * pin[1] || cex_lab <= 0.3) break
    cex_lab <- cex_lab * 0.9
  }
  avail <- max(avail, 0.2 * pin[1])
  xr <- diff(range(x)); if (xr <= 0) xr <- 1
  sx <- xr / avail                                     # x units per inch
  xlim <- c(min(x) - (leg_in + stem_in) * sx, max(x) + lab_in * sx)
  ylim <- c(0.5, nt + 0.5)
  graphics::plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
  sy <- diff(ylim) / pin[2]                            # y units per inch

  # ---- branches: each branch is coloured by the state set of the node below it -----
  set_col <- function(r) if (!branch_colors) "black" else if (sum(r) == 1) cols[which(r)] else .AMBIGUOUS_COLOR
  node_col <- if (K > 0) vapply(seq_len(N), function(i) set_col(sets[i, ]), "") else rep("black", N)
  p <- edge[, 1]; ch <- edge[, 2]
  lw <- 2.4
  graphics::segments(x[p], y[p], x[p], y[ch], col = node_col[ch], lwd = lw, lend = 2)   # vertical
  graphics::segments(x[p], y[ch], x[ch], y[ch], col = node_col[ch], lwd = lw, lend = 2) # horizontal
  graphics::segments(x[lay$root] - stem_in * 0.8 * sx, y[lay$root], x[lay$root], y[lay$root],
                     col = node_col[lay$root], lwd = lw, lend = 2)                      # root stem

  # ---- change bars -----------------------------------------------------------------
  if (isTRUE(show_changes) && K > 0) {
    chg <- if (trace$mode == "all")
      which(vapply(seq_len(nrow(edge)), function(e) !any(sets[p[e], ] & sets[ch[e], ]), TRUE))
    else which(vapply(seq_len(nrow(edge)), function(e) which(sets[p[e], ]) != which(sets[ch[e], ]), TRUE))
    if (length(chg)) {
      xm <- (x[p[chg]] + x[ch[chg]]) / 2
      graphics::segments(xm, y[ch[chg]] - 0.3, xm, y[ch[chg]] + 0.3, col = "black", lwd = 2.6, lend = 1)
    }
  }

  # ---- node symbols ----------------------------------------------------------------
  for (i in seq_len(N)) {
    is_tip <- i <= nt
    r <- if (is_tip) tip_r else node_r
    if (is_tip) {
      nm <- tr$tip.label[i]
      if (trace$missing[[nm]] || K == 0) {             # not scored: hollow circle
        .draw_pie(x[i], y[i], r * sx, r * sy, "white", border = "gray40"); next
      }
      cl <- cols[trace$observed[[nm]]]                 # scored state(s); several = polymorphism
    } else {
      cl <- if (K > 0 && any(sets[i, ])) cols[sets[i, ]] else "white"
    }
    .draw_pie(x[i], y[i], r * sx, r * sy, unname(cl))
  }
  if (isTRUE(show_node_ids))
    graphics::text(x[(nt + 1):N] - (node_r + 0.02) * sx, y[(nt + 1):N] + (node_r + 0.02) * sy,
                   seq_len(N - nt), adj = c(1, 0), cex = 0.6, col = "gray35")

  # ---- tip labels (italic) -----------------------------------------------------------
  tp <- seq_len(nt)                                    # tips are nodes 1..nt, in tip.label order
  graphics::text(x[tp] + (tip_r + 0.06) * sx, y[tp], disp, adj = c(0, 0.5), font = 3, cex = cex_lab)

  # ---- legend (in the strip left of the root) ----------------------------------------
  if (isTRUE(legend) && K > 0) {
    lg_fill <- c(unname(cols), if (show_ambig) .AMBIGUOUS_COLOR, if (has_miss) "white")
    graphics::legend("topleft", legend = leg_txt, pch = c(rep(22, length(lg_fill) - has_miss), if (has_miss) 21),
                     pt.bg = lg_fill, col = c(rep("black", length(lg_fill) - has_miss), if (has_miss) "gray40"),
                     pt.cex = 1.5, bty = "n", title = "States", title.adj = 0, cex = 0.95, inset = c(0, 0))
  }

  # ---- title ----------------------------------------------------------------------------
  if (isTRUE(title)) {
    at <- mean(graphics::par("usr")[1:2])
    cname <- if (is.null(trace$char_name)) "" else trace$char_name
    graphics::mtext(paste0("Character ", trace$character, if (nzchar(cname)) paste0(": ", substr(cname, 1, 80))),
                    side = 3, line = 3.7, at = at, font = 2, cex = if (nzchar(cname)) 1.25 else 1.7)
    graphics::mtext(if (K == 0) "not scored in any taxon" else paste("Parsimony Score:", trace$length),
                    side = 3, line = 1.9, at = at, cex = 1.35)
    if (K > 0) graphics::mtext(paste("Reconstruction:", .trace_mode_label(trace$mode)),
                               side = 3, line = 0.6, at = at, cex = 0.85, col = "gray35")
  }
  invisible(list(x = x, y = y))
}
