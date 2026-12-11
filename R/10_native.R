#' Read the taxon rows of a matrix file (Phylip, plain text or TNT)
#'
#' Internal helper shared by \code{read_morpho_matrix()} and
#' \code{create_tnt_files()}. It removes everything that is not a taxon row:
#' empty lines, the Phylip/TNT size header (\code{"14 785"}), comment lines
#' (starting with \code{;}, \code{'} or \code{&}) and TNT command lines.
#'
#' A line is a TNT command only when its \emph{first word is exactly} one of
#' \code{xread}, \code{nstates}, \code{ccode}, \code{proc} or \code{comments}
#' (optionally glued to \code{/} or \code{;}, as in \code{proc/;}). Taxa whose
#' names merely \emph{start} with those letters (\code{Procyon_lotor},
#' \code{Commersonia}) are kept. A taxon literally named \code{proc} (or one of
#' the other command words) cannot be told apart from the command and is dropped.
#'
#' @param matrix_file Path to the matrix file.
#' @return A list with character vectors \code{taxa} and \code{seqs}.
#' @keywords internal
#' @noRd
.read_matrix_rows <- function(matrix_file) {
  ln <- trimws(readLines(matrix_file, warn = FALSE))
  ln <- ln[nzchar(ln)]
  is_command <- grepl("^(xread|nstates|ccode|proc|comments)(\\s|/|;|$)", ln, ignore.case = TRUE)
  is_comment <- grepl("^[;'&]", ln)
  is_header  <- grepl("^\\d+\\s+\\d+$", ln)
  ln <- ln[!(is_command | is_comment | is_header)]
  parts <- strsplit(ln, "\\s+")
  parts <- parts[vapply(parts, length, 1L) >= 2]
  list(taxa = vapply(parts, `[`, "", 1),
       seqs = vapply(parts, function(p) paste(p[-1], collapse = ""), ""))
}

#' Read a morphological matrix (Phylip, plain text or TNT) into a list of state sets
#'
#' Handles polymorphisms in brackets (e.g. \code{[01]}) and missing/inapplicable
#' symbols (\code{?}, \code{-}), which are treated as the full state set.
#'
#' Only numeric states (\code{0}-\code{9}) are supported, because the pipeline
#' identifies characters and states by number (as TNT does in its \code{apo}
#' listing). A matrix using letters as state symbols is rejected with an
#' explicit error instead of being silently converted to \code{NA}.
#'
#' @param matrix_file Path to a matrix file (.phy/.txt/.tnt).
#' @return A list with \code{taxa}, \code{chars} (per taxon, a list of state vectors, one per character)
#'   and \code{n_chars}.
#' @export
read_morpho_matrix <- function(matrix_file) {
  rows <- .read_matrix_rows(matrix_file)
  if (!length(rows$taxa)) stop("No taxon rows found in matrix file: ", matrix_file)
  split1 <- function(s) regmatches(s, gregexpr("\\[[^]]*\\]|.", s))[[1]]
  chars <- lapply(rows$seqs, function(s) lapply(split1(s), function(x) {
    if (grepl("^\\[", x)) strsplit(gsub("[][]", "", x), "")[[1]] else x }))
  names(chars) <- rows$taxa
  n <- unique(vapply(chars, length, 1L))
  if (length(n) != 1) stop("Taxa have different numbers of characters: ", paste(n, collapse = ", "))
  used <- unique(unlist(chars))
  bad <- used[!grepl("^[0-9?-]$", used)]
  if (length(bad))
    stop("Unsupported state symbol(s): ", paste0("'", utils::head(bad, 8), "'", collapse = ", "),
         ". Only the digits 0-9, '?', '-' and [..] polymorphisms are supported ",
         "(states must be numeric to keep character/state numbering identical to TNT).")
  list(taxa = rows$taxa, chars = chars, n_chars = n)
}

#' Root a tree on an outgroup
#'
#' Places the root on the branch leading to the outgroup (a single taxon, or a
#' set of taxa that is monophyletic on the tree), using \code{ape::root()}.
#' Optimization lengths do not depend on the root, but the position of
#' changes on the branches next to the root does.
#'
#' @param tree An \code{ape::phylo} tree, or a Newick file path.
#' @param outgroup Character vector of tip labels. \code{NULL} returns the tree unchanged.
#' @return A rooted \code{phylo} tree.
#' @export
set_outgroup <- function(tree, outgroup = NULL) {
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (inherits(tree, "multiPhylo")) stop("Please supply a single tree.")
  outgroup <- unique(as.character(outgroup))
  outgroup <- outgroup[nzchar(outgroup)]
  if (!length(outgroup)) return(tree)
  miss <- setdiff(outgroup, tree$tip.label)
  if (length(miss)) stop("Outgroup taxa not found in the tree: ", paste(miss, collapse = ", "))
  if (length(outgroup) >= length(tree$tip.label))
    stop("The outgroup must be a proper subset of the taxa.")
  tree <- ape::root(tree, outgroup = outgroup, resolve.root = TRUE)
  tree$node.label <- NULL
  tree
}

# ==============================================================================
# PARSIMONY ENGINE
# ==============================================================================
#
# OVERVIEW. Every character is optimized independently on a FIXED tree. The goal is
# to decide which states the internal nodes carry, and therefore on which branches
# the character changes. Unordered (non-additive) characters with equal step cost
# are assumed: any state may change into any other state at a cost of one step.
# Four things must be told apart:
#
#   1. TREE LENGTH of a character: the minimum number of steps. It is the same for
#      every method below, because they all work with most-parsimonious
#      reconstructions (MPRs).
#   2. An MPR: one assignment of a state to every node whose number of changes equals
#      the tree length. A character usually has MANY MPRs.
#   3. A FINAL SET of a node: the states the node takes in AT LEAST ONE MPR.
#   4. A change is UNAMBIGUOUS when it occurs in EVERY MPR.
#
# "Which MPR is reported?" is the only difference between the methods:
#   none     (TNT-like)  report only what all MPRs agree on (no MPR is chosen)
#   acctran              choose the MPR with changes closest to the ROOT
#   deltran              choose the MPR with changes closest to the TIPS
# ==============================================================================

# Effective "infinity": the cost of giving a tip a state that is not in its observed
# set. It only has to exceed any real tree length, so that such a state is never
# chosen. (DELTRAN uses a larger BIG because its change costs are weighted by depth.)
.INF <- 1e6

# Pre-computes the traversal orders of a cladewise (pre-order) tree once, so the
# per-character loops do not repeat the work.
#   nt, N    number of tips and of all nodes. Node ids follow ape: tips are 1..nt,
#            internal nodes nt+1..N, so a node id is also a row number in every matrix
#            used below (one row per node).
#   children list; element i holds the ids of the children of node i (empty for tips)
#   pre      internal nodes in pre-order  (every parent comes BEFORE its children)
#   post     internal nodes in post-order (every parent comes AFTER its children);
#            this is simply `pre` reversed, which is valid for a cladewise tree
#   root     the one node that is never a child; a basal polytomy is a legal root
#   depth    number of branches between each node and the root (root = 0). DELTRAN
#            uses it to measure "how far toward the tips" a change is.
.tree_index <- function(tree) {
  nt <- length(tree$tip.label); N <- nt + tree$Nnode
  e <- tree$edge                                      # two columns: parent, child
  children <- split(e[, 2], factor(e[, 1], levels = seq_len(N)))
  pre <- unique(e[, 1])                       # internal nodes, parents before children
  root <- setdiff(e[, 1], e[, 2])[1]
  depth <- integer(N)                         # number of branches between a node and the root
  # Parents are visited before children, so a parent's depth is final when it is used.
  for (nd in pre) depth[children[[nd]]] <- depth[nd] + 1L
  list(nt = nt, N = N, children = children, pre = pre, post = rev(pre),
       root = root, depth = depth)
}

# Exact parsimony for ONE character on a tree of any degree (binary or polytomous).
#
# Cost recursion (Sankoff form; for binary trees it is Fitch's algorithm):
#   D[n, s]  = minimum steps inside the subtree of n if n has state s
#            = sum over children c of  min( D[c, s], min(D[c, ]) + 1 )
# Tips have D = 0 for states in their (polymorphic/missing) set and "infinite" otherwise.
#   * preliminary (down-pass) set of n  : states s with D[n, s] minimal
#     (for a polytomy this is the set of states present in the largest number of
#      children, i.e. Fitch's rule generalised to any number of descendants)
#   * tree length                       : min(D[root, ])
#   * U[n, s] = minimum steps OUTSIDE the subtree of n if n has state s (up-pass)
#   * final set of n                    : states s with D[n, s] + U[n, s] == length,
#     i.e. all states n takes in at least one most-parsimonious reconstruction (MPR)
#
# Arguments
#   ix       the list from .tree_index()
#   tipsets  list with one element per tip (in tree$tip.label order): the character
#            vector of states allowed at that tip. A polymorphism [01] gives c("0","1");
#            a missing/inapplicable tip ("?" or "-") has already been replaced by
#            the full state universe by the caller.
#   univ     sorted character vector of all states observed in this character;
#            column j of every matrix below stands for state univ[j]
# Value (all matrices have one row per node and one column per state)
#   length   tree length of the character
#   prelim   logical; TRUE where s is in the preliminary (down-pass) set of n
#   final    logical; TRUE where s is in the final set of n (some MPR uses it)
#   cost     the numeric matrix D (needed again by DELTRAN)
.optimize_character <- function(ix, tipsets, univ) {
  nt <- ix$nt; N <- ix$N; K <- length(univ)
  # D: cost of the subtree below each node for each possible node state.
  # M: what a parent "pays" for a child c, given the parent's state s:
  #      M[c, s] = min( D[c, s],            child also has s  -> no step on branch
  #                     min(D[c, ]) + 1 )   child takes its best state -> one step
  D <- matrix(0, N, K); M <- matrix(0, N, K)
  # Tip rows: 0 for allowed states, .INF for forbidden ones.
  D[seq_len(nt), ] <- matrix(vapply(tipsets, function(s) ifelse(univ %in% s, 0, .INF), numeric(K)),
                             nrow = nt, byrow = TRUE)
  # For a tip min(D) is 0, so M = min(D, 1): 0 where the state is allowed, otherwise 1
  # (the tip pays one step because its own state differs from the parent's).
  M[seq_len(nt), ] <- pmin(D[seq_len(nt), , drop = FALSE], 1)
  # DOWN-PASS (tips -> root). Post-order guarantees every child is finished first.
  for (nd in ix$post) {
    d <- colSums(M[ix$children[[nd]], , drop = FALSE])   # sum the children's payments, per state
    D[nd, ] <- d; M[nd, ] <- pmin(d, min(d) + 1)
  }
  len <- min(D[ix$root, ])                                # tree length of this character
  # UP-PASS (root -> tips). U[c, s] = cheapest way to explain EVERYTHING OUTSIDE the
  # subtree of c when c is given state s. For a child c of node nd:
  #   W[c, t] = U[nd, t] + D[nd, t] - M[c, t]
  #           = cost of the whole tree if nd has state t, minus c's own contribution,
  #             i.e. what the rest of the tree costs when nd has state t;
  # then c either keeps t (no step) or switches to s at one extra step.
  U <- matrix(0, N, K)
  for (nd in ix$pre) {
    ch <- ix$children[[nd]]
    W <- matrix(U[nd, ] + D[nd, ], length(ch), K, byrow = TRUE) - M[ch, , drop = FALSE]
    U[ch, ] <- pmin(W, apply(W, 1, min) + 1)
  }
  rmin <- apply(D, 1, min)                                # best subtree cost of each node
  list(length = len,
       prelim = D == rmin,                    # down-pass sets   (N x K logical)
       final  = (D + U) == len,               # all-MPR state sets (N x K logical)
       cost   = D)                            # down-pass costs D[n, s] (used by DELTRAN)
}

# ACCTRAN (accelerated transformation; Farris 1970, Swofford & Maddison 1987).
# Top-down resolution on the down-pass (preliminary) sets: a node keeps its
# parent's state whenever that state is in the node's preliminary set, so a
# change is placed on the MOST ROOTWARD branch at which the subtree below can
# no longer be explained without it. (Resolving with the final sets instead,
# as the previous version did, delays changes toward the tips.)
# Remaining ties (root state, or the new state when the parent state is not
# allowed) are broken by the lowest state symbol, which is deterministic.
#
# Why this accelerates changes: the preliminary set of a node holds the states that
# its own subtree prefers. If the parent's state is NOT among them, the subtree cannot
# keep the parent's state without an extra step inside it, so the change is booked
# on the branch just above the node, as early (rootward) as possible. If the parent's
# state IS among them, the node simply inherits it and no step is booked here.
# Returns an integer vector: for every node the index (column) of its chosen state.
.acctran_states <- function(ix, prelim) {
  st <- integer(ix$N)
  st[ix$root] <- which(prelim[ix$root, ])[1]          # root: lowest state of its preliminary set
  for (nd in ix$pre) for (cc in ix$children[[nd]])    # parents are resolved before children
    st[cc] <- if (prelim[cc, st[nd]]) st[nd]          # parent's state allowed -> inherit it, no change
              else which(prelim[cc, ])[1]             # else change here, to the lowest allowed state
  st
}

# DELTRAN (delayed transformation; Swofford & Maddison 1987).
# Mirror image of ACCTRAN: among all most-parsimonious reconstructions (MPRs), the one
# whose changes sit as close to the TIPS as possible, i.e. the MPR for which the summed
# depth (number of branches from the root) of the branches carrying a change is maximal.
# A simple top-down "keep the parent's state if possible" rule is NOT enough, because
# the choice of the root state and of the state of a forced change decides how far later
# changes can be delayed. The optimum is therefore found exactly with a weighted Sankoff
# pass: a change on the branch leading to node c costs  B - depth(c),  where B exceeds
# the summed depth of all branches. Minimising the total cost first minimises the number
# of changes (= tree length, an MPR) and then maximises the depth of the changes.
# Ties between equally good states are broken in favour of "no change on this branch",
# then of the lowest state symbol, so the result is deterministic.
# `cost` is the matrix returned by .optimize_character(); its tip rows (0 / .INF)
# encode the observed (polymorphic / missing) tip states.
#
# Worked reasoning for the weights. Let every change on the branch above node c cost
# w(c) = B - depth(c) instead of 1. Because B is larger than the sum of all depths,
# one extra change always costs more than any saving in depth, so the cheapest
# assignment has the fewest changes (an MPR). Among MPRs, a change on a deeper
# branch (larger depth) is cheaper, so the cheapest MPR places its changes as deep as
# possible, i.e. closest to the tips. ACCTRAN is the same idea with the opposite sign.
# Returns an integer vector: for every node the index (column) of its chosen state.
.deltran_states <- function(ix, cost) {
  nt <- ix$nt; N <- ix$N; K <- ncol(cost)
  BIG <- 1e12                                         # forbidden tip state; far above any weighted cost
  B <- sum(ix$depth) + 1                              # exceeds the summed depth of all branches
  w <- B - ix$depth                                   # cost of a change on the branch above each node
  # E[n, s]: cheapest WEIGHTED cost of the subtree of n when n has state s.
  # M[c, s]: what a parent with state s pays for child c (keep s, or change at cost w[c]).
  E <- matrix(0, N, K)
  E[seq_len(nt), ] <- ifelse(cost[seq_len(nt), , drop = FALSE] >= .INF, BIG, 0)   # tip data
  M <- matrix(0, N, K)                                # M[c, s] = min(E[c, s], min(E[c, ]) + w[c])
  for (i in seq_len(nt)) M[i, ] <- pmin(E[i, ], min(E[i, ]) + w[i])
  # Down-pass: same recursion as .optimize_character(), but a change now costs w[c].
  for (nd in ix$post) {
    E[nd, ] <- colSums(M[ix$children[[nd]], , drop = FALSE])
    M[nd, ] <- pmin(E[nd, ], min(E[nd, ]) + w[nd])
  }
  # Up-pass (back-tracking): choose the root state with the lowest total weighted cost,
  # then give each child the cheapest state GIVEN its parent's state.
  st <- integer(N)
  st[ix$root] <- which.min(E[ix$root, ])
  for (nd in ix$pre) for (cc in ix$children[[nd]]) {
    p <- st[nd]                                       # the parent's state is already fixed
    tot <- E[cc, ] + w[cc] * (seq_len(K) != p)        # cost of giving cc each state, given the parent state
    best <- min(tot)
    st[cc] <- if (tot[p] <= best) p else which.min(tot)   # tie -> no change; otherwise cheapest state
  }
  st
}

#' Native (pure R) character optimization, modelled on TNT's apomorphy listing
#'
#' Parsimony optimization of every character on a fixed tree, without TNT.
#' The default mode (\code{ambiguous = "none"}) lists the changes that occur in every
#' most-parsimonious reconstruction, which is the kind of listing TNT's \code{apo}
#' command produces. Its agreement with TNT's own output has not been tested here;
#' compare the two on your data before relying on them being identical.
#'
#' \strong{Algorithm.} For each character an exact two-pass parsimony algorithm is
#' run. On binary trees it is identical to Fitch's down-pass/up-pass; unlike a
#' plain Fitch implementation it is also exact on \strong{polytomies} (a node with
#' k descendants takes the states present in the largest number of descendants and
#' adds k minus that count steps). The up-pass yields, for each node, the set of states
#' it takes in at least one most-parsimonious reconstruction (its "final" set).
#'
#' \strong{Reported changes} (\code{ambiguous = "none"}, the TNT-like default): a branch
#' is reported when the final sets of parent and child share no state, i.e. the
#' change is unambiguous. If a set holds several states it is written the way
#' TNT prints it (e.g. \code{02}) and, like in the TNT log parser, becomes the number 2.
#'
#' \strong{ACCTRAN} (\code{ambiguous = "acctran"}): every ambiguity is resolved by
#' accelerated transformation, moving each change as close to the root as possible
#' (see Swofford & Maddison 1987). The result is always a most-parsimonious
#' reconstruction, so the number of changes equals the tree length.
#'
#' \strong{DELTRAN} (\code{ambiguous = "deltran"}): every ambiguity is resolved by
#' delayed transformation, moving each change as close to the tips as possible, so
#' that parallel gains are preferred over an early gain followed by a reversal (the
#' opposite of ACCTRAN). Among all most-parsimonious reconstructions it returns the one
#' whose changes are deepest in the tree (exact, via a weighted Sankoff pass).
#' ACCTRAN and DELTRAN differ only in where ambiguous changes are placed, never in
#' the number of steps. Remaining exact ties are broken in favour of "no change",
#' then of the lowest state symbol.
#'
#' \strong{Outgroup.} If \code{outgroup} is given the tree is first rooted on it
#' (see \code{set_outgroup()}). Tree length is independent of the root, but changes on the
#' branches adjacent to the root are not (TNT roots on the first taxon of its matrix).
#' A tree with a basal polytomy (unrooted Newick) is optimized with the polytomy as root.
#'
#' @param tree An \code{ape::phylo} tree (polytomies allowed) or Newick file path.
#' @param matrix_file Matrix file path (Phylip/TNT/txt), or an object from \code{read_morpho_matrix()}.
#' @param ambiguous \code{"none"} (default, TNT-like: only unambiguous changes), \code{"acctran"}
#'   (resolve all ambiguity by ACCTRAN, changes as close to the root as possible) or \code{"deltran"}
#'   (resolve all ambiguity by DELTRAN, changes as close to the tips as possible).
#' @param char_base First character number in the output: 0 (default) reproduces TNT's numbering, 1 gives R-style numbering.
#' @param outgroup Optional character vector of tip labels used to root the tree.
#' @return A list: \code{changes} (data.frame Species, Character, State_From, State_To),
#'   \code{tree} (rooted, with \code{node.label} = 1..Nnode, so "Node k" matches), \code{lengths}
#'   (steps per character), \code{states} (per character, a vector of state sets for tips then nodes).
#' @references Swofford, D.L. & Maddison, W.P. (1987) Reconstructing ancestral character states
#'   under Wagner parsimony. Mathematical Biosciences 87: 199-229.
#' @export
native_optimize <- function(tree, matrix_file, ambiguous = c("none", "acctran", "deltran"),
                            char_base = 0, outgroup = NULL) {
  # ---- 1. Validate the arguments and read the inputs --------------------------
  ambiguous <- match.arg(ambiguous)                   # one of "none", "acctran", "deltran"
  if (is.character(tree)) tree <- ape::read.tree(tree)
  if (inherits(tree, "multiPhylo")) stop("Please supply a single tree.")
  mm <- if (is.character(matrix_file)) read_morpho_matrix(matrix_file) else matrix_file
  miss <- setdiff(tree$tip.label, mm$taxa)
  if (length(miss)) stop("Taxa in tree absent from matrix: ", paste(miss, collapse = ", "))
  # ---- 2. Root, order and label the tree -------------------------------------
  # The root does not change tree length, but it decides where changes next to it fall.
  if (!is.null(outgroup)) tree <- set_outgroup(tree, outgroup)
  tree <- ape::reorder.phylo(tree, "cladewise")       # the traversal orders assume pre-order
  # Node k of the output ("Node k") is internal node nt + k; the labels travel with the
  # tree to the plot, so that the numbers on the plot match the CSV.
  tree$node.label <- as.character(seq_len(tree$Nnode))
  ix <- .tree_index(tree); nt <- ix$nt
  edge <- tree$edge                                   # one row per branch: parent, child
  node_name <- c(tree$tip.label, paste("Node", seq_len(tree$Nnode)))   # row names of the output

  out_sp <- out_ch <- out_from <- out_to <- list()
  lens <- integer(mm$n_chars)
  states <- vector("list", mm$n_chars)
  # ---- 3. Optimize the characters one by one ---------------------------------
  for (k in seq_len(mm$n_chars)) {
    # State set of every tip for character k (a polymorphism holds several states).
    raw <- lapply(tree$tip.label, function(t) mm$chars[[t]][[k]])
    # "?" and "-" mean "any state": they must not add states to the universe and are
    # given the whole universe below, so such a tip never forces a change.
    is_miss <- vapply(raw, function(x) any(x %in% c("?", "-")), TRUE)
    univ <- sort(unique(unlist(raw[!is_miss])))      # states actually observed
    if (length(univ) == 0) next                      # character entirely missing: nothing to report
    tipsets <- lapply(seq_along(raw), function(i) if (is_miss[i]) univ else raw[[i]])
    fo <- .optimize_character(ix, tipsets, univ)     # down-pass + up-pass (shared by all methods)
    lens[k] <- fo$length
    if (ambiguous %in% c("acctran", "deltran")) {
      # ---- ACCTRAN / DELTRAN: pick ONE most-parsimonious reconstruction. -------
      # Every node then has exactly one state, and a change is any branch whose two
      # ends differ. All ambiguity is therefore resolved, and the number of reported
      # changes equals the tree length.
      st <- if (ambiguous == "acctran") .acctran_states(ix, fo$prelim)   # changes toward the root
            else .deltran_states(ix, fo$cost)                            # changes toward the tips
      lab <- univ[st]                                # state symbol of every node
      states[[k]] <- lab
      chg <- which(lab[edge[, 1]] != lab[edge[, 2]]) # branches that carry a change
      from <- lab[edge[chg, 1]]; to <- lab[edge[chg, 2]]
    } else {
      # ---- "none" (TNT-like): do NOT choose an MPR; use the FINAL sets. --------
      # A branch is reported only when the final sets of parent and child share no
      # state: every MPR must then change on that branch (an unambiguous change).
      # If either set has several states, some MPR avoids the change, so the branch
      # is not reported. Hence this mode usually reports FEWER changes than the tree
      # length, exactly as a listing of unambiguous synapomorphies does.
      # Multi-state sets are written without separator ("02") to mimic TNT's
      # listing; they are later read as the number 2, like in the TNT log parser.
      setstr <- apply(fo$final, 1, function(r) paste(univ[r], collapse = ""))
      states[[k]] <- apply(fo$final, 1, function(r) paste(univ[r], collapse = "/"))
      chg <- which(vapply(seq_len(nrow(edge)), function(e)
        !any(fo$final[edge[e, 1], ] & fo$final[edge[e, 2], ]), TRUE))
      from <- setstr[edge[chg, 1]]; to <- setstr[edge[chg, 2]]
    }
    # Record the changes. The "Species" column holds the node that sits BELOW the
    # branch (a tip name or "Node k"); Character is k-1 (TNT numbering) unless char_base = 1.
    if (length(chg)) {
      out_sp[[k]] <- node_name[edge[chg, 2]]
      out_ch[[k]] <- rep(k - 1 + char_base, length(chg))
      out_from[[k]] <- from; out_to[[k]] <- to
    }
  }
  # ---- 4. Assemble the table of changes -----------------------------------------
  df <- data.frame(Species = as.character(unlist(out_sp)), Character = as.numeric(unlist(out_ch)),
                   State_From = as.character(unlist(out_from)), State_To = as.character(unlist(out_to)),
                   stringsAsFactors = FALSE)
  suppressWarnings({ df$State_From <- as.integer(df$State_From); df$State_To <- as.integer(df$State_To) })
  rownames(df) <- NULL
  list(changes = df, tree = tree, lengths = lens, states = states)
}

#' Run the optimization natively (MP) or with TNT
#'
#' @param tree_file Newick tree file.
#' @param matrix_file Matrix file (Phylip/TNT).
#' @param method \code{"native"} or \code{"tnt"}.
#' @param tnt_path Path to TNT binary (needed for \code{"tnt"}).
#' @param working_dir Directory for TNT intermediate files.
#' @param ambiguous Passed to \code{native_optimize()}: \code{"none"} (TNT-like), \code{"acctran"} or \code{"deltran"}.
#' @param outgroup Optional tip label(s) to root the tree on. With \code{method = "tnt"} only the
#'   first label is used: the tree is re-rooted on it and its matrix row is moved to the first
#'   position, which is TNT's outgroup.
#' @return List with \code{tree} (labelled, ready for plotting), \code{changes} (adjusted data frame) and \code{method}.
#' @export
synner_optimize <- function(tree_file, matrix_file, method = c("native", "tnt"),
                            tnt_path = NULL, working_dir = getwd(), ambiguous = "none",
                            outgroup = NULL) {
  method <- match.arg(method)
  # ---- Native route: everything is done in R, no external program ----------------
  if (method == "native") {
    nat <- native_optimize(tree_file, matrix_file, ambiguous, outgroup = outgroup)
    return(list(method = method, native = nat, tree = nat$tree, changes = nat$changes))
  }
  # ---- TNT route: the package only prepares the input, calls TNT and parses its log.
  # The optimization itself is done by TNT's "apo" command (see write_tnt_script());
  # `ambiguous` has no effect here, because the listing is whatever TNT prints.
  if (is.null(tnt_path) || !file.exists(tnt_path)) stop("A valid 'tnt_path' is required for method = 'tnt'.")
  old <- setwd(working_dir); on.exit(setwd(old))
  tr <- ape::read.tree(tree_file)
  if (length(outgroup) > 1) warning("TNT uses a single terminal outgroup; using '", outgroup[1], "'.")
  if (!is.null(outgroup)) { outgroup <- outgroup[1]; tr <- set_outgroup(tr, outgroup) }
  fmt <- if (grepl("^\\s*\\d+\\s+\\d+\\s*$", readLines(matrix_file, 1))) "phylip" else "tnt"
  create_tnt_files(matrix_file, tr, "matrix.tnt", "tree.tnt", format = fmt, outgroup = outgroup)
  write_tnt_script()
  run_tnt(tnt_path, "SYNNER.tnt", working_dir)
  syn <- adjust_node_numbers(parse_synapomorphies("SYNNER-LOG.txt"))
  clean_tagged_tree("OUTPUT.nex", "OUTPUT_mod.tre")
  process_tree_file("OUTPUT_mod.tre", "OUTPUT_TREE.tre", include_tip_values = FALSE)
  tl <- transfer_node_labels(tr, compare_tree_nodes(tr, ape::read.tree("OUTPUT_TREE.tre")))
  list(method = method, tnt = list(changes = syn, tree = tl), tree = tl, changes = syn)
}
