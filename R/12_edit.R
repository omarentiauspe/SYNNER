# ==============================================================================
# Editing the phenotypic matrix (used by "Step 2: Matrix & Trace" in the app)
# ==============================================================================
#
# The matrix is the list returned by read_morpho_matrix():
#   taxa, chars (per taxon, a list of state vectors, one per character), n_chars.
# Editing adds three optional fields, created on demand and kept in step with the
# characters when characters are added or removed:
#   char_names   character vector, one name per character ("" = no name)
#   state_names  list, one named character vector per character (names = state symbols)
#   edited       logical matrix taxa x characters: TRUE where a cell was changed/added
# Every function returns a NEW matrix object; the input is never modified. The files
# the matrix came from are never touched.

# Adds the optional fields if they are missing or out of step.
.matrix_meta <- function(mm) {
  n <- mm$n_chars; taxa <- mm$taxa
  if (is.null(mm$char_names) || length(mm$char_names) != n) mm$char_names <- rep("", n)
  if (is.null(mm$state_names) || length(mm$state_names) != n) mm$state_names <- rep(list(character()), n)
  if (is.null(mm$edited) || !identical(dim(mm$edited), c(length(taxa), n)))
    mm$edited <- matrix(FALSE, length(taxa), n)
  mm
}

# A name or label: one line, trimmed, at most 200 characters.
.clean_label <- function(x) {
  x <- if (is.null(x) || !length(x) || is.na(x[1])) "" else as.character(x[1])
  x <- trimws(gsub("\\s+", " ", x))
  substr(x, 1, 200)
}

# Position of a taxon given by name or number.
.taxon_index <- function(mm, taxon) {
  i <- if (is.character(taxon)) match(taxon, mm$taxa) else as.integer(taxon)
  if (length(i) != 1 || is.na(i) || i < 1 || i > length(mm$taxa)) stop("Unknown taxon: ", taxon)
  i
}
.char_index <- function(mm, k) {
  k <- suppressWarnings(as.integer(k))
  if (length(k) != 1 || is.na(k) || k < 1 || k > mm$n_chars)
    stop("Character position must be between 1 and ", mm$n_chars, ".")
  k
}

#' Read a state typed by the user
#'
#' Accepts a single state (a digit \code{0}-\code{9}), \code{?} (missing),
#' \code{-} (inapplicable) or a polymorphism in TNT format, e.g. \code{[01]}.
#'
#' @param x A single string.
#' @return A character vector of states (several for a polymorphism).
#' @keywords internal
#' @noRd
.parse_state_value <- function(x) {
  x <- if (is.null(x) || !length(x) || is.na(x[1])) "" else gsub("\\s", "", as.character(x[1]))
  if (grepl("^[0-9?-]$", x)) return(x)
  if (grepl("^\\[[0-9]{2,}\\]$", x))
    return(sort(unique(strsplit(substr(x, 2, nchar(x) - 1), "")[[1]])))
  stop("'", x, "' is not a valid state. Use a digit 0-9, ? (missing), - (inapplicable) ",
       "or a polymorphism such as [01].")
}

#' Edit the phenotypic matrix: states, characters, names
#'
#' Functions that change a matrix read with \code{read_morpho_matrix()} and return
#' the changed copy (the files on disk are never modified).
#' \itemize{
#'   \item \code{matrix_set_state()} sets one cell, or a block of cells when \code{taxon} or
#'     \code{k} has several values. \code{value} is a digit 0-9, \code{?},
#'     \code{-} or a TNT-style polymorphism such as \code{[01]}.
#'   \item \code{matrix_add_character()} inserts a new character after position \code{after}
#'     (0 = first, default = last); every taxon gets \code{state}.
#'   \item \code{matrix_remove_character()} deletes the character(s) at position(s) \code{k}
#'     (the last remaining character cannot be removed).
#'   \item \code{matrix_set_char_name()} and \code{matrix_set_state_name()} attach a name to a
#'     character, or to a state (\code{0}-\code{9}) of one character. An empty name removes it.
#'   \item \code{write_phylip_matrix()} writes the matrix as a Phylip file (polymorphisms as
#'     \code{[01]}), \code{write_matrix_names()} writes the character and state names as a CSV.
#' }
#' Positions are 1-based (the first character is 1), whatever numbering the app displays.
#'
#' @param mm A matrix from \code{read_morpho_matrix()} (or an earlier result of these functions).
#' @param taxon Taxon name(s) or row number(s).
#' @param k Character position (1 = first character). \code{matrix_set_state()} and
#'   \code{matrix_remove_character()} accept several.
#' @param value,state A state, see Details.
#' @param after Position after which the new character is inserted.
#' @param name Name to attach.
#' @param file Output file.
#' @param char_base Number of the first character in the CSV (0 for TNT numbering, 1 for R).
#' @return The changed matrix (the \code{write_*} functions return \code{file}, invisibly).
#' @name matrix_edit
#' @examples
#' f <- tempfile(fileext = ".phy")
#' writeLines(c("3 3", "A 010", "B 1?1", "C 001"), f)
#' m <- read_morpho_matrix(f)
#' m <- matrix_set_state(m, "A", 2, "[01]")
#' m <- matrix_add_character(m, after = 3, state = "?")
#' m <- matrix_set_char_name(m, 1, "Skull: shape")
#' m <- matrix_set_state_name(m, 1, "0", "round")
#' write_phylip_matrix(m, tempfile(fileext = ".phy"))
#' f2 <- tempfile(fileext = ".csv")
#' write_matrix_names(m, f2)
#' m <- matrix_import_names(read_morpho_matrix(f), f2)
NULL

#' @rdname matrix_edit
#' @export
matrix_set_state <- function(mm, taxon, k, value) {
  mm <- .matrix_meta(mm)
  if (!length(taxon) || !length(k)) stop("Choose at least one taxon and one character.")
  i <- vapply(seq_along(taxon), function(j) .taxon_index(mm, taxon[j]), integer(1))
  k <- vapply(k, function(x) .char_index(mm, x), integer(1))
  st <- .parse_state_value(value)
  for (t in i) mm$chars[[t]][k] <- list(st)
  mm$edited[i, k] <- TRUE
  mm
}

#' @rdname matrix_edit
#' @export
matrix_add_character <- function(mm, after = mm$n_chars, state = "?", name = "") {
  mm <- .matrix_meta(mm)
  after <- suppressWarnings(as.integer(after))
  if (length(after) != 1 || is.na(after) || after < 0 || after > mm$n_chars)
    stop("'after' must be between 0 and ", mm$n_chars, ".")
  st <- .parse_state_value(state)
  mm$chars <- lapply(mm$chars, function(ch) append(ch, list(st), after = after))
  mm$char_names <- append(mm$char_names, .clean_label(name), after = after)
  mm$state_names <- append(mm$state_names, list(character()), after = after)
  ed <- mm$edited; n <- ncol(ed)
  mm$edited <- cbind(ed[, seq_len(after), drop = FALSE],
                     matrix(TRUE, nrow(ed), 1),
                     ed[, seq_len(n - after) + after, drop = FALSE])
  mm$n_chars <- mm$n_chars + 1L
  mm
}

#' @rdname matrix_edit
#' @export
matrix_remove_character <- function(mm, k) {
  mm <- .matrix_meta(mm)
  if (!length(k)) stop("Choose at least one character.")
  k <- unique(vapply(k, function(x) .char_index(mm, x), integer(1)))
  if (length(k) >= mm$n_chars) stop("The last remaining character cannot be removed.")
  mm$chars <- lapply(mm$chars, function(ch) ch[-k])
  mm$char_names <- mm$char_names[-k]
  mm$state_names <- mm$state_names[-k]
  mm$edited <- mm$edited[, -k, drop = FALSE]
  mm$n_chars <- mm$n_chars - length(k)
  mm
}

#' @rdname matrix_edit
#' @export
matrix_set_char_name <- function(mm, k, name) {
  mm <- .matrix_meta(mm)
  mm$char_names[.char_index(mm, k)] <- .clean_label(name)
  mm
}

#' @rdname matrix_edit
#' @export
matrix_set_state_name <- function(mm, k, state, name) {
  mm <- .matrix_meta(mm)
  k <- .char_index(mm, k)
  state <- as.character(state)[1]
  if (is.na(state) || !grepl("^[0-9]$", state)) stop("A state name belongs to a state 0-9.")
  name <- .clean_label(name)
  sn <- mm$state_names[[k]]
  if (!nzchar(name)) sn <- sn[names(sn) != state] else sn[state] <- name
  mm$state_names[[k]] <- sn
  mm
}

#' @rdname matrix_edit
#' @export
write_phylip_matrix <- function(mm, file) {
  tok <- function(s) if (length(s) == 1) s else paste0("[", paste(s, collapse = ""), "]")
  rows <- vapply(mm$taxa, function(t) paste0(vapply(mm$chars[[t]], tok, ""), collapse = ""), "")
  writeLines(c(paste(length(mm$taxa), mm$n_chars), paste(mm$taxa, rows)), file)
  invisible(file)
}

#' @rdname matrix_edit
#' @export
write_matrix_names <- function(mm, file, char_base = 1) {
  mm <- .matrix_meta(mm)
  out <- list()
  for (k in seq_len(mm$n_chars)) {
    cn <- mm$char_names[k]; sn <- mm$state_names[[k]]
    if (!nzchar(cn) && !length(sn)) next
    num <- k - 1 + char_base
    if (length(sn)) {
      o <- order(names(sn))
      out[[length(out) + 1]] <- data.frame(Character = num, Character_name = cn,
                                           State = names(sn)[o], State_name = unname(sn)[o],
                                           Position = k, stringsAsFactors = FALSE)
    } else {
      out[[length(out) + 1]] <- data.frame(Character = num, Character_name = cn,
                                           State = "", State_name = "", Position = k,
                                           stringsAsFactors = FALSE)
    }
  }
  df <- if (length(out)) do.call(rbind, out) else
    data.frame(Character = integer(), Character_name = character(), State = character(),
               State_name = character(), Position = integer(), stringsAsFactors = FALSE)
  utils::write.csv(df, file, row.names = FALSE)
  invisible(file)
}

#' @rdname matrix_edit
#' @details \code{matrix_import_names()} reads a CSV written by \code{write_matrix_names()} and
#'   \emph{replaces} all character and state names of \code{mm} with its contents, so a session can be
#'   continued later. Rows are matched by the \code{Position} column (1 = first character); if the file
#'   has no such column, by \code{Character} using \code{char_base}. Rows that do not fit the matrix are
#'   skipped. The result carries a \code{"report"} attribute (counts of imported and skipped rows).
#' @export
matrix_import_names <- function(mm, file, char_base = 1) {
  mm <- .matrix_meta(mm)
  d <- tryCatch(utils::read.csv(file, stringsAsFactors = FALSE, colClasses = "character",
                                na.strings = character(), fileEncoding = "UTF-8-BOM"),
                error = function(e) stop("Could not read the names file: ", conditionMessage(e)))
  need <- c("Character_name", "State", "State_name")
  if (!all(need %in% names(d)) || !any(c("Position", "Character") %in% names(d)))
    stop("This is not a names file written by 'Export matrix data' (expected columns: Character, ",
         "Character_name, State, State_name).")
  pos <- if ("Position" %in% names(d)) suppressWarnings(as.integer(d$Position)) else
    suppressWarnings(as.integer(round(as.numeric(d$Character) - char_base + 1)))
  mm$char_names <- rep("", mm$n_chars)
  mm$state_names <- rep(list(character()), mm$n_chars)
  n_char <- 0L; n_state <- 0L; skipped <- 0L
  for (i in seq_len(nrow(d))) {
    k <- pos[i]; st <- trimws(d$State[i]); nm <- .clean_label(d$State_name[i]); cn <- .clean_label(d$Character_name[i])
    if (is.na(k) || k < 1 || k > mm$n_chars) { skipped <- skipped + 1L; next }
    if (nzchar(cn) && !nzchar(mm$char_names[k])) { mm$char_names[k] <- cn; n_char <- n_char + 1L }
    if (nzchar(st) || nzchar(nm)) {
      if (grepl("^[0-9]$", st) && nzchar(nm)) { mm <- matrix_set_state_name(mm, k, st, nm); n_state <- n_state + 1L }
      else skipped <- skipped + 1L
    }
  }
  attr(mm, "report") <- list(characters = n_char, states = n_state, skipped = skipped)
  mm
}
