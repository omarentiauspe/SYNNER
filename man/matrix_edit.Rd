% Hand-written to match the roxygen comments in R/12_edit.R
\name{matrix_edit}
\alias{matrix_edit}
\alias{matrix_set_state}
\alias{matrix_add_character}
\alias{matrix_remove_character}
\alias{matrix_set_char_name}
\alias{matrix_set_state_name}
\alias{write_phylip_matrix}
\alias{write_matrix_names}
\alias{matrix_import_names}
\title{Edit the phenotypic matrix: states, characters, names}
\usage{
matrix_set_state(mm, taxon, k, value)

matrix_add_character(mm, after = mm$n_chars, state = "?", name = "")

matrix_remove_character(mm, k)

matrix_set_char_name(mm, k, name)

matrix_set_state_name(mm, k, state, name)

write_phylip_matrix(mm, file)

write_matrix_names(mm, file, char_base = 1)

matrix_import_names(mm, file, char_base = 1)
}
\arguments{
\item{mm}{A matrix from \code{read_morpho_matrix()} (or an earlier result of these functions).}

\item{taxon}{Taxon name or row number.}

\item{k}{Character position (1 = first character).}

\item{value, state}{A state: a digit 0-9, \code{?}, \code{-} or a polymorphism such as \code{[01]}
(for \code{matrix_set_state_name()}, a single digit 0-9).}

\item{after}{Position after which the new character is inserted.}

\item{name}{Name to attach.}

\item{file}{Output file.}

\item{char_base}{Number of the first character in the CSV (0 for TNT numbering, 1 for R).}
}
\value{
The changed matrix (the \code{write_*} functions return \code{file}, invisibly).
}
\description{
Functions that change a matrix read with \code{read_morpho_matrix()} and return
the changed copy (the files on disk are never modified).
}
\details{
\itemize{
  \item \code{matrix_set_state()} sets one cell.
  \item \code{matrix_add_character()} inserts a new character after position \code{after}
    (0 = first, default = last); every taxon gets \code{state}.
  \item \code{matrix_remove_character()} deletes the character at position \code{k}
    (the last remaining character cannot be removed).
  \item \code{matrix_set_char_name()} and \code{matrix_set_state_name()} attach a name to a
    character, or to a state (\code{0}-\code{9}) of one character. An empty name removes it.
  \item \code{write_phylip_matrix()} writes the matrix as a Phylip file (polymorphisms as
    \code{[01]}), \code{write_matrix_names()} writes the character and state names as a CSV.
}
\code{matrix_import_names()} reads a CSV written by \code{write_matrix_names()} and
  \emph{replaces} all character and state names of \code{mm} with its contents, so a session can be
  continued later. Rows are matched by the \code{Position} column (1 = first character); if the file
  has no such column, by \code{Character} using \code{char_base}. Rows that do not fit the matrix are
  skipped. The result carries a \code{"report"} attribute (counts of imported and skipped rows).

Positions are 1-based (the first character is 1), whatever numbering the app displays.
}
\examples{
f <- tempfile(fileext = ".phy")
writeLines(c("3 3", "A 010", "B 1?1", "C 001"), f)
m <- read_morpho_matrix(f)
m <- matrix_set_state(m, "A", 2, "[01]")
m <- matrix_add_character(m, after = 3, state = "?")
m <- matrix_set_char_name(m, 1, "Skull: shape")
m <- matrix_set_state_name(m, 1, "0", "round")
write_phylip_matrix(m, tempfile(fileext = ".phy"))
f2 <- tempfile(fileext = ".csv")
write_matrix_names(m, f2)
m <- matrix_import_names(read_morpho_matrix(f), f2)
}
