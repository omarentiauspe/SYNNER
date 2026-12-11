#' Write Standard TNT Script File
#'
#' Writes a standard macro script for TNT (Tree analysis using New Technology) to a file.
#' This script includes commands for loading data, collapsing nodes, generating consensus trees, saving trees, and exporting in NEXUS format.
#'
#' @param file Character string. The path to the output file. Defaults to \code{"SYNNER.tnt"}.
#'
#' @return Invisibly returns \code{NULL}. The function is called for its side effect of writing to a file.
#'
#' @export

write_tnt_script <- function(file = "SYNNER.tnt") {
  tnt_content <- "macro= ;
log SYNNER-LOG.txt;
run matrix.tnt;
run tree.tnt;
colla 0;
nelsen;
taxname=;
apo [-;
ttags-;
ttags(;
naked-;
colla 0;
nelsen;
ttags);
tplot;
tsave *OUTPUT.tre;
save*;
tsave/;
tplot;
export - OUTPUT.nex; 

log/;
quit;
proc/;
"
  writeLines(tnt_content, file)
}
