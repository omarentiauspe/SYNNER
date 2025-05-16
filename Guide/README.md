
# A tutorial for SYNNER #

SYNNER is an R-pipeline designed to manipulate .TXT style morphological matrices and Newick phylogenetic trees, convert them in .TNT format, run a TNT analysis for character optimization, 
classify the output and plot the results in high-resolution .PDF files. This should assist in reproducing higher quality .PDF or .PNG format figures intended for publication, as well as allowing a higher degree of user freedom in manipulating graphic content of figures.

This pipeline may work on two different phases: first, an R-independent phase, in which all analyses may be ran from outside the R environment. This phase includes steps 1-5. And second, an R-dependent phase, which runs entirely within R, from steps 6-9. Since SYNNER was developed and tested within Unix / MacOS, it is possible that users may experience difficulties when running commands in Windows. 

