To generate the necessary gene database with recombination rate information, you need an averaged recombination map, a gene annotation file (specifically gff) and a LOC file (from the LOC Files directory in this folder).

An averaged recombination map is generated based on what is described in Childers et al. (2026). 

A gff file first needs to be updated to remove the comments at the top of the file and extracted to only have genes (i.e., should only say genes in the third column). The columns should look like this:

chr algorithm(e.g., Gnomon) gene    start_coord end_coord   .   orientation .   metadata(e.g., ID=gene-BRCA1;DBxref=GeneID:22339999; etc.)

LOC files can be generated through orthology algorithms like OrthoFinder. LOC files be listed in the following columns: LOC of species of interest, Gene in dog, gene in human, gene in mouse. If dog, human or mouse is not used and another species is listed, this change will need to be edited in the R script.