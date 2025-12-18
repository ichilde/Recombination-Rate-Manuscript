########################################################################

# Calculating Retention of Genes in Low and High Recombining Regions on the Autosomes - for all 13 mammals

########################################################################

# packages

library(tidyverse)
library(sjmisc)
library(hablar)

#######################################################################

# load in recombination rate gene database (the official database file)
#aardvark
recomb_rate_db <- read_csv("aardvark_official_genes.csv")

#human
recomb_rate_db <- read_csv("human_official_genes.csv")

#cat
recomb_rate_db <- read_csv("cat_official_genes.csv")

#dog
recomb_rate_db <- read_csv("dog_official_genes.csv")

#elephant
recomb_rate_db <- read_csv("elephant_official_genes.csv")

#armadillo
recomb_rate_db <- read_csv("armadillo_official_genes.csv")

#cow
recomb_rate_db <- read_csv("cow_official_genes.csv")

#pig
recomb_rate_db <- read_csv("pig_official_genes.csv")

#bat
recomb_rate_db <- read_csv("bat_official_genes.csv")

#mouse
recomb_rate_db <- read_csv("mouse_official_genes.csv")
recomb_rate_db$Gene = toupper(recomb_rate_db$Gene)

#whale
recomb_rate_db <- read_csv("whale_official_genes.csv")

#rhino
recomb_rate_db <- read_csv("rhino_official_genes.csv")

#sloth
recomb_rate_db <- read_csv("sloth_official_genes.csv")



# load in list of genes found in conserved low and high recombination rate regions
genes_low_recomb <- read_tsv("autosome_low.txt",col_names = "Gene")
genes_low_recomb <- data.frame(genes_low_recomb)

genes_high_recomb <- read_tsv("autosome_high.txt",col_names = "Gene")
genes_high_recomb <- data.frame(genes_high_recomb)

recomb_rate_db_gene <- data.frame(recomb_rate_db$Gene)
colnames(recomb_rate_db_gene) <- "Gene"

low_gene_match_all <- inner_join(genes_low_recomb,recomb_rate_db_gene,by="Gene")
low_gene_match_all_total <- count(low_gene_match_all)
high_gene_match_all <- inner_join(genes_high_recomb,recomb_rate_db_gene,by="Gene")
high_gene_match_all_total <- count(high_gene_match_all)


# relaxed recombination categories
# lowest rate cat (1 and 2)
match_low_relaxed <- c(1,2)
relaxed_lowest_rate_rows <- filter(recomb_rate_db, grepl(paste(match_low_relaxed,collapse="|"),Rate_Cat))
relaxed_lowest_rate_rows_gene_list <- data.frame(relaxed_lowest_rate_rows$Gene)
colnames(relaxed_lowest_rate_rows_gene_list) <- "Gene"

# highest rate cat (3 and 4)
match_high_relaxed <- c(3,4)
relaxed_highest_rate_rows <- filter(recomb_rate_db, grepl(paste(match_high_relaxed,collapse="|"),Rate_Cat))
relaxed_highest_rate_rows_gene_list <- data.frame(relaxed_highest_rate_rows$Gene)
colnames(relaxed_highest_rate_rows_gene_list) <- "Gene"

# calculating how many genes are the same in the species of interest and our gene list from conserved regions
low_gene_match_relaxed <- inner_join(genes_low_recomb,relaxed_lowest_rate_rows_gene_list,by="Gene")
high_gene_match_relaxed <- inner_join(genes_high_recomb,relaxed_highest_rate_rows_gene_list,by="Gene")

percent_low_cat_1_2 <- (nrow(low_gene_match_relaxed)/1138)*100
percent_high_cat_3_4 <- (nrow(high_gene_match_relaxed)/1565)*100

# writing the shared gene list to a text file

# aardvark
write_tsv(low_gene_match_relaxed,"aardvark_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"aardvark_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# human
write_tsv(low_gene_match_relaxed,"human_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"human_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# cat
write_tsv(low_gene_match_relaxed,"cat_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"cat_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# dog
write_tsv(low_gene_match_relaxed,"dog_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"dog_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# elephant
write_tsv(low_gene_match_relaxed,"elephant_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"elephant_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# armadillo
write_tsv(low_gene_match_relaxed,"armadillo_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"armadillo_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# cow
write_tsv(low_gene_match_relaxed,"cow_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"cow_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# pig
write_tsv(low_gene_match_relaxed,"pig_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"pig_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# bat
write_tsv(low_gene_match_relaxed,"bat_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"bat_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# mouse
write_tsv(low_gene_match_relaxed,"mouse_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"mouse_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# whale
write_tsv(low_gene_match_relaxed,"whale_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"whale_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# rhino
write_tsv(low_gene_match_relaxed,"rhino_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"rhino_high_relaxed_auto_gene_list.txt",col_names = FALSE)

# sloth
write_tsv(low_gene_match_relaxed,"sloth_low_relaxed_auto_gene_list.txt",col_names = FALSE)
write_tsv(high_gene_match_relaxed,"sloth_high_relaxed_auto_gene_list.txt",col_names = FALSE)