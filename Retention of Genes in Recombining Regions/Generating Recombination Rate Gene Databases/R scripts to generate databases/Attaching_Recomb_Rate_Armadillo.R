########################################################################

# Attaching Recombination Rate Categories to Nine-Banded Armadillo Genes

########################################################################

# packages

library(tidyverse)
library(sjmisc)
library(regioneR)
library(hablar)
library(readxl)

########################################################################

#################################################

# load data recombination rate data

# this code loads in the recombination map
recomb_map <- read_tsv("armadillo_bins_average.txt", col_names=c("chr","start","end","recomb_rate"))
recomb_map$recomb_rate <- as.numeric(as.character(recomb_map$recomb_rate))

# this code ranks the recombination rate and divides them into four groups
sorted_recomb_map <- recomb_map[order(recomb_map$recomb_rate, decreasing = TRUE),]
groups <- split_var(sorted_recomb_map, sorted_recomb_map$recomb_rate, n = 4)

# attaching color to recombination rate category
groups$color[groups$`sorted_recomb_map$recomb_rate_g`==4] = "red"
groups$color[groups$`sorted_recomb_map$recomb_rate_g`==3] = "lightpink"
groups$color[groups$`sorted_recomb_map$recomb_rate_g`==2] = "deepskyblue"
groups$color[groups$`sorted_recomb_map$recomb_rate_g`==1] = "blue"

# remove rows with NA
recomb_df <- na.omit(groups)

# creates percentile
recomb_df <- recomb_df %>%
  mutate(percent_rank = rank(recomb_df$recomb_rate)/length(recomb_df$recomb_rate))
annotations <- toGRanges(recomb_df, start = recomb_df$start, end= recomb_df$end, y=recomb_df$recomb_rate)

# changing locs to gene ids
genes <- read_tsv("only_genes_armadillo.gff", col_names=c("chr","liftoff","gene","start","end","nothing","strand","nada","ID")) 
locs <- read_excel("armadillo_locs.xlsx") 
genes <- data.frame(genes)
protein_coding <- genes %>% filter(grepl('gene_biotype=protein_coding',ID))
gff_id <- cbind(protein_coding$chr,protein_coding$start,protein_coding$end, str_split_fixed(protein_coding$ID, ';',2))
gff_id <- data.frame(gff_id)
colnames(gff_id) <- c("chr","start","end","gene","other")
gff_id$gene <- str_remove(gff_id$gene, 'ID=gene-')

gene_list <- cbind(gff_id$chr,gff_id$start,gff_id$end, gff_id$gene)
colnames(gene_list) <- c("chr","start","end","Armadillo") 
gene_list <- data.frame(gene_list)

db <- merge(gene_list,locs, by.x = "Armadillo",all.x=TRUE) 

db$All_equal <- toupper(db$Dog) == toupper(db$Human) & toupper(db$Human) == toupper(db$Mouse)
db$HSA_CFA <- toupper(db$Dog) == toupper(db$Human)
db$HSA_MMU <- toupper(db$Human) == toupper(db$Mouse)
db$CFA_MMU <- toupper(db$Dog) == toupper(db$Mouse)

db$Armadillo <- if_else_(db$All_equal == T, db$Human, db$Armadillo,missing=db$Armadillo)
db$Armadillo <- if_else_(db$HSA_CFA == T, db$Human, db$Armadillo,missing=db$Armadillo)
db$Armadillo <- if_else_(db$HSA_MMU == T, db$Human, db$Armadillo,missing=db$Armadillo)
db$Armadillo <- if_else_(db$CFA_MMU == T, db$Dog, db$Armadillo,missing=db$Armadillo)

new_gff <- cbind(db$chr,db$start,db$end,db$Armadillo)
colnames(new_gff) <- c("chr","start","end","gene")
new_gff <- data.frame(new_gff)

gene_granges <- toGRanges(new_gff)

overlaps <- findOverlaps(annotations,gene_granges)
annotations_matched <- annotations[queryHits(overlaps)]
mcols(annotations_matched) <- cbind.data.frame(
  mcols(annotations_matched),
  mcols(gene_granges[subjectHits(overlaps)])
)


#raw genes db
recomb_overlap_df <- cbind(annotations_matched$recomb_rate,annotations_matched$sorted_recomb_map.recomb_rate_g,annotations_matched$color,annotations_matched$percent_rank,
                           annotations_matched$start.1,annotations_matched$end.1,annotations_matched$gene)
colnames(recomb_overlap_df) <- c('Recomb_Rate','Rate_Cat',"color",'Percentile_Rank','Start','End','Gene')
recomb_overlap_df <- data.frame(recomb_overlap_df)
recomb_overlap_df$chr <- new_gff$chr[match(recomb_overlap_df$Gene,new_gff$gene)]

write.csv(recomb_overlap_df, "armadillo_raw_genes_db.csv")  

# for duplicated genes
duplicated_genes <- recomb_overlap_df[recomb_overlap_df$Gene %in% recomb_overlap_df$Gene[duplicated(recomb_overlap_df$Gene)],]
write.csv(duplicated_genes, "armadillo_duplicated_genes.csv")  

#official genes
official_rates <- recomb_overlap_df %>% group_by(Gene) %>% slice_sample(n = 1)
write.csv(official_rates, "armadillo_official_genes.csv") 
