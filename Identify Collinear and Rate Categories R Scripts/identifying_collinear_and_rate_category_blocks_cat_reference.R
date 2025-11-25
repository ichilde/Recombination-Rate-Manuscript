################################################################################################################

# Identifying Collinear Regions and Their Respective Recombination Rate Category (cat reference)

# Note: We have only listed the coordinates that were found to be conserved in sequence and rate category
# Note: This script is based off the lowest and highest rate windows of the cat (aka cat reference)

################################################################################################################

# packages

library(tidyverse)
library(karyoploteR)
library(sjmisc)
library(fuzzyjoin)
library(hablar)

################################################################################

### uploading recombination maps ###

# sloth (CHO)
CHO_recomb <- read_tsv("CHO_bins_average.txt", col_names=c("chr","start","end","recomb_rate"))
# human (HSA)
HSA_recomb <- read_tsv("HSA_bins_average.txt", col_names=c("chr","start","end","recomb_rate"))
# aardvark (OAF)
OAF_recomb <- read_tsv("OAF_bins_average.txt", col_names=c("chr","start","end","recomb_rate"))
# cat (FCA)
FCA_recomb <- read_tsv("FCA_bin_average.txt", col_names=c("chr","start","end","recomb_rate"))

### dividing recombination map into 4 rate categories ###

# sloth (CHO)
CHO_recomb$recomb_rate <- as.numeric(as.character(CHO_recomb$recomb_rate))

sorted_CHOrecomb <- CHO_recomb[order(CHO_recomb$recomb_rate, decreasing = TRUE),] # orders the recombination rates from highest to lowest

CHO_groups <- split_var(sorted_CHOrecomb, sorted_CHOrecomb$recomb_rate, n = 4) # splits the recombination rate into 4 equal categories and labels that in the last column

colnames(CHO_groups)[5] <- "recomb_cat"

CHO_groups$chr <- paste0("CHO",sep = "_", CHO_groups$chr)

# human (HSA)
HSA_recomb$recomb_rate <- as.numeric(as.character(HSA_recomb$recomb_rate))

sorted_HSArecomb <- HSA_recomb[order(HSA_recomb$recomb_rate, decreasing = TRUE),] # orders the recombination rates from highest to lowest

HSA_groups <- split_var(sorted_HSArecomb, sorted_HSArecomb$recomb_rate, n = 4) # splits the recombination rate into 4 equal categories and labels that in the last column

colnames(HSA_groups)[5] <- "recomb_cat"

HSA_groups$chr <- paste0("HSA",sep = "_", HSA_groups$chr)

# aardvark (OAF)
OAF_recomb$recomb_rate <- as.numeric(as.character(OAF_recomb$recomb_rate))

sorted_OAFrecomb <- OAF_recomb[order(OAF_recomb$recomb_rate, decreasing = TRUE),] # orders the recombination rates from highest to lowest

OAF_groups <- split_var(sorted_OAFrecomb, sorted_OAFrecomb$recomb_rate, n = 4) # splits the recombination rate into 4 equal categories and labels that in the last column

colnames(OAF_groups)[5] <- "recomb_cat"

OAF_groups$chr <- paste0("OAF",sep = "_", OAF_groups$chr)

# cat (FCA)
FCA_recomb$recomb_rate <- as.numeric(as.character(FCA_recomb$recomb_rate))

sorted_FCArecomb <- FCA_recomb[order(FCA_recomb$recomb_rate, decreasing = TRUE),] # orders the recombination rates from highest to lowest

FCA_groups <- split_var(sorted_FCArecomb, sorted_FCArecomb$recomb_rate, n = 4) # splits the recombination rate into 4 equal categories and labels that in the last column

colnames(FCA_groups)[5] <- "recomb_cat"

FCA_groups$chr <- paste0("FCA",sep = "_", FCA_groups$chr)

### isolating chromosomes ###

# sloth (CHO)
CHO_chr1 <- CHO_groups[CHO_groups$chr == "CHO_chr1",]
CHO_chr1_ordered <- CHO_chr1[order(CHO_chr1$start,decreasing = FALSE),]

CHO_chr2 <- CHO_groups[CHO_groups$chr == "CHO_chr2",]
CHO_chr2_ordered <- CHO_chr2[order(CHO_chr2$start,decreasing = FALSE),]

CHO_chr3 <- CHO_groups[CHO_groups$chr == "CHO_chr3",]
CHO_chr3_ordered <- CHO_chr3[order(CHO_chr3$start,decreasing = FALSE),]

CHO_chr4 <- CHO_groups[CHO_groups$chr == "CHO_chr4",]
CHO_chr4_ordered <- CHO_chr4[order(CHO_chr4$start,decreasing = FALSE),]

CHO_chr5 <- CHO_groups[CHO_groups$chr == "CHO_chr5",]
CHO_chr5_ordered <- CHO_chr5[order(CHO_chr5$start,decreasing = FALSE),]

CHO_chr6 <- CHO_groups[CHO_groups$chr == "CHO_chr6",]
CHO_chr6_ordered <- CHO_chr6[order(CHO_chr6$start,decreasing = FALSE),]

CHO_chr7 <- CHO_groups[CHO_groups$chr == "CHO_chr7",]
CHO_chr7_ordered <- CHO_chr7[order(CHO_chr7$start,decreasing = FALSE),]

CHO_chr8 <- CHO_groups[CHO_groups$chr == "CHO_chr8",]
CHO_chr8_ordered <- CHO_chr8[order(CHO_chr8$start,decreasing = FALSE),]

CHO_chr9 <- CHO_groups[CHO_groups$chr == "CHO_chr9",]
CHO_chr9_ordered <- CHO_chr9[order(CHO_chr9$start,decreasing = FALSE),]

CHO_chr10 <- CHO_groups[CHO_groups$chr == "CHO_chr10",]
CHO_chr10_ordered <- CHO_chr10[order(CHO_chr10$start,decreasing = FALSE),]

CHO_chr11 <- CHO_groups[CHO_groups$chr == "CHO_chr11",]
CHO_chr11_ordered <- CHO_chr11[order(CHO_chr11$start,decreasing = FALSE),]

CHO_chr12 <- CHO_groups[CHO_groups$chr == "CHO_chr12",]
CHO_chr12_ordered <- CHO_chr12[order(CHO_chr12$start,decreasing = FALSE),]

CHO_chr13 <- CHO_groups[CHO_groups$chr == "CHO_chr13",]
CHO_chr13_ordered <- CHO_chr13[order(CHO_chr13$start,decreasing = FALSE),]

CHO_chr14 <- CHO_groups[CHO_groups$chr == "CHO_chr14",]
CHO_chr14_ordered <- CHO_chr14[order(CHO_chr14$start,decreasing = FALSE),]

CHO_chr15 <- CHO_groups[CHO_groups$chr == "CHO_chr15",]
CHO_chr15_ordered <- CHO_chr15[order(CHO_chr15$start,decreasing = FALSE),]

CHO_chr16 <- CHO_groups[CHO_groups$chr == "CHO_chr16",]
CHO_chr16_ordered <- CHO_chr16[order(CHO_chr16$start,decreasing = FALSE),]

CHO_chr17 <- CHO_groups[CHO_groups$chr == "CHO_chr17",]
CHO_chr17_ordered <- CHO_chr17[order(CHO_chr17$start,decreasing = FALSE),]

CHO_chr18 <- CHO_groups[CHO_groups$chr == "CHO_chr18",]
CHO_chr18_ordered <- CHO_chr18[order(CHO_chr18$start,decreasing = FALSE),]

CHO_chr19 <- CHO_groups[CHO_groups$chr == "CHO_chr19",]
CHO_chr19_ordered <- CHO_chr19[order(CHO_chr19$start,decreasing = FALSE),]

CHO_chr20 <- CHO_groups[CHO_groups$chr == "CHO_chr20",]
CHO_chr20_ordered <- CHO_chr20[order(CHO_chr20$start,decreasing = FALSE),]

CHO_chr21 <- CHO_groups[CHO_groups$chr == "CHO_chr21",]
CHO_chr21_ordered <- CHO_chr21[order(CHO_chr21$start,decreasing = FALSE),]

CHO_chr22 <- CHO_groups[CHO_groups$chr == "CHO_chr22",]
CHO_chr22_ordered <- CHO_chr22[order(CHO_chr22$start,decreasing = FALSE),]

CHO_chr23 <- CHO_groups[CHO_groups$chr == "CHO_chr23",]
CHO_chr23_ordered <- CHO_chr23[order(CHO_chr23$start,decreasing = FALSE),]

CHO_chr24 <- CHO_groups[CHO_groups$chr == "CHO_chr24",]
CHO_chr24_ordered <- CHO_chr24[order(CHO_chr24$start,decreasing = FALSE),]

#human (HSA)
HSA_chr1 <- HSA_groups[HSA_groups$chr == "HSA_chr1",]
HSA_chr1_ordered <- HSA_chr1[order(HSA_chr1$start,decreasing = FALSE),]

HSA_chr2 <- HSA_groups[HSA_groups$chr == "HSA_chr2",]
HSA_chr2_ordered <- HSA_chr2[order(HSA_chr2$start,decreasing = FALSE),]

HSA_chr3 <- HSA_groups[HSA_groups$chr == "HSA_chr3",]
HSA_chr3_ordered <- HSA_chr3[order(HSA_chr3$start,decreasing = FALSE),]

HSA_chr4 <- HSA_groups[HSA_groups$chr == "HSA_chr4",]
HSA_chr4_ordered <- HSA_chr4[order(HSA_chr4$start,decreasing = FALSE),]

HSA_chr5 <- HSA_groups[HSA_groups$chr == "HSA_chr5",]
HSA_chr5_ordered <- HSA_chr5[order(HSA_chr5$start,decreasing = FALSE),]

HSA_chr6 <- HSA_groups[HSA_groups$chr == "HSA_chr6",]
HSA_chr6_ordered <- HSA_chr6[order(HSA_chr6$start,decreasing = FALSE),]

HSA_chr7 <- HSA_groups[HSA_groups$chr == "HSA_chr7",]
HSA_chr7_ordered <- HSA_chr7[order(HSA_chr7$start,decreasing = FALSE),]

HSA_chr8 <- HSA_groups[HSA_groups$chr == "HSA_chr8",]
HSA_chr8_ordered <- HSA_chr8[order(HSA_chr8$start,decreasing = FALSE),]

HSA_chr9 <- HSA_groups[HSA_groups$chr == "HSA_chr9",]
HSA_chr9_ordered <- HSA_chr9[order(HSA_chr9$start,decreasing = FALSE),]

HSA_chr10 <- HSA_groups[HSA_groups$chr == "HSA_chr10",]
HSA_chr10_ordered <- HSA_chr10[order(HSA_chr10$start,decreasing = FALSE),]

HSA_chr11 <- HSA_groups[HSA_groups$chr == "HSA_chr11",]
HSA_chr11_ordered <- HSA_chr11[order(HSA_chr11$start,decreasing = FALSE),]

HSA_chr12 <- HSA_groups[HSA_groups$chr == "HSA_chr12",]
HSA_chr12_ordered <- HSA_chr12[order(HSA_chr12$start,decreasing = FALSE),]

HSA_chr13 <- HSA_groups[HSA_groups$chr == "HSA_chr13",]
HSA_chr13_ordered <- HSA_chr13[order(HSA_chr13$start,decreasing = FALSE),]

HSA_chr14 <- HSA_groups[HSA_groups$chr == "HSA_chr14",]
HSA_chr14_ordered <- HSA_chr14[order(HSA_chr14$start,decreasing = FALSE),]

HSA_chr15 <- HSA_groups[HSA_groups$chr == "HSA_chr15",]
HSA_chr15_ordered <- HSA_chr15[order(HSA_chr15$start,decreasing = FALSE),]

HSA_chr16 <- HSA_groups[HSA_groups$chr == "HSA_chr16",]
HSA_chr16_ordered <- HSA_chr16[order(HSA_chr16$start,decreasing = FALSE),]

HSA_chr17 <- HSA_groups[HSA_groups$chr == "HSA_chr17",]
HSA_chr17_ordered <- HSA_chr17[order(HSA_chr17$start,decreasing = FALSE),]

HSA_chr18 <- HSA_groups[HSA_groups$chr == "HSA_chr18",]
HSA_chr18_ordered <- HSA_chr18[order(HSA_chr18$start,decreasing = FALSE),]

HSA_chr19 <- HSA_groups[HSA_groups$chr == "HSA_chr19",]
HSA_chr19_ordered <- HSA_chr19[order(HSA_chr19$start,decreasing = FALSE),]

HSA_chr20 <- HSA_groups[HSA_groups$chr == "HSA_chr20",]
HSA_chr20_ordered <- HSA_chr20[order(HSA_chr20$start,decreasing = FALSE),]

HSA_chr21 <- HSA_groups[HSA_groups$chr == "HSA_chr21",]
HSA_chr21_ordered <- HSA_chr21[order(HSA_chr21$start,decreasing = FALSE),]

HSA_chr22 <- HSA_groups[HSA_groups$chr == "HSA_chr22",]
HSA_chr22_ordered <- HSA_chr22[order(HSA_chr22$start,decreasing = FALSE),]

HSA_chrX <- HSA_groups[HSA_groups$chr == "HSA_chrX",]
HSA_chrX_ordered <- HSA_chrX[order(HSA_chrX$start,decreasing = FALSE),]

# aardvark (OAF)
OAF_chr1 <- OAF_groups[OAF_groups$chr == "OAF_chr1",]
OAF_chr1_ordered <- OAF_chr1[order(OAF_chr1$start,decreasing = FALSE),]

OAF_chr2 <- OAF_groups[OAF_groups$chr == "OAF_chr2",]
OAF_chr2_ordered <- OAF_chr2[order(OAF_chr2$start,decreasing = FALSE),]

OAF_chr3 <- OAF_groups[OAF_groups$chr == "OAF_chr3",]
OAF_chr3_ordered <- OAF_chr3[order(OAF_chr3$start,decreasing = FALSE),]

OAF_chr4 <- OAF_groups[OAF_groups$chr == "OAF_chr4",]
OAF_chr4_ordered <- OAF_chr4[order(OAF_chr4$start,decreasing = FALSE),]

OAF_chr5 <- OAF_groups[OAF_groups$chr == "OAF_chr5",]
OAF_chr5_ordered <- OAF_chr5[order(OAF_chr5$start,decreasing = FALSE),]

OAF_chr6 <- OAF_groups[OAF_groups$chr == "OAF_chr6",]
OAF_chr6_ordered <- OAF_chr6[order(OAF_chr6$start,decreasing = FALSE),]

OAF_chr7 <- OAF_groups[OAF_groups$chr == "OAF_chr7",]
OAF_chr7_ordered <- OAF_chr7[order(OAF_chr7$start,decreasing = FALSE),]

OAF_chr8 <- OAF_groups[OAF_groups$chr == "OAF_chr8",]
OAF_chr8_ordered <- OAF_chr8[order(OAF_chr8$start,decreasing = FALSE),]

OAF_chr9 <- OAF_groups[OAF_groups$chr == "OAF_chr9",]
OAF_chr9_ordered <- OAF_chr9[order(OAF_chr9$start,decreasing = FALSE),]

OAF_chrX <- OAF_groups[OAF_groups$chr == "OAF_chrX",]
OAF_chrX_ordered <- OAF_chrX[order(OAF_chrX$start,decreasing = FALSE),]

# cat (FCA)
FCA_chrA1 <- FCA_groups[FCA_groups$chr == "FCA_chrA1",]
FCA_chrA1_ordered <- FCA_chrA1[order(FCA_chrA1$start,decreasing = FALSE),]

FCA_chrA2 <- FCA_groups[FCA_groups$chr == "FCA_chrA2",]
FCA_chrA2_ordered <- FCA_chrA2[order(FCA_chrA2$start,decreasing = FALSE),]

FCA_chrA3 <- FCA_groups[FCA_groups$chr == "FCA_chrA3",]
FCA_chrA3_ordered <- FCA_chrA3[order(FCA_chrA3$start,decreasing = FALSE),]

FCA_chrB1 <- FCA_groups[FCA_groups$chr == "FCA_chrB1",]
FCA_chrB1_ordered <- FCA_chrB1[order(FCA_chrB1$start,decreasing = FALSE),]

FCA_chrB2 <- FCA_groups[FCA_groups$chr == "FCA_chrB2",]
FCA_chrB2_ordered <- FCA_chrB2[order(FCA_chrB2$start,decreasing = FALSE),]

FCA_chrB3 <- FCA_groups[FCA_groups$chr == "FCA_chrB3",]
FCA_chrB3_ordered <- FCA_chrB3[order(FCA_chrB3$start,decreasing = FALSE),]

FCA_chrB4 <- FCA_groups[FCA_groups$chr == "FCA_chrB4",]
FCA_chrB4_ordered <- FCA_chrB4[order(FCA_chrB4$start,decreasing = FALSE),]

FCA_chrC1 <- FCA_groups[FCA_groups$chr == "FCA_chrC1",]
FCA_chrC1_ordered <- FCA_chrC1[order(FCA_chrC1$start,decreasing = FALSE),]

FCA_chrC2 <- FCA_groups[FCA_groups$chr == "FCA_chrC2",]
FCA_chrC2_ordered <- FCA_chrC2[order(FCA_chrC2$start,decreasing = FALSE),]

FCA_chrD1 <- FCA_groups[FCA_groups$chr == "FCA_chrD1",]
FCA_chrD1_ordered <- FCA_chrD1[order(FCA_chrD1$start,decreasing = FALSE),]

FCA_chrD2 <- FCA_groups[FCA_groups$chr == "FCA_chrD2",]
FCA_chrD2_ordered <- FCA_chrD2[order(FCA_chrD2$start,decreasing = FALSE),]

FCA_chrD3 <- FCA_groups[FCA_groups$chr == "FCA_chrD3",]
FCA_chrD3_ordered <- FCA_chrD3[order(FCA_chrD3$start,decreasing = FALSE),]

FCA_chrD4 <- FCA_groups[FCA_groups$chr == "FCA_chrD4",]
FCA_chrD4_ordered <- FCA_chrD4[order(FCA_chrD4$start,decreasing = FALSE),]

FCA_chrE1 <- FCA_groups[FCA_groups$chr == "FCA_chrE1",]
FCA_chrE1_ordered <- FCA_chrE1[order(FCA_chrE1$start,decreasing = FALSE),]

FCA_chrE2 <- FCA_groups[FCA_groups$chr == "FCA_chrE2",]
FCA_chrE2_ordered <- FCA_chrE2[order(FCA_chrE2$start,decreasing = FALSE),]

FCA_chrE3 <- FCA_groups[FCA_groups$chr == "FCA_chrE3",]
FCA_chrE3_ordered <- FCA_chrE3[order(FCA_chrE3$start,decreasing = FALSE),]

FCA_chrF1 <- FCA_groups[FCA_groups$chr == "FCA_chrF1",]
FCA_chrF1_ordered <- FCA_chrF1[order(FCA_chrF1$start,decreasing = FALSE),]

FCA_chrF2 <- FCA_groups[FCA_groups$chr == "FCA_chrF2",]
FCA_chrF2_ordered <- FCA_chrF2[order(FCA_chrF2$start,decreasing = FALSE),]

FCA_chrX <- FCA_groups[FCA_groups$chr == "FCA_chrX",]
FCA_chrX_ordered <- FCA_chrX[order(FCA_chrX$start,decreasing = FALSE),]

### reading in coordinates from nucmer alignments ###

options(scipen =100, digits=4)

HSA_FCA_coords <- read_tsv("tab_FCA_hg38ref.coords")
HSA_FCA_coords <- HSA_FCA_coords %>% separate("[TAGS]",c("Human","Cat"))

HSA_OAF_coords <- read_tsv("tab_noninvertedX_OAF_onlychr_hg38ref_output.coords")
HSA_OAF_coords <- HSA_OAF_coords %>% separate("[TAGS]",c("Human","Aardvark"))

HSA_CHO_coords <- read_tsv("tab_noninvertedX_CHO_onlychr_hg38ref.coords")
HSA_CHO_coords <- HSA_CHO_coords %>% separate("[TAGS]",c("Human","Sloth"))

FCA_OAF_coords <- read_tsv("tab_noninvertedX_OAF_onlychr_FCAref_output.coords")
FCA_OAF_coords <- FCA_OAF_coords %>% separate("[TAGS]",c("Cat","Aardvark"))

FCA_CHO_coords <- read_tsv("tab_noninvertedX_CHO_onlychr_FCAref_output.coords")
FCA_CHO_coords <- FCA_CHO_coords %>% separate("[TAGS]",c("Cat","Sloth"))

CHO_OAF_coords <- read_tsv("tab_noninvertedX_OAF_onlychr_CHOref_output.coords")
CHO_OAF_coords <- CHO_OAF_coords %>% separate("[TAGS]",c("Sloth","Aardvark"))

### identifying collinear regions and respective recombination rate categories ###

###### Ancestral Chromosome 1 (human 1) ############################################## 

# narrowing down to collinear chromosomes

HSA_1_granges <- toGRanges(HSA_chr1_ordered,start=HSA_chr1_ordered$start,end=HSA_chr1_ordered$end)

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end)

CHO_1_granges <- toGRanges(CHO_chr1_ordered,start=CHO_chr1_ordered$start,end=CHO_chr1_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr C1
FCA_C1_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC1",Cat))
isolated_FCA_C1_HSA_1 <- dplyr::filter(FCA_C1_HSA_1, grepl(1,Human))
isolated_FCA_C1_HSA_1 <- data.frame(isolated_FCA_C1_HSA_1)
colnames(isolated_FCA_C1_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_FCA_C1_HSA_1 <- dplyr::filter(isolated_FCA_C1_HSA_1, grepl("^1$",human_chr))

b_36000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=36000000& isolated_FCA_C1_HSA_1$cat_start <=37500000,]
b_51000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=51000000& isolated_FCA_C1_HSA_1$cat_start <=52500000,]
b_52500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=52500000& isolated_FCA_C1_HSA_1$cat_start <=54000000,]
b_55500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=55500000& isolated_FCA_C1_HSA_1$cat_start <=57000000,]
b_61500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=61500000& isolated_FCA_C1_HSA_1$cat_start <=63000000,]
b_81000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=81000000& isolated_FCA_C1_HSA_1$cat_start <=82500000,]
b_82500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=82500000& isolated_FCA_C1_HSA_1$cat_start <=84000000,]

# identifying recombination rate category in human
c_45567034_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 45567034, end =47353134))
c_62237822_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 62237822, end =63810725))
c_63816935_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 63816935, end =65388421))
c_67169803_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 67169803, end =68837654))
c_73879373_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 73879373, end =75427623))
c_95266807_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 95266807, end =96982193))
c_96982193_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 96982193, end =98430364))

subsetByOverlaps(HSA_1_granges,c_45567034_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_62237822_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_63816935_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_73879373_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_95266807_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_96982193_AEK1_HSA)

# gathering coordinates for low regions between cat and aardvark

#cat chr C1
FCA_C1_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("C1",Cat))
isolated_FCA_C1_OAF_3 <- dplyr::filter(FCA_C1_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_C1_OAF_3 <- data.frame(isolated_FCA_C1_OAF_3)
colnames(isolated_FCA_C1_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_36000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=36000000& isolated_FCA_C1_OAF_3$cat_start <=37500000,]
OAF_51000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=51000000& isolated_FCA_C1_OAF_3$cat_start <=52500000,]
OAF_52500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=52500000& isolated_FCA_C1_OAF_3$cat_start <=54000000,]
OAF_55500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=55500000& isolated_FCA_C1_OAF_3$cat_start <=57000000,]
OAF_61500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=61500000& isolated_FCA_C1_OAF_3$cat_start <=63000000,]
OAF_81000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=81000000& isolated_FCA_C1_OAF_3$cat_start <=82500000,]
OAF_82500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=82500000& isolated_FCA_C1_OAF_3$cat_start <=84000000,]

# identifying recombination rate category in aardvark
c_483126911_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 483126911, end =485408394))
c_458403833_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 458403833, end =460596773))
c_456011829_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 456011829, end =458384022))
c_451216282_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 451216282, end =453672048))
c_440012756_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 440012756, end =442995784))
c_406175620_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 406175620, end =408697083))
c_404030751_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 404030751, end =406178557))

subsetByOverlaps(OAF_3_granges,c_483126911_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_458403833_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_456011829_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_451216282_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_440012756_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_406175620_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_404030751_AEK1_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr C1
FCA_C1_CHO_1 <- dplyr::filter(FCA_CHO_coords, grepl("C1",Cat))
isolated_FCA_C1_CHO_1 <- dplyr::filter(FCA_C1_CHO_1, grepl("chr1",Sloth))
isolated_FCA_C1_CHO_1 <- data.frame(isolated_FCA_C1_CHO_1)
colnames(isolated_FCA_C1_CHO_1) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C1_36000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=36000000& isolated_FCA_C1_CHO_1$cat_start <=37500000,]
CHO_C1_51000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=51000000& isolated_FCA_C1_CHO_1$cat_start <=52500000,]
CHO_C1_52500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=52500000& isolated_FCA_C1_CHO_1$cat_start <=54000000,]
CHO_C1_55500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=55500000& isolated_FCA_C1_CHO_1$cat_start <=57000000,]
CHO_C1_61500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=61500000& isolated_FCA_C1_CHO_1$cat_start <=63000000,]
CHO_C1_81000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=81000000& isolated_FCA_C1_CHO_1$cat_start <=82500000,]
CHO_C1_82500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=82500000& isolated_FCA_C1_CHO_1$cat_start <=84000000,]

# identifying recombination rate category in sloth
c_40550756_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 40550756, end =41946255))
c_58728674_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 58728674, end =60576115))
c_60586225_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 60586225, end =62251075))
c_64235477_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 64235477, end =66068692))
c_71531488_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 71531488, end =73221637))
c_95427300_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 95427300, end =97160582))
c_97160582_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 97160582, end =98735175))

subsetByOverlaps(CHO_1_granges,c_40550756_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_58728674_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_60586225_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_64235477_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_71531488_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_95427300_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_97160582_AEK1_CHO)

# gathering coordinates for high regions between cat and human

# cat chr C1
FCA_C1_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC1",Cat))
isolated_FCA_C1_HSA_1 <- dplyr::filter(FCA_C1_HSA_1, grepl(1,Human))
isolated_FCA_C1_HSA_1 <- data.frame(isolated_FCA_C1_HSA_1)
colnames(isolated_FCA_C1_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_FCA_C1_HSA_1 <- dplyr::filter(isolated_FCA_C1_HSA_1, grepl("^1$",human_chr))

HSA_C1_4500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=4500000& isolated_FCA_C1_HSA_1$cat_start <=6000000,]
HSA_C1_6000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=6000000& isolated_FCA_C1_HSA_1$cat_start <=7500000,]
HSA_C1_15000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=15000000& isolated_FCA_C1_HSA_1$cat_start <=16500000,]
HSA_C1_18000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=18000000& isolated_FCA_C1_HSA_1$cat_start <=19500000,]
HSA_C1_28500000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=28500000& isolated_FCA_C1_HSA_1$cat_start <=30000000,]
HSA_C1_45000000_window <- isolated_FCA_C1_HSA_1[isolated_FCA_C1_HSA_1$cat_end >=45000000& isolated_FCA_C1_HSA_1$cat_start <=46500000,]

# cat chr D2
FCA_D2_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrD2",Cat))
isolated_FCA_D2_HSA_1 <- dplyr::filter(FCA_D2_HSA_1, grepl(1,Human))
isolated_FCA_D2_HSA_1 <- data.frame(isolated_FCA_D2_HSA_1)
colnames(isolated_FCA_D2_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_FCA_D2_HSA_1 <- dplyr::filter(isolated_FCA_D2_HSA_1, grepl("^1$",human_chr))

HSA_D2_13500000_window <- isolated_FCA_D2_HSA_1[isolated_FCA_D2_HSA_1$cat_end >=13500000& isolated_FCA_D2_HSA_1$cat_start <=15000000,]
HSA_D2_15000000_window <- isolated_FCA_D2_HSA_1[isolated_FCA_D2_HSA_1$cat_end >=15000000& isolated_FCA_D2_HSA_1$cat_start <=16500000,]

# cat chr F1
FCA_F1_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrF1",Cat))
isolated_FCA_F1_HSA_1 <- dplyr::filter(FCA_F1_HSA_1, grepl(1,Human))
isolated_FCA_F1_HSA_1 <- data.frame(isolated_FCA_F1_HSA_1)
colnames(isolated_FCA_F1_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_FCA_F1_HSA_1 <- dplyr::filter(isolated_FCA_F1_HSA_1, grepl("^1$",human_chr))

HSA_F1_3000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=3000000& isolated_FCA_F1_HSA_1$cat_start <=4500000,]
HSA_F1_4500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=4500000& isolated_FCA_F1_HSA_1$cat_start <=6000000,]
HSA_F1_6000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=6000000& isolated_FCA_F1_HSA_1$cat_start <=7500000,]
HSA_F1_10500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=10500000& isolated_FCA_F1_HSA_1$cat_start <=12000000,]
HSA_F1_12000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=12000000& isolated_FCA_F1_HSA_1$cat_start <=13500000,]
HSA_F1_13500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=13500000& isolated_FCA_F1_HSA_1$cat_start <=15000000,]
HSA_F1_18000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=18000000& isolated_FCA_F1_HSA_1$cat_start <=19500000,]
HSA_F1_28500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=28500000& isolated_FCA_F1_HSA_1$cat_start <=30000000,]
HSA_F1_33000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=33000000& isolated_FCA_F1_HSA_1$cat_start <=34500000,]
HSA_F1_36000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=36000000& isolated_FCA_F1_HSA_1$cat_start <=37500000,]
HSA_F1_37500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=37500000& isolated_FCA_F1_HSA_1$cat_start <=39000000,]
HSA_F1_45000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=45000000& isolated_FCA_F1_HSA_1$cat_start <=46500000,]
HSA_F1_46500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=46500000& isolated_FCA_F1_HSA_1$cat_start <=48000000,]
HSA_F1_60000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=60000000& isolated_FCA_F1_HSA_1$cat_start <=61500000,]
HSA_F1_61500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=61500000& isolated_FCA_F1_HSA_1$cat_start <=63000000,]
HSA_F1_63000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=63000000& isolated_FCA_F1_HSA_1$cat_start <=64500000,]
HSA_F1_64500000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=64500000& isolated_FCA_F1_HSA_1$cat_start <=66000000,]
HSA_F1_66000000_window <- isolated_FCA_F1_HSA_1[isolated_FCA_F1_HSA_1$cat_end >=66000000& isolated_FCA_F1_HSA_1$cat_start <=67500000,]

# identifying recombination rate category in human
c_6812419_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 6812419, end =8615288))
c_8624251_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 8624251, end =10475432))
c_20633516_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 20633516, end =22399346))
c_24319196_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 24319196, end =26042077))
c_37012140_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 37012140, end =38791526))
c_55654775_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 55654775, end =57241029))
c_233666586_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 233666586, end =235255866))
c_232142224_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 232142224, end =233616645))
c_227320229_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 227320229, end =227431877))
c_245753839_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 245753839, end =246852343))
c_243902202_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 243902202, end =245299165))
c_242201011_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 242201011, end =242745484))
c_167919967_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 167919967, end =169485800))
c_169517849_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 169517849, end =171282506))
c_171285174_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 171285174, end =172904380))
c_176336350_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 176336350, end =177803086))
c_213467014_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 213467014, end =215074747))
c_208236237_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 208236237, end =209870312))
c_197084208_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 197084208, end =198364619))
c_198731410_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 198731410, end =200275910))
c_194694571_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 194694571, end =196132575))
c_193009387_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 193009387, end =194598491))
c_163826175_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 163826175, end =165570945))
c_162019901_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 162019901, end =163820678))
c_160092274_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 160092274, end =162003619))
c_158329371_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 158329371, end =160087844))
c_155900297_AEK1_HSA <- GRanges(seqnames = 'HSA_chr1', ranges = IRanges(start = 155900297, end =158127602))

subsetByOverlaps(HSA_1_granges,c_6812419_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_8624251_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_20633516_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_24319196_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_37012140_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_55654775_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_233666586_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_232142224_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_227320229_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_245753839_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_243902202_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_242201011_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_167919967_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_169517849_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_171285174_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_176336350_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_213467014_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_208236237_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_197084208_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_198731410_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_194694571_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_193009387_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_163826175_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_162019901_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_160092274_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_158329371_AEK1_HSA)
subsetByOverlaps(HSA_1_granges,c_155900297_AEK1_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr C1
FCA_C1_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("C1",Cat))
isolated_FCA_C1_OAF_3 <- dplyr::filter(FCA_C1_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_C1_OAF_3 <- data.frame(isolated_FCA_C1_OAF_3)
colnames(isolated_FCA_C1_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_C1_4500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=4500000& isolated_FCA_C1_OAF_3$cat_start <=6000000,]
OAF_C1_6000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=6000000& isolated_FCA_C1_OAF_3$cat_start <=7500000,]
OAF_C1_15000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=15000000& isolated_FCA_C1_OAF_3$cat_start <=16500000,]
OAF_C1_18000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=18000000& isolated_FCA_C1_OAF_3$cat_start <=19500000,]
OAF_C1_28500000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=28500000& isolated_FCA_C1_OAF_3$cat_start <=30000000,]
OAF_C1_45000000_window <- isolated_FCA_C1_OAF_3[isolated_FCA_C1_OAF_3$cat_end >=45000000& isolated_FCA_C1_OAF_3$cat_start <=46500000,]

# cat chr D2
FCA_D2_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("D2",Cat))
isolated_FCA_D2_OAF_3 <- dplyr::filter(FCA_D2_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_D2_OAF_3 <- data.frame(isolated_FCA_D2_OAF_3)
colnames(isolated_FCA_D2_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_D2_13500000_window <- isolated_FCA_D2_OAF_3[isolated_FCA_D2_OAF_3$cat_end >=13500000& isolated_FCA_D2_OAF_3$cat_start <=15000000,]
OAF_D2_15000000_window <- isolated_FCA_D2_OAF_3[isolated_FCA_D2_OAF_3$cat_end >=15000000& isolated_FCA_D2_OAF_3$cat_start <=16500000,]

# cat chr F1
FCA_F1_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("F1",Cat))
isolated_FCA_F1_OAF_3 <- dplyr::filter(FCA_F1_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_F1_OAF_3 <- data.frame(isolated_FCA_F1_OAF_3)
colnames(isolated_FCA_F1_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_F1_3000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=3000000& isolated_FCA_F1_OAF_3$cat_start <=4500000,]
OAF_F1_4500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=4500000& isolated_FCA_F1_OAF_3$cat_start <=6000000,]
OAF_F1_6000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=6000000& isolated_FCA_F1_OAF_3$cat_start <=7500000,]
OAF_F1_10500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=10500000& isolated_FCA_F1_OAF_3$cat_start <=12000000,]
OAF_F1_12000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=12000000& isolated_FCA_F1_OAF_3$cat_start <=13500000,]
OAF_F1_13500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=13500000& isolated_FCA_F1_OAF_3$cat_start <=15000000,]
OAF_F1_18000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=18000000& isolated_FCA_F1_OAF_3$cat_start <=19500000,]
OAF_F1_28500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=28500000& isolated_FCA_F1_OAF_3$cat_start <=30000000,]
OAF_F1_33000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=33000000& isolated_FCA_F1_OAF_3$cat_start <=34500000,]
OAF_F1_36000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=36000000& isolated_FCA_F1_OAF_3$cat_start <=37500000,]
OAF_F1_37500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=37500000& isolated_FCA_F1_OAF_3$cat_start <=39000000,]
OAF_F1_45000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=45000000& isolated_FCA_F1_OAF_3$cat_start <=46500000,]
OAF_F1_46500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=46500000& isolated_FCA_F1_OAF_3$cat_start <=48000000,]
OAF_F1_60000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=60000000& isolated_FCA_F1_OAF_3$cat_start <=61500000,]
OAF_F1_61500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=61500000& isolated_FCA_F1_OAF_3$cat_start <=63000000,]
OAF_F1_63000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=63000000& isolated_FCA_F1_OAF_3$cat_start <=64500000,]
OAF_F1_64500000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=64500000& isolated_FCA_F1_OAF_3$cat_start <=66000000,]
OAF_F1_66000000_window <- isolated_FCA_F1_OAF_3[isolated_FCA_F1_OAF_3$cat_end >=66000000& isolated_FCA_F1_OAF_3$cat_start <=67500000,]

# identifying recombination rate category in aardvark
c_509182919_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 509182919, end =511478481))
c_511487169_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 511487169, end =513096880))
c_521417142_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 521417142, end =522842138))
c_524117636_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 524117636, end =525704247))
c_493299818_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 493299818, end =495938037))
c_469305515_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 469305515, end =471884822))
c_235073345_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 235073345, end =237387162))
c_230517297_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 230517297, end =233386905))
c_256156835_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 256156835, end =258449068))
c_253285390_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 253285390, end =256094703))
c_250571273_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 250571273, end =253173334))
c_346672556_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 346672556, end =349442743))
c_344234221_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 344234221, end =346672556))
c_342471702_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 342471702, end =344177314))
c_335156787_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 335156787, end =337582892))
c_280693105_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 280693105, end =283313135))
c_288892709_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 288892709, end =291722972))
c_302333223_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 302333223, end =304788080))
c_299759090_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 299759090, end =302316897))
c_305155238_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 305155238, end =307925917))
c_308355798_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 308355798, end =311222597))
c_352722450_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 352722450, end =355315202))
c_355512999_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 355512999, end =358056696))
c_358144662_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 358144662, end =360890879))
c_360898447_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 360898447, end =363250142))
c_363539991_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 363539991, end =364716185))

subsetByOverlaps(OAF_3_granges,c_509182919_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_511487169_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_521417142_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_524117636_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_493299818_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_469305515_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_235073345_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_230517297_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_256156835_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_253285390_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_250571273_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_346672556_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_344234221_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_342471702_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_335156787_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_280693105_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_288892709_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_302333223_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_299759090_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_305155238_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_308355798_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_352722450_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_355512999_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_358144662_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_360898447_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_363539991_AEK1_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr C1
FCA_C1_CHO_1 <- dplyr::filter(FCA_CHO_coords, grepl("C1",Cat))
isolated_FCA_C1_CHO_1 <- dplyr::filter(FCA_C1_CHO_1, grepl("chr1",Sloth))
isolated_FCA_C1_CHO_1 <- data.frame(isolated_FCA_C1_CHO_1)
colnames(isolated_FCA_C1_CHO_1) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C1_4500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=4500000& isolated_FCA_C1_CHO_1$cat_start <=6000000,]
CHO_C1_6000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=6000000& isolated_FCA_C1_CHO_1$cat_start <=7500000,]
CHO_C1_15000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=15000000& isolated_FCA_C1_CHO_1$cat_start <=16500000,]
CHO_C1_18000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=18000000& isolated_FCA_C1_CHO_1$cat_start <=19500000,]
CHO_C1_28500000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=28500000& isolated_FCA_C1_CHO_1$cat_start <=30000000,]
CHO_C1_45000000_window <- isolated_FCA_C1_CHO_1[isolated_FCA_C1_CHO_1$cat_end >=45000000& isolated_FCA_C1_CHO_1$cat_start <=46500000,]

# cat chr D2
FCA_D2_CHO_1 <- dplyr::filter(FCA_CHO_coords, grepl("D2",Cat))
isolated_FCA_D2_CHO_1 <- dplyr::filter(FCA_D2_CHO_1, grepl("chr1",Sloth))
isolated_FCA_D2_CHO_1 <- data.frame(isolated_FCA_D2_CHO_1)
colnames(isolated_FCA_D2_CHO_1) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_D2_13500000_window <- isolated_FCA_D2_CHO_1[isolated_FCA_D2_CHO_1$cat_end >=13500000& isolated_FCA_D2_CHO_1$cat_start <=15000000,]
CHO_D2_15000000_window <- isolated_FCA_D2_CHO_1[isolated_FCA_D2_CHO_1$cat_end >=15000000& isolated_FCA_D2_CHO_1$cat_start <=16500000,]

# cat chr F1
FCA_F1_CHO_1 <- dplyr::filter(FCA_CHO_coords, grepl("F1",Cat))
isolated_FCA_F1_CHO_1 <- dplyr::filter(FCA_F1_CHO_1, grepl("chr1",Sloth))
isolated_FCA_F1_CHO_1 <- data.frame(isolated_FCA_F1_CHO_1)
colnames(isolated_FCA_F1_CHO_1) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_F1_3000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=3000000& isolated_FCA_F1_CHO_1$cat_start <=4500000,]
CHO_F1_4500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=4500000& isolated_FCA_F1_CHO_1$cat_start <=6000000,]
CHO_F1_6000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=6000000& isolated_FCA_F1_CHO_1$cat_start <=7500000,]
CHO_F1_10500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=10500000& isolated_FCA_F1_CHO_1$cat_start <=12000000,]
CHO_F1_12000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=12000000& isolated_FCA_F1_CHO_1$cat_start <=13500000,]
CHO_F1_13500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=13500000& isolated_FCA_F1_CHO_1$cat_start <=15000000,]
CHO_F1_18000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=18000000& isolated_FCA_F1_CHO_1$cat_start <=19500000,]
CHO_F1_28500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=28500000& isolated_FCA_F1_CHO_1$cat_start <=30000000,]
CHO_F1_33000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=33000000& isolated_FCA_F1_CHO_1$cat_start <=34500000,]
CHO_F1_36000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=36000000& isolated_FCA_F1_CHO_1$cat_start <=37500000,]
CHO_F1_37500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=37500000& isolated_FCA_F1_CHO_1$cat_start <=39000000,]
CHO_F1_45000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=45000000& isolated_FCA_F1_CHO_1$cat_start <=46500000,]
CHO_F1_46500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=46500000& isolated_FCA_F1_CHO_1$cat_start <=48000000,]
CHO_F1_60000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=60000000& isolated_FCA_F1_CHO_1$cat_start <=61500000,]
CHO_F1_61500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=61500000& isolated_FCA_F1_CHO_1$cat_start <=63000000,]
CHO_F1_63000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=63000000& isolated_FCA_F1_CHO_1$cat_start <=64500000,]
CHO_F1_64500000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=64500000& isolated_FCA_F1_CHO_1$cat_start <=66000000,]
CHO_F1_66000000_window <- isolated_FCA_F1_CHO_1[isolated_FCA_F1_CHO_1$cat_end >=66000000& isolated_FCA_F1_CHO_1$cat_start <=67500000,]

# identifying recombination rate category in sloth
c_4133786_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 4133786, end =5792371))
c_5799841_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 5799841, end =6967376))
c_14026116_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 14026116, end =17082286))
c_19012925_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 19012925, end =20535173))
c_31418658_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 31418658, end =32819517))
c_51105089_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 51105089, end =53050887))
c_219801509_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 219801509, end =221601766))
c_221640879_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 221640879, end =223260454))
c_207366975_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 207366975, end =209121073))
c_209187062_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 209187062, end =210879718))
c_210894824_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 210894824, end =212607734))
c_143808791_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 143808791, end =145783665))
c_145783665_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 145783665, end =147552361))
c_147574057_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 147574057, end =148773501))
c_152668731_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 152668731, end =154317305))
c_192916127_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 192916127, end =194430637))
c_187299867_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 187299867, end =188965010))
c_176387064_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 176387064, end =178112446))
c_178134063_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 178134063, end =179769308))
c_173259585_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 173259585, end =175358944))
c_171410931_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 171410931, end =173106722))
c_139709215_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 139709215, end =141399988))
c_137779471_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 137779471, end =139686546))
c_136175771_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 136175771, end =137760332))
c_134226776_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 134226776, end =135975042))
c_131751677_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 131751677, end =133929075))

subsetByOverlaps(CHO_1_granges,c_4133786_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_5799841_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_14026116_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_19012925_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_31418658_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_51105089_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_219801509_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_221640879_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_207366975_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_209187062_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_210894824_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_143808791_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_145783665_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_147574057_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_152668731_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_192916127_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_187299867_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_176387064_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_178134063_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_173259585_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_171410931_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_139709215_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_137779471_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_136175771_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_134226776_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_131751677_AEK1_CHO)

###### Ancestral Chromosome 2 (human 4/8p) ############################################## 

# narrowing down to collinear chromosomes
HSA_4_8 <- rbind(HSA_chr4_ordered,HSA_chr8_ordered)

HSA_4_8_granges <- toGRanges(HSA_4_8,start=HSA_4_8$start,end=HSA_4_8$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_2_19 <- rbind(CHO_chr2_ordered,CHO_chr19_ordered)

CHO_2_19_granges <- toGRanges(CHO_2_19,start=CHO_2_19$start,end=CHO_2_19$end)

# gathering coordinates for low regions between cat and human

# cat chr B1
HSA_4_8_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl("chrB1",Cat))
isolated_HSA_4_8_FCA_B1 <- dplyr::filter(HSA_4_8_FCA_B1, grepl("4|8",Human))
isolated_HSA_4_8_FCA_B1 <- data.frame(isolated_HSA_4_8_FCA_B1)
colnames(isolated_HSA_4_8_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_B1_28500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=28500000& isolated_HSA_4_8_FCA_B1$cat_start <=30000000,]
HSA_B1_79500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=79500000& isolated_HSA_4_8_FCA_B1$cat_start <=81000000,]
HSA_B1_81000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=81000000& isolated_HSA_4_8_FCA_B1$cat_start <=82500000,]
HSA_B1_82500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=82500000& isolated_HSA_4_8_FCA_B1$cat_start <=84000000,]
HSA_B1_97500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=97500000& isolated_HSA_4_8_FCA_B1$cat_start <=99000000,]
HSA_B1_99000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=99000000& isolated_HSA_4_8_FCA_B1$cat_start <=100500000,]
HSA_B1_100500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=100500000& isolated_HSA_4_8_FCA_B1$cat_start <=102000000,]
HSA_B1_103500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=103500000& isolated_HSA_4_8_FCA_B1$cat_start <=105000000,]
HSA_B1_105000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=105000000& isolated_HSA_4_8_FCA_B1$cat_start <=106500000,]
HSA_B1_150000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=150000000& isolated_HSA_4_8_FCA_B1$cat_start <=151500000,]
HSA_B1_151500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=151500000& isolated_HSA_4_8_FCA_B1$cat_start <=153000000,]
HSA_B1_174000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=174000000& isolated_HSA_4_8_FCA_B1$cat_start <=175500000,]

# identifying recombination rate category in human
c_30785614_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 30785614, end =32241730))
c_146123020_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 146123020, end =147683992))
c_144352123_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 144352123, end =146109731))
c_142413832_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 142413832, end =144343719))
c_125447998_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 125447998, end =126959880))
c_123812021_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 123812021, end =125434508))
c_122170525_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 122170525, end =123791356))
c_118740351_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 118740351, end =120632544))
c_116398708_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 116398708, end =118732994))
c_66059123_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 66059123, end =67397504))
c_64216556_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 64216556, end =65874817))
c_35734272_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 35734272, end =37344563))

subsetByOverlaps(HSA_4_8_granges,c_30785614_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_146123020_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_144352123_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_142413832_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_125447998_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_123812021_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_122170525_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_118740351_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_116398708_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_66059123_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_64216556_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_35734272_AEK2_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr B1
FCA_B1_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("B1",Cat))
isolated_FCA_B1_OAF_1 <- dplyr::filter(FCA_B1_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_B1_OAF_1 <- data.frame(isolated_FCA_B1_OAF_1)
colnames(isolated_FCA_B1_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_b_28500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=28500000& isolated_FCA_B1_OAF_1$cat_start <=30000000,]
OAF_b_79500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=79500000& isolated_FCA_B1_OAF_1$cat_start <=81000000,]
OAF_b_81000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=81000000& isolated_FCA_B1_OAF_1$cat_start <=82500000,]
OAF_b_82500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=82500000& isolated_FCA_B1_OAF_1$cat_start <=84000000,]
OAF_b_97500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=97500000& isolated_FCA_B1_OAF_1$cat_start <=99000000,]
OAF_b_99000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=99000000& isolated_FCA_B1_OAF_1$cat_start <=100500000,]
OAF_b_100500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=100500000& isolated_FCA_B1_OAF_1$cat_start <=102000000,]
OAF_b_103500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=103500000& isolated_FCA_B1_OAF_1$cat_start <=105000000,]
OAF_b_105000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=105000000& isolated_FCA_B1_OAF_1$cat_start <=106500000,]
OAF_b_150000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=150000000& isolated_FCA_B1_OAF_1$cat_start <=151500000,]
OAF_b_151500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=151500000& isolated_FCA_B1_OAF_1$cat_start <=153000000,]
OAF_b_174000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=174000000& isolated_FCA_B1_OAF_1$cat_start <=175500000,]

# identifying recombination rate category in aardvark
c_456717973_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 456717973, end =458868064))
c_542237436_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 542237436, end =544783841))
c_544844649_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 544844649, end =547570767))
c_547649829_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 547649829, end =549890083))
c_577000670_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 577000670, end =580002226))
c_580024158_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 580024158, end =583384211))
c_583419243_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 583419243, end =585806130))
c_588849722_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 588849722, end =591579912))
c_591603173_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 591603173, end =594801270))
c_676201351_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 676201351, end =678737363))
c_678781437_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 678781437, end =681988000))
c_721983817_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 721983817, end =724620311))

subsetByOverlaps(OAF_1_granges,c_456717973_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_542237436_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_544844649_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_547649829_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_577000670_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_580024158_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_583419243_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_588849722_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_591603173_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_676201351_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_678781437_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_721983817_AEK2_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr B1
FCA_B1_CHO_2_19 <- dplyr::filter(FCA_CHO_coords, grepl("B1",Cat))
isolated_FCA_B1_CHO_2_19 <- dplyr::filter(FCA_B1_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_FCA_B1_CHO_2_19 <- data.frame(isolated_FCA_B1_CHO_2_19)
colnames(isolated_FCA_B1_CHO_2_19) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_b_28500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=28500000& isolated_FCA_B1_CHO_2_19$cat_start <=30000000,]
CHO_b_79500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=79500000& isolated_FCA_B1_CHO_2_19$cat_start <=81000000,]
CHO_b_81000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=81000000& isolated_FCA_B1_CHO_2_19$cat_start <=82500000,]
CHO_b_82500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=82500000& isolated_FCA_B1_CHO_2_19$cat_start <=84000000,]
CHO_b_97500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=97500000& isolated_FCA_B1_CHO_2_19$cat_start <=99000000,]
CHO_b_99000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=99000000& isolated_FCA_B1_CHO_2_19$cat_start <=100500000,]
CHO_b_100500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=100500000& isolated_FCA_B1_CHO_2_19$cat_start <=102000000,]
CHO_b_103500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=103500000& isolated_FCA_B1_CHO_2_19$cat_start <=105000000,]
CHO_b_105000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=105000000& isolated_FCA_B1_CHO_2_19$cat_start <=106500000,]
CHO_b_150000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=150000000& isolated_FCA_B1_CHO_2_19$cat_start <=151500000,]
CHO_b_151500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=151500000& isolated_FCA_B1_CHO_2_19$cat_start <=153000000,]
CHO_b_174000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=174000000& isolated_FCA_B1_CHO_2_19$cat_start <=175500000,]

# identifying recombination rate category in sloth
c_31227589_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 31227589, end =32857347))
c_87009889_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 87009889, end =88700861))
c_88725913_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 88725913, end =90389512))
c_90389512_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 90389512, end =91838686))
c_108534275_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 108534275, end =110222465))
c_110232657_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 110232657, end =112178615))
c_112192996_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 112192996, end =113924954))
c_115687271_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 115687271, end =117394245))
c_117415481_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 117415481, end =119749490))
c_175975190_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 175975190, end =177702745))
c_177791390_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 177791390, end =179829172))
c_206822517_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 206822517, end =208484707))

subsetByOverlaps(CHO_2_19_granges,c_31227589_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_87009889_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_88725913_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_90389512_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_108534275_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_110232657_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_112192996_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_115687271_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_117415481_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_175975190_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_177791390_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_206822517_AEK2_CHO)

# gathering coordinates for high regions between cat and human

# cat chr B1

HSA_4_8_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl("chrB1",Cat))
isolated_HSA_4_8_FCA_B1 <- dplyr::filter(HSA_4_8_FCA_B1, grepl("4|8",Human))
isolated_HSA_4_8_FCA_B1 <- data.frame(isolated_HSA_4_8_FCA_B1)
colnames(isolated_HSA_4_8_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_B1_19500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=19500000& isolated_HSA_4_8_FCA_B1$cat_start <=21000000,]
HSA_B1_21000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=21000000& isolated_HSA_4_8_FCA_B1$cat_start <=22500000,]
HSA_B1_24000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=24000000& isolated_HSA_4_8_FCA_B1$cat_start <=25500000,]
HSA_B1_31500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=31500000& isolated_HSA_4_8_FCA_B1$cat_start <=33000000,]
HSA_B1_34500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=34500000& isolated_HSA_4_8_FCA_B1$cat_start <=36000000,]
HSA_B1_55500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=55500000& isolated_HSA_4_8_FCA_B1$cat_start <=57000000,]
HSA_B1_57000000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=57000000& isolated_HSA_4_8_FCA_B1$cat_start <=58500000,]
HSA_B1_202500000_window <- isolated_HSA_4_8_FCA_B1[isolated_HSA_4_8_FCA_B1$cat_end >=202500000& isolated_HSA_4_8_FCA_B1$cat_start <=204000000,]

# identifying recombination rate category in human
c_188919310_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 188919310, end =189306824))
c_17674864_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 17674864, end =18062103))
c_16096494_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 16096494, end =17567512))
c_13193548_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 13193548, end =14607798))
c_25095353_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 25095353, end =26609695))
c_21990310_AEK2_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 21990310, end =23703187))
c_171338553_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 171338553, end =172853967))
c_169956020_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 169956020, end =171317053))
c_2231653_AEK2_HSA <- GRanges(seqnames = 'HSA_chr4', ranges = IRanges(start = 2231653, end =3784961))

subsetByOverlaps(HSA_4_8_granges,c_188919310_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_17674864_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_16096494_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_13193548_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_25095353_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_21990310_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_171338553_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_169956020_AEK2_HSA)
subsetByOverlaps(HSA_4_8_granges,c_2231653_AEK2_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr B1
FCA_B1_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("B1",Cat))
isolated_FCA_B1_OAF_1 <- dplyr::filter(FCA_B1_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_B1_OAF_1 <- data.frame(isolated_FCA_B1_OAF_1)
colnames(isolated_FCA_B1_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_b_19500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=19500000& isolated_FCA_B1_OAF_1$cat_start <=21000000,]
OAF_b_21000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=21000000& isolated_FCA_B1_OAF_1$cat_start <=22500000,]
OAF_b_24000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=24000000& isolated_FCA_B1_OAF_1$cat_start <=25500000,]
OAF_b_31500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=31500000& isolated_FCA_B1_OAF_1$cat_start <=33000000,]
OAF_b_34500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=34500000& isolated_FCA_B1_OAF_1$cat_start <=36000000,]
OAF_b_55500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=55500000& isolated_FCA_B1_OAF_1$cat_start <=57000000,]
OAF_b_57000000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=57000000& isolated_FCA_B1_OAF_1$cat_start <=58500000,]
OAF_b_202500000_window <- isolated_FCA_B1_OAF_1[isolated_FCA_B1_OAF_1$cat_end >=202500000& isolated_FCA_B1_OAF_1$cat_start <=204000000,]

# identifying recombination rate category in aardvark
c_472354791_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 472354791, end =474839918))
c_469693743_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 469693743, end =472280476))
c_464567354_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 464567354, end =467085380))
c_426875684_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 426875684, end =429429663))
c_432179937_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 432179937, end =434141013))
c_501093097_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 501093097, end =503713958))
c_504264239_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 504264239, end =505899428))
c_772938775_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 772938775, end =774598755))

subsetByOverlaps(OAF_1_granges,c_472354791_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_469693743_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_464567354_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_426875684_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_432179937_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_501093097_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_504264239_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_772938775_AEK2_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr B1
FCA_B1_CHO_2_19 <- dplyr::filter(FCA_CHO_coords, grepl("B1",Cat))
isolated_FCA_B1_CHO_2_19 <- dplyr::filter(FCA_B1_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_FCA_B1_CHO_2_19 <- data.frame(isolated_FCA_B1_CHO_2_19)
colnames(isolated_FCA_B1_CHO_2_19) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_b_19500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=19500000& isolated_FCA_B1_CHO_2_19$cat_start <=21000000,]
CHO_b_21000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=21000000& isolated_FCA_B1_CHO_2_19$cat_start <=22500000,]
CHO_b_24000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=24000000& isolated_FCA_B1_CHO_2_19$cat_start <=25500000,]
CHO_b_31500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=31500000& isolated_FCA_B1_CHO_2_19$cat_start <=33000000,]
CHO_b_34500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=34500000& isolated_FCA_B1_CHO_2_19$cat_start <=36000000,]
CHO_b_55500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=55500000& isolated_FCA_B1_CHO_2_19$cat_start <=57000000,]
CHO_b_57000000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=57000000& isolated_FCA_B1_CHO_2_19$cat_start <=58500000,]
CHO_b_202500000_window <- isolated_FCA_B1_CHO_2_19[isolated_FCA_B1_CHO_2_19$cat_end >=202500000& isolated_FCA_B1_CHO_2_19$cat_start <=204000000,]

# identifying recombination rate category in sloth
c_41430770_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 41430770, end =43040822))
c_39937203_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 39937203, end =41361779))
c_36364078_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 36364078, end =37913323))
c_28861900_AEK2_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 28861900, end =30213866))
c_25814905_AEK2_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 25814905, end =27364277))
c_59800474_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 59800474, end =61275365))
c_61321505_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 61321505, end =62671118))
c_242328678_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 242328678, end =244048465))

subsetByOverlaps(CHO_2_19_granges,c_41430770_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_39937203_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_36364078_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_28861900_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_25814905_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_59800474_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_61321505_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_242328678_AEK2_CHO)

###### Ancestral Chromosome 3 (human 3/21) ############################################## 

# narrowing down to collinear chromosomes

HSA_3_21 <- rbind(HSA_chr3_ordered,HSA_chr21_ordered)

HSA_3_21_granges <- toGRanges(HSA_3_21,start=HSA_3_21$start,end=HSA_3_21$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_6_granges <- toGRanges(CHO_chr6_ordered,start=CHO_chr6_ordered$start,end=CHO_chr6_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr A2
FCA_A2_HSA_3_21 <- dplyr::filter(HSA_FCA_coords, grepl("chrA2",Cat))
isolated_FCA_A2_HSA_3_21 <- dplyr::filter(FCA_A2_HSA_3_21, grepl("3|21",Human))
isolated_FCA_A2_HSA_3_21 <- data.frame(isolated_FCA_A2_HSA_3_21)
colnames(isolated_FCA_A2_HSA_3_21) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A2_18000000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=18000000& isolated_FCA_A2_HSA_3_21$cat_start <=19500000,]
HSA_A2_51000000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=51000000& isolated_FCA_A2_HSA_3_21$cat_start <=52500000,]

# cat chr C2
FCA_C2_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC2",Cat))
isolated_FCA_C2_HSA_1 <- dplyr::filter(FCA_C2_HSA_1, grepl("3|21",Human))
isolated_FCA_C2_HSA_1 <- data.frame(isolated_FCA_C2_HSA_1)
colnames(isolated_FCA_C2_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_C2_64500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=64500000& isolated_FCA_C2_HSA_1$cat_start <=66000000,]
HSA_C2_66000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=66000000& isolated_FCA_C2_HSA_1$cat_start <=67500000,]

# identifying recombination rate category in human
c_48764949_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 48764949, end =50546726))
c_9653503_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 9653503, end =11313455))
c_118445982_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 118445982, end =120181365))
c_120185178_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 120185178, end =121924093))

subsetByOverlaps(HSA_3_21_granges,c_48764949_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_9653503_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_118445982_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_120185178_AEK3_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A2
FCA_A2_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("A2",Cat))
isolated_FCA_A2_OAF_2 <- dplyr::filter(FCA_A2_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_A2_OAF_2 <- data.frame(isolated_FCA_A2_OAF_2)
colnames(isolated_FCA_A2_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A2_18000000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=18000000& isolated_FCA_A2_OAF_2$cat_start <=19500000,]
OAF_A2_51000000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=51000000& isolated_FCA_A2_OAF_2$cat_start <=52500000,]

# cat chr C2
FCA_C2_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("C2",Cat))
isolated_FCA_C2_OAF_2 <- dplyr::filter(FCA_C2_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_C2_OAF_2 <- data.frame(isolated_FCA_C2_OAF_2)
colnames(isolated_FCA_C2_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_C2_64500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=64500000& isolated_FCA_C2_OAF_2$cat_start <=66000000,]
OAF_C2_66000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=66000000& isolated_FCA_C2_OAF_2$cat_start <=67500000,]

# identifying recombination rate category in aardvark
c_134363241_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 134363241, end =135071878))
c_97207575_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 97207575, end =99141471))
c_288397343_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 288397343, end =291324808))
c_285919252_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 285919252, end =288392819))

subsetByOverlaps(OAF_2_granges,c_134363241_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_97207575_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_288397343_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_285919252_AEK3_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A2
FCA_A2_CHO_6 <- dplyr::filter(FCA_CHO_coords, grepl("A2",Cat))
isolated_FCA_A2_CHO_6 <- dplyr::filter(FCA_A2_CHO_6, grepl("chr6",Sloth))
isolated_FCA_A2_CHO_6 <- data.frame(isolated_FCA_A2_CHO_6)
colnames(isolated_FCA_A2_CHO_6) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A2_18000000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=18000000& isolated_FCA_A2_CHO_6$cat_start <=19500000,]
CHO_A2_51000000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=51000000& isolated_FCA_A2_CHO_6$cat_start <=52500000,]

# cat chr C2
FCA_C2_CHO_6 <- dplyr::filter(FCA_CHO_coords, grepl("C2",Cat))
isolated_FCA_C2_CHO_6 <- dplyr::filter(FCA_C2_CHO_6, grepl("chr6",Sloth))
isolated_FCA_C2_CHO_6 <- data.frame(isolated_FCA_C2_CHO_6)
colnames(isolated_FCA_C2_CHO_6) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C2_64500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=64500000& isolated_FCA_C2_CHO_6$cat_start <=66000000,]
CHO_C2_66000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=66000000& isolated_FCA_C2_CHO_6$cat_start <=67500000,]

# identifying recombination rate category in sloth
c_45412037_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 45412037, end =47095384))
c_8405083_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 8405083, end =9997911))
c_160468556_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 160468556, end =162369840))
c_158322000_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 158322000, end =160349144))

subsetByOverlaps(CHO_6_granges,c_45412037_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_8405083_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_160468556_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_158322000_AEK3_CHO)

# gathering coordinates for high regions between cat and human

# cat chr A2
FCA_A2_HSA_3_21 <- dplyr::filter(HSA_FCA_coords, grepl("chrA2",Cat))
isolated_FCA_A2_HSA_3_21 <- dplyr::filter(FCA_A2_HSA_3_21, grepl("3|21",Human))
isolated_FCA_A2_HSA_3_21 <- data.frame(isolated_FCA_A2_HSA_3_21)
colnames(isolated_FCA_A2_HSA_3_21) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A2_15000000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=15000000& isolated_FCA_A2_HSA_3_21$cat_start <=16500000,]
HSA_A2_31500000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=31500000& isolated_FCA_A2_HSA_3_21$cat_start <=33000000,]
HSA_A2_33000000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=33000000& isolated_FCA_A2_HSA_3_21$cat_start <=34500000,]
HSA_A2_34500000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=34500000& isolated_FCA_A2_HSA_3_21$cat_start <=36000000,]
HSA_A2_39000000_window <- isolated_FCA_A2_HSA_3_21[isolated_FCA_A2_HSA_3_21$cat_end >=39000000& isolated_FCA_A2_HSA_3_21$cat_start <=40500000,]

# cat chr C2
FCA_C2_HSA_1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC2",Cat))
isolated_FCA_C2_HSA_1 <- dplyr::filter(FCA_C2_HSA_1, grepl("3|21",Human))
isolated_FCA_C2_HSA_1 <- data.frame(isolated_FCA_C2_HSA_1)
colnames(isolated_FCA_C2_HSA_1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_C2_6000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=6000000& isolated_FCA_C2_HSA_1$cat_start <=7500000,]
HSA_C2_7500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=7500000& isolated_FCA_C2_HSA_1$cat_start <=9000000,]
HSA_C2_9000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=9000000& isolated_FCA_C2_HSA_1$cat_start <=10500000,]
HSA_C2_12000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=12000000& isolated_FCA_C2_HSA_1$cat_start <=13500000,]
HSA_C2_13500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=13500000& isolated_FCA_C2_HSA_1$cat_start <=15000000,]
HSA_C2_15000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=15000000& isolated_FCA_C2_HSA_1$cat_start <=16500000,]
HSA_C2_19500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=19500000& isolated_FCA_C2_HSA_1$cat_start <=21000000,]
HSA_C2_21000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=21000000& isolated_FCA_C2_HSA_1$cat_start <=22500000,]
HSA_C2_22500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=22500000& isolated_FCA_C2_HSA_1$cat_start <=24000000,]
HSA_C2_24000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=24000000& isolated_FCA_C2_HSA_1$cat_start <=25500000,]
HSA_C2_30000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=30000000& isolated_FCA_C2_HSA_1$cat_start <=31500000,]
HSA_C2_49500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=49500000& isolated_FCA_C2_HSA_1$cat_start <=51000000,]
HSA_C2_51000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=51000000& isolated_FCA_C2_HSA_1$cat_start <=52500000,]
HSA_C2_58500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=58500000& isolated_FCA_C2_HSA_1$cat_start <=60000000,]
HSA_C2_96000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=96000000& isolated_FCA_C2_HSA_1$cat_start <=97500000,]
HSA_C2_117000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=117000000& isolated_FCA_C2_HSA_1$cat_start <=118500000,]
HSA_C2_118500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=118500000& isolated_FCA_C2_HSA_1$cat_start <=120000000,]
HSA_C2_136500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=136500000& isolated_FCA_C2_HSA_1$cat_start <=138000000,]
HSA_C2_138000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=138000000& isolated_FCA_C2_HSA_1$cat_start <=139500000,]
HSA_C2_141000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=141000000& isolated_FCA_C2_HSA_1$cat_start <=142500000,]
HSA_C2_142500000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=142500000& isolated_FCA_C2_HSA_1$cat_start <=144000000,]
HSA_C2_144000000_window <- isolated_FCA_C2_HSA_1[isolated_FCA_C2_HSA_1$cat_end >=144000000& isolated_FCA_C2_HSA_1$cat_start <=145500000,]

# identifying recombination rate category in human
c_45091153_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 45091153, end =46500000))
c_63982064_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 63982064, end =65536014))
c_65553160_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 65553160, end =67184699))
c_67193103_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 67193103, end =68753204))
c_71857964_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 71857964, end =73512522))
c_38240337_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 38240337, end =39423555))
c_36562421_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 36562421, end =37878001))
c_34955523_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 34955523, end =36547690))
c_31593169_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 31593169, end =33276890))
c_30216133_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 30216133, end =31566426))
c_28483824_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 28483824, end =30089136))
c_23552763_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 23552763, end =25180015))
c_21801249_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 21801249, end =23473544))
c_20194934_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 20194934, end =21792916))
c_18424042_AEK3_HSA <- GRanges(seqnames = 'HSA_chr21', ranges = IRanges(start = 18424042, end =20136086))
c_76590190_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 76590190, end =78160351))
c_102102289_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 102102289, end =103645040))
c_103660856_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 103660856, end =105398854))
c_112034524_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 112034524, end =113673505))
c_168185168_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 168185168, end =169788774))
c_145188250_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 145188250, end =146769431))
c_143538047_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 143538047, end =145170501))
c_19908557_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 19908557, end =21648045))
c_21665388_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 21665388, end =23325597))
c_24825729_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 24825729, end =26418420))
c_26460906_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 26460906, end =28219393))
c_28234299_AEK3_HSA <- GRanges(seqnames = 'HSA_chr3', ranges = IRanges(start = 28234299, end =29862368))

subsetByOverlaps(HSA_3_21_granges,c_45091153_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_63982064_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_65553160_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_67193103_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_71857964_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_38240337_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_36562421_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_34955523_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_31593169_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_30216133_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_28483824_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_23552763_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_21801249_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_20194934_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_18424042_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_76590190_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_102102289_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_103660856_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_112034524_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_168185168_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_145188250_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_143538047_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_19908557_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_21665388_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_24825729_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_26460906_AEK3_HSA)
subsetByOverlaps(HSA_3_21_granges,c_28234299_AEK3_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr A2
FCA_A2_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("A2",Cat))
isolated_FCA_A2_OAF_2 <- dplyr::filter(FCA_A2_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_A2_OAF_2 <- data.frame(isolated_FCA_A2_OAF_2)
colnames(isolated_FCA_A2_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A2_15000000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=15000000& isolated_FCA_A2_OAF_2$cat_start <=16500000,]
OAF_A2_31500000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=31500000& isolated_FCA_A2_OAF_2$cat_start <=33000000,]
OAF_A2_33000000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=33000000& isolated_FCA_A2_OAF_2$cat_start <=34500000,]
OAF_A2_34500000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=34500000& isolated_FCA_A2_OAF_2$cat_start <=36000000,]
OAF_A2_39000000_window <- isolated_FCA_A2_OAF_2[isolated_FCA_A2_OAF_2$cat_end >=39000000& isolated_FCA_A2_OAF_2$cat_start <=40500000,]

# cat chr C2
FCA_C2_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("C2",Cat))
isolated_FCA_C2_OAF_2 <- dplyr::filter(FCA_C2_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_C2_OAF_2 <- data.frame(isolated_FCA_C2_OAF_2)
colnames(isolated_FCA_C2_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_C2_6000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=6000000& isolated_FCA_C2_OAF_2$cat_start <=7500000,]
OAF_C2_7500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=7500000& isolated_FCA_C2_OAF_2$cat_start <=9000000,]
OAF_C2_9000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=9000000& isolated_FCA_C2_OAF_2$cat_start <=10500000,]
OAF_C2_12000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=12000000& isolated_FCA_C2_OAF_2$cat_start <=13500000,]
OAF_C2_13500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=13500000& isolated_FCA_C2_OAF_2$cat_start <=15000000,]
OAF_C2_15000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=15000000& isolated_FCA_C2_OAF_2$cat_start <=16500000,]
OAF_C2_19500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=19500000& isolated_FCA_C2_OAF_2$cat_start <=21000000,]
OAF_C2_21000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=21000000& isolated_FCA_C2_OAF_2$cat_start <=22500000,]
OAF_C2_22500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=22500000& isolated_FCA_C2_OAF_2$cat_start <=24000000,]
OAF_C2_24000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=24000000& isolated_FCA_C2_OAF_2$cat_start <=25500000,]
OAF_C2_30000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=30000000& isolated_FCA_C2_OAF_2$cat_start <=31500000,]
OAF_C2_49500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=49500000& isolated_FCA_C2_OAF_2$cat_start <=51000000,]
OAF_C2_51000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=51000000& isolated_FCA_C2_OAF_2$cat_start <=52500000,]
OAF_C2_58500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=58500000& isolated_FCA_C2_OAF_2$cat_start <=60000000,]
OAF_C2_96000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=96000000& isolated_FCA_C2_OAF_2$cat_start <=97500000,]
OAF_C2_117000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=117000000& isolated_FCA_C2_OAF_2$cat_start <=118500000,]
OAF_C2_118500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=118500000& isolated_FCA_C2_OAF_2$cat_start <=120000000,]
OAF_C2_136500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=136500000& isolated_FCA_C2_OAF_2$cat_start <=138000000,]
OAF_C2_138000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=138000000& isolated_FCA_C2_OAF_2$cat_start <=139500000,]
OAF_C2_141000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=141000000& isolated_FCA_C2_OAF_2$cat_start <=142500000,]
OAF_C2_142500000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=142500000& isolated_FCA_C2_OAF_2$cat_start <=144000000,]
OAF_C2_144000000_window <- isolated_FCA_C2_OAF_2[isolated_FCA_C2_OAF_2$cat_end >=144000000& isolated_FCA_C2_OAF_2$cat_start <=145500000,]

# identifying recombination rate category in aardvark
c_137145675_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 137145675, end =138662254))
c_113050022_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 113050022, end =115547753))
c_110119140_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 110119140, end =112960880))
c_107739912_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 107739912, end =110020911))
c_100534414_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 100534414, end =103014573))
c_400046787_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 400046787, end =402425139))
c_397279841_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 397279841, end =399940252))
c_394654356_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 394654356, end =397235985))
c_389038363_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 389038363, end =391622114))
c_386047010_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 386047010, end =388846244))
c_383142738_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 383142738, end =385839947))
c_374295106_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 374295106, end =377464621))
c_370819966_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 370819966, end =373875891))
c_367617618_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 367617618, end =370777458))
c_364167651_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 364167651, end =367537424))
c_353471741_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 353471741, end =355935185))
c_315590085_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 315590085, end =318057762))
c_312056814_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 312056814, end =315208757))
c_298793566_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 298793566, end =301517619))
c_236312190_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 236312190, end =238541439))
c_201982090_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 201982090, end =204385539))
c_199147593_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 199147593, end =201952700))
c_171222807_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 171222807, end =173669526))
c_168848444_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 168848444, end =171166452))
c_164053666_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 164053666, end =166430341))
c_161477731_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 161477731, end =163911627))
c_158996963_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 158996963, end =161428887))

subsetByOverlaps(OAF_2_granges,c_137145675_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_113050022_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_110119140_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_107739912_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_100534414_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_400046787_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_397279841_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_394654356_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_389038363_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_386047010_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_383142738_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_374295106_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_370819966_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_367617618_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_364167651_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_353471741_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_315590085_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_312056814_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_298793566_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_236312190_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_201982090_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_199147593_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_171222807_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_168848444_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_164053666_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_161477731_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_158996963_AEK3_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr A2
FCA_A2_CHO_6 <- dplyr::filter(FCA_CHO_coords, grepl("A2",Cat))
isolated_FCA_A2_CHO_6 <- dplyr::filter(FCA_A2_CHO_6, grepl("chr6",Sloth))
isolated_FCA_A2_CHO_6 <- data.frame(isolated_FCA_A2_CHO_6)
colnames(isolated_FCA_A2_CHO_6) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A2_15000000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=15000000& isolated_FCA_A2_CHO_6$cat_start <=16500000,]
CHO_A2_31500000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=31500000& isolated_FCA_A2_CHO_6$cat_start <=33000000,]
CHO_A2_33000000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=33000000& isolated_FCA_A2_CHO_6$cat_start <=34500000,]
CHO_A2_34500000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=34500000& isolated_FCA_A2_CHO_6$cat_start <=36000000,]
CHO_A2_39000000_window <- isolated_FCA_A2_CHO_6[isolated_FCA_A2_CHO_6$cat_end >=39000000& isolated_FCA_A2_CHO_6$cat_start <=40500000,]

# cat chr C2
FCA_C2_CHO_6 <- dplyr::filter(FCA_CHO_coords, grepl("C2",Cat))
isolated_FCA_C2_CHO_6 <- dplyr::filter(FCA_C2_CHO_6, grepl("chr6",Sloth))
isolated_FCA_C2_CHO_6 <- data.frame(isolated_FCA_C2_CHO_6)
colnames(isolated_FCA_C2_CHO_6) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C2_6000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=6000000& isolated_FCA_C2_CHO_6$cat_start <=7500000,]
CHO_C2_7500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=7500000& isolated_FCA_C2_CHO_6$cat_start <=9000000,]
CHO_C2_9000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=9000000& isolated_FCA_C2_CHO_6$cat_start <=10500000,]
CHO_C2_12000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=12000000& isolated_FCA_C2_CHO_6$cat_start <=13500000,]
CHO_C2_13500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=13500000& isolated_FCA_C2_CHO_6$cat_start <=15000000,]
CHO_C2_15000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=15000000& isolated_FCA_C2_CHO_6$cat_start <=16500000,]
CHO_C2_19500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=19500000& isolated_FCA_C2_CHO_6$cat_start <=21000000,]
CHO_C2_21000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=21000000& isolated_FCA_C2_CHO_6$cat_start <=22500000,]
CHO_C2_22500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=22500000& isolated_FCA_C2_CHO_6$cat_start <=24000000,]
CHO_C2_24000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=24000000& isolated_FCA_C2_CHO_6$cat_start <=25500000,]
CHO_C2_30000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=30000000& isolated_FCA_C2_CHO_6$cat_start <=31500000,]
CHO_C2_49500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=49500000& isolated_FCA_C2_CHO_6$cat_start <=51000000,]
CHO_C2_51000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=51000000& isolated_FCA_C2_CHO_6$cat_start <=52500000,]
CHO_C2_58500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=58500000& isolated_FCA_C2_CHO_6$cat_start <=60000000,]
CHO_C2_96000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=96000000& isolated_FCA_C2_CHO_6$cat_start <=97500000,]
CHO_C2_117000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=117000000& isolated_FCA_C2_CHO_6$cat_start <=118500000,]
CHO_C2_118500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=118500000& isolated_FCA_C2_CHO_6$cat_start <=120000000,]
CHO_C2_136500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=136500000& isolated_FCA_C2_CHO_6$cat_start <=138000000,]
CHO_C2_138000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=138000000& isolated_FCA_C2_CHO_6$cat_start <=139500000,]
CHO_C2_141000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=141000000& isolated_FCA_C2_CHO_6$cat_start <=142500000,]
CHO_C2_142500000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=142500000& isolated_FCA_C2_CHO_6$cat_start <=144000000,]
CHO_C2_144000000_window <- isolated_FCA_C2_CHO_6[isolated_FCA_C2_CHO_6$cat_end >=144000000& isolated_FCA_C2_CHO_6$cat_start <=145500000,]

# identifying recombination rate category in sloth
c_49500000_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 49500000, end =50837333))
c_29791228_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 29791228, end =31397843))
c_28046222_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 28046222, end =29746682))
c_26342439_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 26342439, end =28027903))
c_21478749_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 21478749, end =23114815))
c_235399296_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 235399296, end =236819061))
c_233572890_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 233572890, end =234990409))
c_231847068_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 231847068, end =233560904))
c_227919022_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 227919022, end =230109899))
c_226084390_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 226084390, end =228450506))
c_224152542_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 224152542, end =225991216))
c_218254083_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 218254083, end =220379592))
c_215927897_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 215927897, end =217985628))
c_214227484_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 214227484, end =215914270))
c_212039094_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 212039094, end =214153484))
c_204932645_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 204932645, end =206640388))
c_178514944_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 178514944, end =180132213))
c_176528847_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 176528847, end =178481308))
c_167541807_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 167541807, end =169379679))
c_121604374_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 121604374, end =123362047))
c_96975285_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 96975285, end =98596897))
c_95252435_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 95252435, end =96969570))
c_74459016_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 74459016, end =75935379))
c_72935874_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 72935874, end =74422211))
c_69378248_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 69378248, end =70975404))
c_67603061_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 67603061, end =69378248))
c_65910294_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 65910294, end =67586069))

subsetByOverlaps(CHO_6_granges,c_49500000_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_29791228_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_28046222_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_26342439_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_21478749_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_235399296_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_233572890_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_231847068_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_227919022_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_226084390_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_224152542_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_218254083_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_215927897_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_214227484_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_212039094_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_204932645_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_178514944_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_176528847_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_167541807_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_121604374_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_96975285_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_95252435_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_74459016_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_72935874_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_69378248_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_67603061_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_65910294_AEK3_CHO)

###### Ancestral Chromosome 4 (human 5) ############################################## 

# narrowing down to collinear chromosomes
HSA_5_granges <- toGRanges(HSA_chr5_ordered,start=HSA_chr5_ordered$start,end=HSA_chr5_ordered$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_3_granges <- toGRanges(CHO_chr3_ordered,start=CHO_chr3_ordered$start,end=CHO_chr3_ordered$end)
CHO_20_granges <- toGRanges(CHO_chr20_ordered,start=CHO_chr20_ordered$start,end=CHO_chr20_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr A1
HSA_5_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl("chrA1",Cat))
isolated_HSA_5_FCA_A1 <- dplyr::filter(HSA_5_FCA_A1, grepl(5,Human))
isolated_HSA_5_FCA_A1 <- data.frame(isolated_HSA_5_FCA_A1)
colnames(isolated_HSA_5_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A1_93000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=93000000& isolated_HSA_5_FCA_A1$cat_start <=94500000,]
HSA_A1_99000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=99000000& isolated_HSA_5_FCA_A1$cat_start <=100500000,]
HSA_A1_108000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=108000000& isolated_HSA_5_FCA_A1$cat_start <=109500000,]
HSA_A1_109500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=109500000& isolated_HSA_5_FCA_A1$cat_start <=111000000,]
HSA_A1_117000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=117000000& isolated_HSA_5_FCA_A1$cat_start <=118500000,]
HSA_A1_124500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=124500000& isolated_HSA_5_FCA_A1$cat_start <=126000000,]
HSA_A1_148500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=148500000& isolated_HSA_5_FCA_A1$cat_start <=150000000,]
HSA_A1_150000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=150000000& isolated_HSA_5_FCA_A1$cat_start <=151500000,]
HSA_A1_151500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=151500000& isolated_HSA_5_FCA_A1$cat_start <=153000000,]
HSA_A1_156000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=156000000& isolated_HSA_5_FCA_A1$cat_start <=157500000,]
HSA_A1_159000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=159000000& isolated_HSA_5_FCA_A1$cat_start <=160500000,]
HSA_A1_193500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=193500000& isolated_HSA_5_FCA_A1$cat_start <=195000000,]
HSA_A1_210000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=210000000& isolated_HSA_5_FCA_A1$cat_start <=211500000,]

# identifying recombination rate category in human
c_114404271_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 114404271, end =115984799))
c_121020532_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 121020532, end =122459756))
c_131148902_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 131148902, end =132767948))
c_132770846_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 132770846, end =134371770))
c_141318973_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 141318973, end =142877337))
c_56406276_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 56406276, end =58025579))
c_85714597_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 85714597, end =87469270))
c_87536951_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 87536951, end =89210181))
c_89231965_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 89231965, end =90941632))
c_94202866_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 94202866, end =95889547))
c_97629182_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 97629182, end =100366311))
c_151851350_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 151851350, end =153530890))
c_34804112_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 34804112, end =36496886))

subsetByOverlaps(HSA_5_granges,c_114404271_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_121020532_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_131148902_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_132770846_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_141318973_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_56406276_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_85714597_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_87536951_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_89231965_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_94202866_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_97629182_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_151851350_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_34804112_AEK4_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A1
FCA_A1_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("A1",Cat))
isolated_FCA_A1_OAF_2 <- dplyr::filter(FCA_A1_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_A1_OAF_2 <- data.frame(isolated_FCA_A1_OAF_2)
colnames(isolated_FCA_A1_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A1_93000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=93000000& isolated_FCA_A1_OAF_2$cat_start <=94500000,]
OAF_A1_99000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=99000000& isolated_FCA_A1_OAF_2$cat_start <=100500000,]
OAF_A1_108000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=108000000& isolated_FCA_A1_OAF_2$cat_start <=109500000,]
OAF_A1_109500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=109500000& isolated_FCA_A1_OAF_2$cat_start <=111000000,]
OAF_A1_117000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=117000000& isolated_FCA_A1_OAF_2$cat_start <=118500000,]
OAF_A1_124500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=124500000& isolated_FCA_A1_OAF_2$cat_start <=126000000,]
OAF_A1_148500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=148500000& isolated_FCA_A1_OAF_2$cat_start <=150000000,]
OAF_A1_150000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=150000000& isolated_FCA_A1_OAF_2$cat_start <=151500000,]
OAF_A1_151500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=151500000& isolated_FCA_A1_OAF_2$cat_start <=153000000,]
OAF_A1_156000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=156000000& isolated_FCA_A1_OAF_2$cat_start <=157500000,]
OAF_A1_159000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=159000000& isolated_FCA_A1_OAF_2$cat_start <=160500000,]
OAF_A1_193500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=193500000& isolated_FCA_A1_OAF_2$cat_start <=195000000,]
OAF_A1_210000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=210000000& isolated_FCA_A1_OAF_2$cat_start <=211500000,]

# identifying recombination rate category in aardvark
c_533475648_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 533475648, end =536010159))
c_521266819_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 521266819, end =523899842))
c_504432582_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 504432582, end =507062547))
c_501954297_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 501954297, end =504428074))
c_489277599_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 489277599, end =491489571))
c_629162876_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 629162876, end =631998402))
c_582007883_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 582007883, end =584809907))
c_579019568_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 579019568, end =581829019))
c_576156924_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 576156924, end =578988158))
c_568056107_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 568056107, end =570659088))
c_561852102_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 561852102, end =564842079))
c_471494031_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 471494031, end =474356253))
c_657001896_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 657001896, end =659878403))

subsetByOverlaps(OAF_2_granges,c_533475648_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_521266819_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_504432582_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_501954297_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_489277599_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_629162876_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_582007883_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_579019568_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_576156924_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_568056107_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_561852102_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_471494031_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_657001896_AEK4_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A1
FCA_A1_CHO_20_3 <- dplyr::filter(FCA_CHO_coords, grepl("A1",Cat))
isolated_FCA_A1_CHO_20_3 <- dplyr::filter(FCA_A1_CHO_20_3, grepl("chr20|chr3",Sloth))
isolated_FCA_A1_CHO_20_3 <- data.frame(isolated_FCA_A1_CHO_20_3)
colnames(isolated_FCA_A1_CHO_20_3) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A1_93000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=93000000& isolated_FCA_A1_CHO_20_3$cat_start <=94500000,]
CHO_A1_99000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=99000000& isolated_FCA_A1_CHO_20_3$cat_start <=100500000,]
CHO_A1_108000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=108000000& isolated_FCA_A1_CHO_20_3$cat_start <=109500000,]
CHO_A1_109500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=109500000& isolated_FCA_A1_CHO_20_3$cat_start <=111000000,]
CHO_A1_117000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=117000000& isolated_FCA_A1_CHO_20_3$cat_start <=118500000,]
CHO_A1_124500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=124500000& isolated_FCA_A1_CHO_20_3$cat_start <=126000000,]
CHO_A1_148500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=148500000& isolated_FCA_A1_CHO_20_3$cat_start <=150000000,]
CHO_A1_150000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=150000000& isolated_FCA_A1_CHO_20_3$cat_start <=151500000,]
CHO_A1_151500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=151500000& isolated_FCA_A1_CHO_20_3$cat_start <=153000000,]
CHO_A1_156000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=156000000& isolated_FCA_A1_CHO_20_3$cat_start <=157500000,]
CHO_A1_159000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=159000000& isolated_FCA_A1_CHO_20_3$cat_start <=160500000,]
CHO_A1_193500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=193500000& isolated_FCA_A1_CHO_20_3$cat_start <=195000000,]
CHO_A1_210000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=210000000& isolated_FCA_A1_CHO_20_3$cat_start <=211500000,]

# identifying recombination rate category in sloth
c_75414671_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 75414671, end =77156699))
c_68122818_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 68122818, end =69821716))
c_57280148_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 57280148, end =59355477))
c_55406830_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 55406830, end =57272222))
c_46532022_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 46532022, end =47947690))
c_138222256_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 138222256, end =139889148))
c_106418667_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 106418667, end =108360014))
c_104570602_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 104570602, end =106383507))
c_102894427_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 102894427, end =104555656))
c_97500424_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 97500424, end =99237229))
c_93808490_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 93808490, end =95641296))
c_22968696_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 22968696, end =23302415))
c_36945860_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 36945860, end =36952840))
c_157166031_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 157166031, end =159152379))

subsetByOverlaps(CHO_3_granges,c_75414671_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_68122818_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_57280148_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_55406830_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_46532022_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_138222256_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_106418667_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_104570602_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_102894427_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_97500424_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_93808490_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_22968696_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_36945860_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_157166031_AEK4_CHO)

# gathering coordinates for high regions between cat and human

# cat chr A1
HSA_5_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl("chrA1",Cat))
isolated_HSA_5_FCA_A1 <- dplyr::filter(HSA_5_FCA_A1, grepl(5,Human))
isolated_HSA_5_FCA_A1 <- data.frame(isolated_HSA_5_FCA_A1)
colnames(isolated_HSA_5_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

high_HSA_A1_103500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=103500000& isolated_HSA_5_FCA_A1$cat_start <=105000000,]
high_HSA_A1_228000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=228000000& isolated_HSA_5_FCA_A1$cat_start <=229500000,]
high_HSA_A1_229500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$cat_end >=229500000& isolated_HSA_5_FCA_A1$cat_start <=231000000,]

# identifying recombination rate category in human
c_124865619_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 124865619, end =126000000))
c_12199622_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 12199622, end =13923647))
c_10600502_AEK4_HSA <- GRanges(seqnames = 'HSA_chr5', ranges = IRanges(start = 10600502, end =12142013))

subsetByOverlaps(HSA_5_granges,c_124865619_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_12199622_AEK4_HSA)
subsetByOverlaps(HSA_5_granges,c_10600502_AEK4_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr A1
FCA_A1_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("A1",Cat))
isolated_FCA_A1_OAF_2 <- dplyr::filter(FCA_A1_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_A1_OAF_2 <- data.frame(isolated_FCA_A1_OAF_2)
colnames(isolated_FCA_A1_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

high_OAF_A1_103500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=103500000& isolated_FCA_A1_OAF_2$cat_start <=105000000,]
high_OAF_A1_228000000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=228000000& isolated_FCA_A1_OAF_2$cat_start <=229500000,]
high_OAF_A1_229500000_window <- isolated_FCA_A1_OAF_2[isolated_FCA_A1_OAF_2$cat_end >=229500000& isolated_FCA_A1_OAF_2$cat_start <=231000000,]

# identifying recombination rate category in aardvark
c_512600000_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 512600000, end =515401589))
c_691507552_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 691507552, end =693740993))
c_694045983_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 694045983, end =696102429))

subsetByOverlaps(OAF_2_granges,c_512600000_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_691507552_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_694045983_AEK4_OAF)

# gathering coordinates for high regions between cat and sloth
FCA_A1_CHO_20_3 <- dplyr::filter(FCA_CHO_coords, grepl("A1",Cat))
isolated_FCA_A1_CHO_20_3 <- dplyr::filter(FCA_A1_CHO_20_3, grepl("chr20|chr3",Sloth))
isolated_FCA_A1_CHO_20_3 <- data.frame(isolated_FCA_A1_CHO_20_3)
colnames(isolated_FCA_A1_CHO_20_3) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

high_CHO_A1_103500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=103500000& isolated_FCA_A1_CHO_20_3$cat_start <=105000000,]
high_CHO_A1_228000000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=228000000& isolated_FCA_A1_CHO_20_3$cat_start <=229500000,]
high_CHO_A1_229500000_window <- isolated_FCA_A1_CHO_20_3[isolated_FCA_A1_CHO_20_3$cat_end >=229500000& isolated_FCA_A1_CHO_20_3$cat_start <=231000000,]

# identifying recombination rate category in sloth
c_62760000_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 62760000, end =64442834))
c_181465838_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 181465838, end =183474505))
c_183557406_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 183557406, end =185202397))

subsetByOverlaps(CHO_3_granges,c_62760000_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_181465838_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_183557406_AEK4_CHO)

###### Ancestral Chromosome 5 (human 14/15) ############################################## 

# narrowing down to collinear chromosomes
HSA_14_15 <- rbind(HSA_chr14_ordered,HSA_chr15_ordered)

HSA_14_15_granges <- toGRanges(HSA_14_15,start=HSA_14_15$start,end=HSA_14_15$end)

OAF_5_granges <- toGRanges(OAF_chr5_ordered,start=OAF_chr5_ordered$start,end=OAF_chr5_ordered$end)

CHO_4_granges <- toGRanges(CHO_chr4_ordered,start=CHO_chr4_ordered$start,end=CHO_chr4_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr B3
HSA_14_15_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl("chrB3",Cat))
isolated_HSA_14_15_FCA_B3 <- dplyr::filter(HSA_14_15_FCA_B3, grepl("14|15",Human))
isolated_HSA_14_15_FCA_B3 <- data.frame(isolated_HSA_14_15_FCA_B3)
colnames(isolated_HSA_14_15_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A1_24000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=24000000& isolated_HSA_14_15_FCA_B3$cat_start <=25500000,]
HSA_A1_25500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=25500000& isolated_HSA_14_15_FCA_B3$cat_start <=27000000,]
HSA_A1_31500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=31500000& isolated_HSA_14_15_FCA_B3$cat_start <=33000000,]
HSA_A1_99000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=99000000& isolated_HSA_14_15_FCA_B3$cat_start <=100500000,]
HSA_A1_114000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=114000000& isolated_HSA_14_15_FCA_B3$cat_start <=115500000,]
HSA_A1_126000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=126000000& isolated_HSA_14_15_FCA_B3$cat_start <=127500000,]

# identifying recombination rate category in human
c_25118907_AEK5_HSA <- GRanges(seqnames = 'HSA_chr15', ranges = IRanges(start = 25118907, end =26235962))
c_26257381_AEK5_HSA <- GRanges(seqnames = 'HSA_chr15', ranges = IRanges(start = 26257381, end =27534508))
c_72939258_AEK5_HSA <- GRanges(seqnames = 'HSA_chr15', ranges = IRanges(start = 72939258, end =74635699))
c_51567694_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 51567694, end =53052219))
c_68349664_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 68349664, end =70023551))
c_81831349_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 81831349, end =83472793))

subsetByOverlaps(HSA_14_15_granges,c_25118907_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_26257381_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_72939258_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_51567694_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_68349664_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_81831349_AEK5_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr B3
FCA_B3_OAF_5 <- dplyr::filter(FCA_OAF_coords, grepl("B3",Cat))
isolated_FCA_B3_OAF_5 <- dplyr::filter(FCA_B3_OAF_5, grepl("chr5",Aardvark))
isolated_FCA_B3_OAF_5 <- data.frame(isolated_FCA_B3_OAF_5)
colnames(isolated_FCA_B3_OAF_5) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_B3_24000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=24000000& isolated_FCA_B3_OAF_5$cat_start <=25500000,]
OAF_B3_25500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=25500000& isolated_FCA_B3_OAF_5$cat_start <=27000000,]
OAF_B3_31500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=31500000& isolated_FCA_B3_OAF_5$cat_start <=33000000,]
OAF_B3_99000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=99000000& isolated_FCA_B3_OAF_5$cat_start <=100500000,]
OAF_B3_114000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=114000000& isolated_FCA_B3_OAF_5$cat_start <=115500000,]
OAF_B3_126000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=126000000& isolated_FCA_B3_OAF_5$cat_start <=127500000,]

# identifying recombination rate category in aardvark
c_148487057_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 148487057, end =149951782))
c_152242675_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 152242675, end =154580475))
c_197771335_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 197771335, end =198928034))
c_286082360_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 286082360, end =288150683))
c_306744867_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 306744867, end =309153860))
c_322633731_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 322633731, end =324962315))

subsetByOverlaps(OAF_5_granges,c_148487057_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_152242675_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_197771335_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_286082360_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_306744867_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_322633731_AEK5_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr B3
FCA_B3_CHO_4 <- dplyr::filter(FCA_CHO_coords, grepl("B3",Cat))
isolated_FCA_B3_CHO_4 <- dplyr::filter(FCA_B3_CHO_4, grepl("chr4",Sloth))
isolated_FCA_B3_CHO_4 <- data.frame(isolated_FCA_B3_CHO_4)
colnames(isolated_FCA_B3_CHO_4) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_B3_24000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=24000000& isolated_FCA_B3_CHO_4$cat_start <=25500000,]
CHO_B3_25500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=25500000& isolated_FCA_B3_CHO_4$cat_start <=27000000,]
CHO_B3_31500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=31500000& isolated_FCA_B3_CHO_4$cat_start <=33000000,]
CHO_B3_99000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=99000000& isolated_FCA_B3_CHO_4$cat_start <=100500000,]
CHO_B3_114000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=114000000& isolated_FCA_B3_CHO_4$cat_start <=115500000,]
CHO_B3_126000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=126000000& isolated_FCA_B3_CHO_4$cat_start <=127500000,]

# identifying recombination rate category in sloth
c_3996031_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 3996031, end =5592376))
c_2250473_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 2250473, end =3941415))
c_36988510_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 36988510, end =38767287))
c_119922750_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 119922750, end =121597392))
c_138500031_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 138500031, end =140217921))
c_158447479_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 158447479, end =158451762))
c_152182232_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 152182232, end =154008042))

subsetByOverlaps(CHO_4_granges,c_3996031_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_2250473_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_36988510_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_119922750_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_138500031_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_158447479_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_152182232_AEK5_CHO)

# gathering coordinates for high regions between cat and human

# cat chr B3
HSA_14_15_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl("chrB3",Cat))
isolated_HSA_14_15_FCA_B3 <- dplyr::filter(HSA_14_15_FCA_B3, grepl("14|15",Human))
isolated_HSA_14_15_FCA_B3 <- data.frame(isolated_HSA_14_15_FCA_B3)
colnames(isolated_HSA_14_15_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

high_HSA_A1_13500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=13500000& isolated_HSA_14_15_FCA_B3$cat_start <=15000000,]
high_HSA_A1_73500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=73500000& isolated_HSA_14_15_FCA_B3$cat_start <=75000000,]
high_HSA_A1_76500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=76500000& isolated_HSA_14_15_FCA_B3$cat_start <=78000000,]
high_HSA_A1_78000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=78000000& isolated_HSA_14_15_FCA_B3$cat_start <=79500000,]
high_HSA_A1_102000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=102000000& isolated_HSA_14_15_FCA_B3$cat_start <=103500000,]
high_HSA_A1_109500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=109500000& isolated_HSA_14_15_FCA_B3$cat_start <=111000000,]
high_HSA_A1_133500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=133500000& isolated_HSA_14_15_FCA_B3$cat_start <=135000000,]
high_HSA_A1_135000000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=135000000& isolated_HSA_14_15_FCA_B3$cat_start <=136500000,]
high_HSA_A1_139500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=139500000& isolated_HSA_14_15_FCA_B3$cat_start <=141000000,]
high_HSA_A1_142500000_window <- isolated_HSA_14_15_FCA_B3[isolated_HSA_14_15_FCA_B3$cat_end >=142500000& isolated_HSA_14_15_FCA_B3$cat_start <=144000000,]

# identifying recombination rate category in human
c_94776750_AEK5_HSA <- GRanges(seqnames = 'HSA_chr15', ranges = IRanges(start = 94776750, end =96327956))
c_22952320_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 22952320, end =24887952))
c_26524945_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 26524945, end =28070499))
c_28101894_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 28101894, end =29725718))
c_54809552_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 54809552, end =56427745))
c_63262341_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 63262341, end =64935024))
c_90292676_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 90292676, end =92025508))
c_92039465_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 92039465, end =92849431))
c_97174332_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 97174332, end =98761202))
c_100500779_AEK5_HSA <- GRanges(seqnames = 'HSA_chr14', ranges = IRanges(start = 100500779, end =102232744))

subsetByOverlaps(HSA_14_15_granges,c_94776750_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_22952320_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_26524945_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_28101894_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_54809552_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_63262341_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_90292676_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_92039465_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_97174332_AEK5_HSA)
subsetByOverlaps(HSA_14_15_granges,c_100500779_AEK5_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr B3
FCA_B3_OAF_5 <- dplyr::filter(FCA_OAF_coords, grepl("B3",Cat))
isolated_FCA_B3_OAF_5 <- dplyr::filter(FCA_B3_OAF_5, grepl("chr5",Aardvark))
isolated_FCA_B3_OAF_5 <- data.frame(isolated_FCA_B3_OAF_5)
colnames(isolated_FCA_B3_OAF_5) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_B3_13500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=13500000& isolated_FCA_B3_OAF_5$cat_start <=15000000,]
OAF_high_B3_73500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=73500000& isolated_FCA_B3_OAF_5$cat_start <=75000000,]
OAF_high_B3_76500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=76500000& isolated_FCA_B3_OAF_5$cat_start <=78000000,]
OAF_high_B3_78000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=78000000& isolated_FCA_B3_OAF_5$cat_start <=79500000,]
OAF_high_B3_102000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=102000000& isolated_FCA_B3_OAF_5$cat_start <=103500000,]
OAF_high_B3_109500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=109500000& isolated_FCA_B3_OAF_5$cat_start <=111000000,]
OAF_high_B3_133500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=133500000& isolated_FCA_B3_OAF_5$cat_start <=135000000,]
OAF_high_B3_135000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=135000000& isolated_FCA_B3_OAF_5$cat_start <=136500000,]
OAF_high_B3_139500000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=139500000& isolated_FCA_B3_OAF_5$cat_start <=141000000,]
OAF_high_B3_144000000_window <- isolated_FCA_B3_OAF_5[isolated_FCA_B3_OAF_5$cat_end >=144000000& isolated_FCA_B3_OAF_5$cat_start <=145500000,]

# identifying recombination rate category in aardvark
c_171286364_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 171286364, end =174344371))
c_250752075_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 250752075, end =252168445))
c_254396339_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 254396339, end =256620261))
c_256682866_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 256682866, end =259001022))
c_290342191_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 290342191, end =292473148))
c_300923501_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 300923501, end =302858375))
c_333893076_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 333893076, end =335666667))
c_335682553_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 335682553, end =337207294))
c_344505374_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 344505374, end =346685994))
c_340754392_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 340754392, end =342457306))

subsetByOverlaps(OAF_5_granges,c_171286364_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_250752075_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_254396339_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_256682866_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_290342191_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_300923501_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_333893076_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_335682553_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_344505374_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_340754392_AEK5_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr B3
FCA_B3_CHO_4 <- dplyr::filter(FCA_CHO_coords, grepl("B3",Cat))
isolated_FCA_B3_CHO_4 <- dplyr::filter(FCA_B3_CHO_4, grepl("chr4",Sloth))
isolated_FCA_B3_CHO_4 <- data.frame(isolated_FCA_B3_CHO_4)
colnames(isolated_FCA_B3_CHO_4) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_B3_13500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=13500000& isolated_FCA_B3_CHO_4$cat_start <=15000000,]
CHO_high_B3_73500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=73500000& isolated_FCA_B3_CHO_4$cat_start <=75000000,]
CHO_high_B3_76500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=76500000& isolated_FCA_B3_CHO_4$cat_start <=78000000,]
CHO_high_B3_78000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=78000000& isolated_FCA_B3_CHO_4$cat_start <=79500000,]
CHO_high_B3_102000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=102000000& isolated_FCA_B3_CHO_4$cat_start <=103500000,]
CHO_high_B3_109500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=109500000& isolated_FCA_B3_CHO_4$cat_start <=111000000,]
CHO_high_B3_133500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=133500000& isolated_FCA_B3_CHO_4$cat_start <=135000000,]
CHO_high_B3_135000000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=135000000& isolated_FCA_B3_CHO_4$cat_start <=136500000,]
CHO_high_B3_139500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=139500000& isolated_FCA_B3_CHO_4$cat_start <=141000000,]
CHO_high_B3_142500000_window <- isolated_FCA_B3_CHO_4[isolated_FCA_B3_CHO_4$cat_end >=142500000& isolated_FCA_B3_CHO_4$cat_start <=144000000,]

# identifying recombination rate category in sloth
c_17376650_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 17376650, end =18855094))
c_88328151_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 88328151, end =90267157))
c_91916889_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 91916889, end =93470854))
c_93513237_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 93513237, end =95138672))
c_123530455_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 123530455, end =125339755))
c_132872768_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 132872768, end =134566108))
c_161372480_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 161372480, end =163434289))
c_163448195_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 163448195, end =165267117))
c_168637554_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 168637554, end =170265926))
c_172110392_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 172110392, end =173704116))

subsetByOverlaps(CHO_4_granges,c_17376650_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_88328151_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_91916889_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_93513237_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_123530455_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_132872768_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_161372480_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_163448195_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_168637554_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_172110392_AEK5_CHO)

###### Ancestral Chromosome 6 (human 6) ############################################## 

# narrowing down to collinear chromosomes
HSA_6_granges <- toGRanges(HSA_chr6_ordered,start=HSA_chr6_ordered$start,end=HSA_chr6_ordered$end)

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end)

CHO_1_8_20 <- rbind(CHO_chr1_ordered,CHO_chr8_ordered,CHO_chr20_ordered)

CHO_1_8_20_granges <- toGRanges(CHO_1_8_20,start=CHO_1_8_20$start,end=CHO_1_8_20$end)

# gathering coordinates for low regions between cat and human

# cat chr B2
HSA_6_FCA_B2 <- dplyr::filter(HSA_FCA_coords, grepl("chrB2",Cat))
isolated_HSA_6_FCA_B2 <- dplyr::filter(HSA_6_FCA_B2, grepl("6",Human))
isolated_HSA_6_FCA_B2 <- data.frame(isolated_HSA_6_FCA_B2)
colnames(isolated_HSA_6_FCA_B2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_B2_58500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=58500000& isolated_HSA_6_FCA_B2$cat_start <=60000000,]
HSA_B2_60000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=60000000& isolated_HSA_6_FCA_B2$cat_start <=61500000,]
HSA_B2_61500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=61500000& isolated_HSA_6_FCA_B2$cat_start <=63000000,]
HSA_B2_63000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=63000000& isolated_HSA_6_FCA_B2$cat_start <=64500000,]
HSA_B2_78000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=78000000& isolated_HSA_6_FCA_B2$cat_start <=79500000,]
HSA_B2_79500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=79500000& isolated_HSA_6_FCA_B2$cat_start <=81000000,]
HSA_B2_96000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=96000000& isolated_HSA_6_FCA_B2$cat_start <=97500000,]

# identifying recombination rate category in human
c_64982959_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 64982959, end =66472080))
c_66535775_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 66535775, end =68410382))
c_68559123_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 68559123, end =69930376))
c_69953150_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 69953150, end =71530594))
c_87254625_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 87254625, end =88929547))
c_88940809_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 88940809, end =90571893))
c_106890558_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 106890558, end =108520020))

subsetByOverlaps(HSA_6_granges,c_64982959_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_66535775_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_68559123_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_69953150_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_87254625_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_88940809_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_106890558_AEK6_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr B2
FCA_B2_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("B2",Cat))
isolated_FCA_B2_OAF_3 <- dplyr::filter(FCA_B2_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_B2_OAF_3 <- data.frame(isolated_FCA_B2_OAF_3)
colnames(isolated_FCA_B2_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_B2_58500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=58500000& isolated_FCA_B2_OAF_3$cat_start <=60000000,]
OAF_B2_60000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=60000000& isolated_FCA_B2_OAF_3$cat_start <=61500000,]
OAF_B2_61500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=61500000& isolated_FCA_B2_OAF_3$cat_start <=63000000,]
OAF_B2_63000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=63000000& isolated_FCA_B2_OAF_3$cat_start <=64500000,]
OAF_B2_78000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=78000000& isolated_FCA_B2_OAF_3$cat_start <=79500000,]
OAF_B2_79500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=79500000& isolated_FCA_B2_OAF_3$cat_start <=81000000,]
OAF_B2_96000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=96000000& isolated_FCA_B2_OAF_3$cat_start <=97500000,]

# identifying recombination rate category in aardvark
c_139809959_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 139809959, end =141886851))
c_137532276_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 137532276, end =139633988))
c_135435133_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 135435133, end =137372330))
c_133283937_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 133283937, end =135336425))
c_111114333_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 111114333, end =113261974))
c_108938411_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 108938411, end =111039335))
c_82907577_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 82907577, end =84865081))

subsetByOverlaps(OAF_3_granges,c_139809959_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_137532276_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_135435133_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_133283937_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_111114333_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_108938411_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_82907577_AEK6_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr B2
FCA_B2_CHO_8_1_20 <- dplyr::filter(FCA_CHO_coords, grepl("B2",Cat))
isolated_FCA_B2_CHO_8_1_20 <- dplyr::filter(FCA_B2_CHO_8_1_20, grepl("chr8|chr1|chr20",Sloth))
isolated_FCA_B2_CHO_8_1_20 <- data.frame(isolated_FCA_B2_CHO_8_1_20)
colnames(isolated_FCA_B2_CHO_8_1_20) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_B2_58500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=58500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=60000000,]
CHO_B2_60000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=60000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=61500000,]
CHO_B2_61500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=61500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=63000000,]
CHO_B2_63000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=63000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=64500000,]
CHO_B2_78000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=78000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=79500000,]
CHO_B2_79500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=79500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=81000000,]
CHO_B2_96000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=96000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=97500000,]

# identifying recombination rate category in sloth
c_87297410_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 87297410, end =88961277))
c_85522667_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 85522667, end =87210630))
c_83814793_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 83814793, end =85466072))
c_81982909_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 81982909, end =83774295))
c_63118116_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 63118116, end =64884925))
c_61253446_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 61253446, end =63059281))
c_41783329_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 41783329, end =43596002))

subsetByOverlaps(CHO_1_8_20_granges,c_87297410_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_85522667_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_83814793_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_81982909_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_63118116_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_61253446_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_41783329_AEK6_CHO)

# gathering coordinates for high regions between cat and human

# cat chr B2
HSA_6_FCA_B2 <- dplyr::filter(HSA_FCA_coords, grepl("chrB2",Cat))
isolated_HSA_6_FCA_B2 <- dplyr::filter(HSA_6_FCA_B2, grepl("6",Human))
isolated_HSA_6_FCA_B2 <- data.frame(isolated_HSA_6_FCA_B2)
colnames(isolated_HSA_6_FCA_B2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_B2_15000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=15000000& isolated_HSA_6_FCA_B2$cat_start <=16500000,]
HSA_high_B2_42000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=42000000& isolated_HSA_6_FCA_B2$cat_start <=43500000,]
HSA_high_B2_102000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=102000000& isolated_HSA_6_FCA_B2$cat_start <=103500000,]
HSA_high_B2_103500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=103500000& isolated_HSA_6_FCA_B2$cat_start <=105000000,]
HSA_high_B2_108000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=108000000& isolated_HSA_6_FCA_B2$cat_start <=109500000,]
HSA_high_B2_121500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=121500000& isolated_HSA_6_FCA_B2$cat_start <=123000000,]
HSA_high_B2_124500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=124500000& isolated_HSA_6_FCA_B2$cat_start <=126000000,]
HSA_high_B2_126000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=126000000& isolated_HSA_6_FCA_B2$cat_start <=127500000,]
HSA_high_B2_127500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=127500000& isolated_HSA_6_FCA_B2$cat_start <=129000000,]
HSA_high_B2_136500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=136500000& isolated_HSA_6_FCA_B2$cat_start <=138000000,]
HSA_high_B2_138000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=138000000& isolated_HSA_6_FCA_B2$cat_start <=139500000,]
HSA_high_B2_150000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$cat_end >=150000000& isolated_HSA_6_FCA_B2$cat_start <=151500000,]

# identifying recombination rate category in human
c_12289871_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 12289871, end =13792026))
c_44127341_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 44127341, end =45718657))
c_113530553_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 113530553, end =115293581))
c_115323196_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 115323196, end =116593279))
c_120188855_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 120188855, end =121952333))
c_135073368_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 135073368, end =136720795))
c_138484824_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 138484824, end =140110359))
c_140110359_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 140110359, end =141850291))
c_141858727_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 141858727, end =143502149))
c_152002250_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 152002250, end =153598349))
c_154039047_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 154039047, end =155375175))
c_167951621_AEK6_HSA <- GRanges(seqnames = 'HSA_chr6', ranges = IRanges(start = 167951621, end =170097008))

subsetByOverlaps(HSA_6_granges,c_12289871_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_44127341_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_113530553_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_115323196_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_120188855_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_135073368_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_138484824_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_140110359_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_141858727_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_152002250_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_154039047_AEK6_HSA)
subsetByOverlaps(HSA_6_granges,c_167951621_AEK6_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr B2
FCA_B2_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("B2",Cat))
isolated_FCA_B2_OAF_3 <- dplyr::filter(FCA_B2_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_B2_OAF_3 <- data.frame(isolated_FCA_B2_OAF_3)
colnames(isolated_FCA_B2_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_B2_15000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=15000000& isolated_FCA_B2_OAF_3$cat_start <=16500000,]
OAF_high_B2_42000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=42000000& isolated_FCA_B2_OAF_3$cat_start <=43500000,]
OAF_high_B2_102000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=102000000& isolated_FCA_B2_OAF_3$cat_start <=103500000,]
OAF_high_B2_103500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=103500000& isolated_FCA_B2_OAF_3$cat_start <=105000000,]
OAF_high_B2_108000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=108000000& isolated_FCA_B2_OAF_3$cat_start <=109500000,]
OAF_high_B2_121500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=121500000& isolated_FCA_B2_OAF_3$cat_start <=123000000,]
OAF_high_B2_124500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=124500000& isolated_FCA_B2_OAF_3$cat_start <=126000000,]
OAF_high_B2_126000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=126000000& isolated_FCA_B2_OAF_3$cat_start <=127500000,]
OAF_high_B2_127500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=127500000& isolated_FCA_B2_OAF_3$cat_start <=129000000,]
OAF_high_B2_136500000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=136500000& isolated_FCA_B2_OAF_3$cat_start <=138000000,]
OAF_high_B2_138000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=138000000& isolated_FCA_B2_OAF_3$cat_start <=139500000,]
OAF_high_B2_150000000_window <- isolated_FCA_B2_OAF_3[isolated_FCA_B2_OAF_3$cat_end >=150000000& isolated_FCA_B2_OAF_3$cat_start <=151500000,]

# identifying recombination rate category in aardvark
c_199111884_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 199111884, end =201337224))
c_160872353_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 160872353, end =162865772))
c_74000055_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 74000055, end =76220577))
c_72104859_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 72104859, end =73870922))
c_64305778_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 64305778, end =66625204))
c_43254245_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 43254245, end =45497466))
c_38588335_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 38588335, end =41242713))
c_36022735_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 36022735, end =38588335))
c_33789871_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 33789871, end =35985928))
c_20124171_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 20124171, end =22199707))
c_17543098_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 17543098, end =19353113))

subsetByOverlaps(OAF_3_granges,c_199111884_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_160872353_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_74000055_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_72104859_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_64305778_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_43254245_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_38588335_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_36022735_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_33789871_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_20124171_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_17543098_AEK6_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr B2
FCA_B2_CHO_8_1_20 <- dplyr::filter(FCA_CHO_coords, grepl("B2",Cat))
isolated_FCA_B2_CHO_8_1_20 <- dplyr::filter(FCA_B2_CHO_8_1_20, grepl("chr8|chr1|chr20",Sloth))
isolated_FCA_B2_CHO_8_1_20 <- data.frame(isolated_FCA_B2_CHO_8_1_20)
colnames(isolated_FCA_B2_CHO_8_1_20) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_B2_15000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=15000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=16500000,]
CHO_high_B2_42000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=42000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=43500000,]
CHO_high_B2_102000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=102000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=103500000,]
CHO_high_B2_103500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=103500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=105000000,]
CHO_high_B2_108000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=108000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=109500000,]
CHO_high_B2_121500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=121500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=123000000,]
CHO_high_B2_124500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=124500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=126000000,]
CHO_high_B2_126000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=126000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=127500000,]
CHO_high_B2_127500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=127500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=129000000,]
CHO_high_B2_136500000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=136500000& isolated_FCA_B2_CHO_8_1_20$cat_start <=138000000,]
CHO_high_B2_138000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=138000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=139500000,]
CHO_high_B2_150000000_window <- isolated_FCA_B2_CHO_8_1_20[isolated_FCA_B2_CHO_8_1_20$cat_end >=150000000& isolated_FCA_B2_CHO_8_1_20$cat_start <=151500000,]

# identifying recombination rate category in sloth
c_137226839_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 137226839, end =138734323))
c_105540014_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 105540014, end =107078180))
c_34278799_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 34278799, end =36131496))
c_32815682_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 32815682, end =34238463))
c_26758292_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 26758292, end =28651100))
c_10686475_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 10686475, end =12303650))
c_7671440_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 7671440, end =9167656))
c_6147465_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 6147465, end =7671440))
c_4356222_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 4356222, end =5913836))
c_234301815_AEK6_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 234301815, end =235377931))
c_231684381_AEK6_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 231684381, end =233273327))
c_13025176_AEK6_CHO <- GRanges(seqnames = 'CHO_chr20', ranges = IRanges(start = 13025176, end =15778581))

subsetByOverlaps(CHO_1_8_20_granges,c_137226839_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_105540014_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_34278799_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_32815682_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_26758292_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_10686475_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_7671440_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_6147465_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_4356222_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_234301815_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_231684381_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_13025176_AEK6_CHO)

###### Ancestral Chromosome 7 (human 10/12/22) ############################################## 

# narrowing down to collinear chromosomes
HSA_10_12_22 <- rbind(HSA_chr10_ordered,HSA_chr12_ordered,HSA_chr22_ordered)

HSA_10_12_22_granges <- toGRanges(HSA_10_12_22,start=HSA_10_12_22$start,end=HSA_10_12_22$end)

OAF_4_granges <- toGRanges(OAF_chr4_ordered,start=OAF_chr4_ordered$start,end=OAF_chr4_ordered$end)

CHO_7_11 <- rbind(CHO_chr7_ordered,CHO_chr11_ordered)

CHO_7_11_granges <- toGRanges(CHO_7_11,start=CHO_7_11$start,end=CHO_7_11$end)


# gathering coordinates for low regions between cat and human

# cat chr B4
HSA_10_12_22_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl("chrB4",Cat))
isolated_HSA_10_12_22_FCA_B4 <- dplyr::filter(HSA_10_12_22_FCA_B4, grepl("10|12|22",Human))
isolated_HSA_10_12_22_FCA_B4 <- data.frame(isolated_HSA_10_12_22_FCA_B4)
colnames(isolated_HSA_10_12_22_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_B4_31500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=31500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=33000000,]
HSA_B4_34500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=34500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=36000000,]
HSA_B4_36000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=36000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=37500000,]
HSA_B4_37500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=37500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=39000000,]
HSA_B4_55500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=55500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=57000000,]
HSA_B4_58500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=58500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=60000000,]
HSA_B4_69000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=69000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=70500000,]
HSA_B4_78000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=78000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=79500000,]
HSA_B4_84000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=84000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=85500000,]
HSA_B4_87000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=87000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=88500000,]
HSA_B4_96000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=96000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=97500000,]
HSA_B4_111000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=111000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=112500000,]

# identifying recombination rate category in human
c_34346086_AEK6_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 34346086, end =35910009))
c_17102077_AEK6_HSA <- GRanges(seqnames = 'HSA_chr22', ranges = IRanges(start = 17102077, end =17972904))
c_644869_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 644869, end =1646709))
c_174518_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 174518, end =559444))
c_2797069_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 2797069, end =3643349))
c_21823412_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 21823412, end =23565137))
c_25146998_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 25146998, end =26724810))
c_41475164_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 41475164, end =43105110))
c_51452060_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 51452060, end =53197978))
c_57725129_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 57725129, end =59406275))
c_61216963_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 61216963, end =62832308))
c_71566058_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 71566058, end =73336200))
c_88833082_AEK6_HSA <- GRanges(seqnames = 'HSA_chr12', ranges = IRanges(start = 88833082, end =90543642))

subsetByOverlaps(HSA_10_12_22_granges,c_34346086_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_17102077_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_644869_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_174518_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_2797069_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_21823412_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_25146998_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_41475164_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_51452060_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_57725129_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_61216963_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_71566058_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_88833082_AEK6_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr B4
FCA_B4_OAF_4 <- dplyr::filter(FCA_OAF_coords, grepl("B4",Cat))
isolated_FCA_B4_OAF_4 <- dplyr::filter(FCA_B4_OAF_4, grepl("chr4",Aardvark))
isolated_FCA_B4_OAF_4 <- data.frame(isolated_FCA_B4_OAF_4)
colnames(isolated_FCA_B4_OAF_4) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_B4_31500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=31500000& isolated_FCA_B4_OAF_4$cat_start <=33000000,]
OAF_B4_34500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=34500000& isolated_FCA_B4_OAF_4$cat_start <=36000000,]
OAF_B4_36000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=36000000& isolated_FCA_B4_OAF_4$cat_start <=37500000,]
OAF_B4_37500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=37500000& isolated_FCA_B4_OAF_4$cat_start <=39000000,]
OAF_B4_55500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=55500000& isolated_FCA_B4_OAF_4$cat_start <=57000000,]
OAF_B4_58500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=58500000& isolated_FCA_B4_OAF_4$cat_start <=60000000,]
OAF_B4_69000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=69000000& isolated_FCA_B4_OAF_4$cat_start <=70500000,]
OAF_B4_78000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=78000000& isolated_FCA_B4_OAF_4$cat_start <=79500000,]
OAF_B4_84000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=84000000& isolated_FCA_B4_OAF_4$cat_start <=85500000,]
OAF_B4_87000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=87000000& isolated_FCA_B4_OAF_4$cat_start <=88500000,]
OAF_B4_96000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=96000000& isolated_FCA_B4_OAF_4$cat_start <=97500000,]
OAF_B4_111000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=111000000& isolated_FCA_B4_OAF_4$cat_start <=112500000,]

# identifying recombination rate category in aardvark
c_180183825_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 180183825, end =182517399))
c_224116162_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 224116162, end =225913768))
c_225913768_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 225913768, end =227903470))
c_227948457_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 227948457, end =230026915))
c_251935237_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 251935237, end =254150293))
c_256454231_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 256454231, end =258381377))
c_271587250_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 271587250, end =273981821))
c_284571384_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 284571384, end =286493383))
c_293201731_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 293201731, end =294052115))
c_296573734_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 296573734, end =298958584))
c_311713739_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 311713739, end =314375489))
c_336425238_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 336425238, end =339206196))

subsetByOverlaps(OAF_4_granges,c_180183825_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_224116162_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_225913768_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_227948457_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_251935237_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_256454231_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_271587250_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_284571384_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_293201731_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_296573734_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_311713739_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_336425238_AEK7_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr B4
FCA_B4_CHO_7_11 <- dplyr::filter(FCA_CHO_coords, grepl("B4",Cat))
isolated_FCA_B4_CHO_7_11 <- dplyr::filter(FCA_B4_CHO_7_11, grepl("chr7|chr11",Sloth))
isolated_FCA_B4_CHO_7_11 <- data.frame(isolated_FCA_B4_CHO_7_11)
colnames(isolated_FCA_B4_CHO_7_11) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_B4_31500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=31500000& isolated_FCA_B4_CHO_7_11$cat_start <=33000000,]
CHO_B4_34500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=34500000& isolated_FCA_B4_CHO_7_11$cat_start <=36000000,]
CHO_B4_36000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=36000000& isolated_FCA_B4_CHO_7_11$cat_start <=37500000,]
CHO_B4_37500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=37500000& isolated_FCA_B4_CHO_7_11$cat_start <=39000000,]
CHO_B4_55500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=55500000& isolated_FCA_B4_CHO_7_11$cat_start <=57000000,]
CHO_B4_58500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=58500000& isolated_FCA_B4_CHO_7_11$cat_start <=60000000,]
CHO_B4_69000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=69000000& isolated_FCA_B4_CHO_7_11$cat_start <=70500000,]
CHO_B4_78000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=78000000& isolated_FCA_B4_CHO_7_11$cat_start <=79500000,]
CHO_B4_84000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=84000000& isolated_FCA_B4_CHO_7_11$cat_start <=85500000,]
CHO_B4_87000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=87000000& isolated_FCA_B4_CHO_7_11$cat_start <=88500000,]
CHO_B4_96000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=96000000& isolated_FCA_B4_CHO_7_11$cat_start <=97500000,]
CHO_B4_111000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=111000000& isolated_FCA_B4_CHO_7_11$cat_start <=112500000,]

# identifying recombination rate category in sloth
c_17251683_AEK7_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 17251683, end =18818614))
c_12879552_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 12879552, end =14141622))
c_14195801_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 14195801, end =15750978))
c_15802649_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 15802649, end =17250088))
c_34039310_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 34039310, end =35787157))
c_37359833_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 37359833, end =39094957))
c_49681102_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 49681102, end =51320682))
c_61101923_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 61101923, end =62589680))
c_69626716_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 69626716, end =71172926))
c_73171401_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 73171401, end =74908001))
c_84536630_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 84536630, end =86403876))
c_102766047_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 102766047, end =104526487))

subsetByOverlaps(CHO_7_11_granges,c_17251683_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_12879552_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_14195801_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_15802649_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_34039310_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_37359833_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_49681102_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_61101923_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_69626716_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_73171401_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_84536630_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_102766047_AEK7_CHO)

# gathering coordinates for high regions between cat and human

# cat chr B4
HSA_10_12_22_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl("chrB4",Cat))
isolated_HSA_10_12_22_FCA_B4 <- dplyr::filter(HSA_10_12_22_FCA_B4, grepl("10|12|22",Human))
isolated_HSA_10_12_22_FCA_B4 <- data.frame(isolated_HSA_10_12_22_FCA_B4)
colnames(isolated_HSA_10_12_22_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_B4_130500000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=130500000& isolated_HSA_10_12_22_FCA_B4$cat_start <=132000000,]
HSA_high_B4_138000000_window <- isolated_HSA_10_12_22_FCA_B4[isolated_HSA_10_12_22_FCA_B4$cat_end >=138000000& isolated_HSA_10_12_22_FCA_B4$cat_start <=139500000,]

# identifying recombination rate category in human
c_36493609_AEK6_HSA <- GRanges(seqnames = 'HSA_chr22', ranges = IRanges(start = 36493609, end =38303283))
c_45679615_AEK6_HSA <- GRanges(seqnames = 'HSA_chr22', ranges = IRanges(start = 45679615, end =47510117))

subsetByOverlaps(HSA_10_12_22_granges,c_36493609_AEK6_HSA)
subsetByOverlaps(HSA_10_12_22_granges,c_45679615_AEK6_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr B4
FCA_B4_OAF_4 <- dplyr::filter(FCA_OAF_coords, grepl("B4",Cat))
isolated_FCA_B4_OAF_4 <- dplyr::filter(FCA_B4_OAF_4, grepl("chr4",Aardvark))
isolated_FCA_B4_OAF_4 <- data.frame(isolated_FCA_B4_OAF_4)
colnames(isolated_FCA_B4_OAF_4) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_B4_130500000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=130500000& isolated_FCA_B4_OAF_4$cat_start <=132000000,]
OAF_high_B4_138000000_window <- isolated_FCA_B4_OAF_4[isolated_FCA_B4_OAF_4$cat_end >=138000000& isolated_FCA_B4_OAF_4$cat_start <=139500000,]

# identifying recombination rate category in aardvark
c_367002668_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 367002668, end =369298329))
c_376325447_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 376325447, end =377617402))

subsetByOverlaps(OAF_4_granges,c_367002668_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_376325447_AEK7_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr B4
FCA_B4_CHO_7_11 <- dplyr::filter(FCA_CHO_coords, grepl("B4",Cat))
isolated_FCA_B4_CHO_7_11 <- dplyr::filter(FCA_B4_CHO_7_11, grepl("chr7|chr11",Sloth))
isolated_FCA_B4_CHO_7_11 <- data.frame(isolated_FCA_B4_CHO_7_11)
colnames(isolated_FCA_B4_CHO_7_11) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_B4_130500000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=130500000& isolated_FCA_B4_CHO_7_11$cat_start <=132000000,]
CHO_high_B4_138000000_window <- isolated_FCA_B4_CHO_7_11[isolated_FCA_B4_CHO_7_11$cat_end >=138000000& isolated_FCA_B4_CHO_7_11$cat_start <=139500000,]

# identifying recombination rate category in sloth
c_126089304_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 126089304, end =127317082))
c_135290945_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 135290945, end =136960127))

subsetByOverlaps(CHO_7_11_granges,c_126089304_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_135290945_AEK7_CHO)

###### Ancestral Chromosome 8 (human 2q) ############################################## 

# narrowing down to collinear chromosomes
HSA_2_granges <- toGRanges(HSA_chr2_ordered,start=HSA_chr2_ordered$start,end=HSA_chr2_ordered$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_9_granges <- toGRanges(CHO_chr9_ordered,start=CHO_chr9_ordered$start,end=CHO_chr9_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr C1
HSA_2_FCA_C1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC1",Cat))
isolated_HSA_2_FCA_C1 <- dplyr::filter(HSA_2_FCA_C1, grepl("2",Human))
isolated_HSA_2_FCA_C1 <- data.frame(isolated_HSA_2_FCA_C1)
colnames(isolated_HSA_2_FCA_C1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_C1_138000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=138000000& isolated_HSA_2_FCA_C1$cat_start <=139500000,]
HSA_C1_151500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=151500000& isolated_HSA_2_FCA_C1$cat_start <=153000000,]
HSA_C1_156000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=156000000& isolated_HSA_2_FCA_C1$cat_start <=157500000,]
HSA_C1_172500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=172500000& isolated_HSA_2_FCA_C1$cat_start <=174000000,]
HSA_C1_183000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=183000000& isolated_HSA_2_FCA_C1$cat_start <=184500000,]
HSA_C1_195000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=195000000& isolated_HSA_2_FCA_C1$cat_start <=196500000,]
HSA_C1_196500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=196500000& isolated_HSA_2_FCA_C1$cat_start <=198000000,]

# identifying recombination rate category in human
c_147086640_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 147086640, end =148646443))
c_162290674_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 162290674, end =163876010))
c_167018715_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 167018715, end =168570971))
c_185170771_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 185170771, end =186768088))
c_196832954_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 196832954, end =198469107))
c_210097625_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 210097625, end =211763804))
c_211787885_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 211787885, end =213327837))

subsetByOverlaps(HSA_2_granges,c_147086640_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_162290674_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_167018715_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_185170771_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_196832954_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_210097625_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_211787885_AEK8_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr C1
FCA_C1_OAF_6 <- dplyr::filter(FCA_OAF_coords, grepl("C1",Cat))
isolated_FCA_C1_OAF_6 <- dplyr::filter(FCA_C1_OAF_6, grepl("chr6",Aardvark))
isolated_FCA_C1_OAF_6 <- data.frame(isolated_FCA_C1_OAF_6)
colnames(isolated_FCA_C1_OAF_6) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_C1_138000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=138000000& isolated_FCA_C1_OAF_6$cat_start <=139500000,]
OAF_C1_151500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=151500000& isolated_FCA_C1_OAF_6$cat_start <=153000000,]
OAF_C1_156000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=156000000& isolated_FCA_C1_OAF_6$cat_start <=157500000,]
OAF_C1_172500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=172500000& isolated_FCA_C1_OAF_6$cat_start <=174000000,]
OAF_C1_183000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=183000000& isolated_FCA_C1_OAF_6$cat_start <=184500000,]
OAF_C1_195000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=195000000& isolated_FCA_C1_OAF_6$cat_start <=196500000,]
OAF_C1_196500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=196500000& isolated_FCA_C1_OAF_6$cat_start <=198000000,]

# identifying recombination rate category in aardvark
c_149890797_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 149890797, end =152268027))
c_170668435_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 170668435, end =172783867))
c_176691100_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 176691100, end =178606208))
c_198040651_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 198040651, end =199866931))
c_211010570_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 211010570, end =212892276))
c_226133193_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 226133193, end =228098994))
c_228117517_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 228117517, end =229978613))

subsetByOverlaps(OAF_6_granges,c_149890797_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_170668435_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_176691100_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_198040651_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_211010570_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_226133193_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_228117517_AEK8_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr C1
FCA_C1_CHO_9 <- dplyr::filter(FCA_CHO_coords, grepl("C1",Cat))
isolated_FCA_C1_CHO_9 <- dplyr::filter(FCA_C1_CHO_9, grepl("chr9",Sloth))
isolated_FCA_C1_CHO_9 <- data.frame(isolated_FCA_C1_CHO_9)
colnames(isolated_FCA_C1_CHO_9) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C1_138000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=138000000& isolated_FCA_C1_CHO_9$cat_start <=139500000,]
CHO_C1_151500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=151500000& isolated_FCA_C1_CHO_9$cat_start <=153000000,]
CHO_C1_156000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=156000000& isolated_FCA_C1_CHO_9$cat_start <=157500000,]
CHO_C1_172500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=172500000& isolated_FCA_C1_CHO_9$cat_start <=174000000,]
CHO_C1_183000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=183000000& isolated_FCA_C1_CHO_9$cat_start <=184500000,]
CHO_C1_195000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=195000000& isolated_FCA_C1_CHO_9$cat_start <=196500000,]
CHO_C1_196500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=196500000& isolated_FCA_C1_CHO_9$cat_start <=198000000,]

# identifying recombination rate category in sloth
c_31477745_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 31477745, end =33061160))
c_46761759_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 46761759, end =48618712))
c_52044061_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 52044061, end =53624849))
c_71178307_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 71178307, end =72951380))
c_83741703_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 83741703, end =85551390))
c_98273587_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 98273587, end =100068399))
c_100086502_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 100086502, end =101663810))

subsetByOverlaps(CHO_9_granges,c_31477745_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_46761759_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_52044061_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_71178307_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_83741703_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_98273587_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_100086502_AEK8_CHO)

# gathering coordinates for high regions between cat and human

# cat chr C1
HSA_2_FCA_C1 <- dplyr::filter(HSA_FCA_coords, grepl("chrC1",Cat))
isolated_HSA_2_FCA_C1 <- dplyr::filter(HSA_2_FCA_C1, grepl("2",Human))
isolated_HSA_2_FCA_C1 <- data.frame(isolated_HSA_2_FCA_C1)
colnames(isolated_HSA_2_FCA_C1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_C1_117000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=117000000& isolated_HSA_2_FCA_C1$cat_start <=118500000,]
HSA_high_C1_120000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=120000000& isolated_HSA_2_FCA_C1$cat_start <=121500000,]
HSA_high_C1_204000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=204000000& isolated_HSA_2_FCA_C1$cat_start <=205500000,]
HSA_high_C1_205500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=205500000& isolated_HSA_2_FCA_C1$cat_start <=207000000,]
HSA_high_C1_207000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=207000000& isolated_HSA_2_FCA_C1$cat_start <=208500000,]
HSA_high_C1_208500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=208500000& isolated_HSA_2_FCA_C1$cat_start <=210000000,]
HSA_high_C1_210000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=210000000& isolated_HSA_2_FCA_C1$cat_start <=211500000,]
HSA_high_C1_213000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=213000000& isolated_HSA_2_FCA_C1$cat_start <=214500000,]
HSA_high_C1_214500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=214500000& isolated_HSA_2_FCA_C1$cat_start <=216000000,]
HSA_high_C1_216000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=216000000& isolated_HSA_2_FCA_C1$cat_start <=217500000,]
HSA_high_C1_217500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$cat_end >=217500000& isolated_HSA_2_FCA_C1$cat_start <=219000000,]

# identifying recombination rate category in human
c_119759005_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 119759005, end =121348752))
c_116237319_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 116237319, end =118206287))
c_220257590_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 220257590, end =221896380))
c_221914076_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 221914076, end =223617737))
c_223765205_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 223765205, end =225431864))
c_225494159_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 225494159, end =227184428))
c_227188227_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 227188227, end =229038313))
c_231062187_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 231062187, end =232894919))
c_232927035_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 232927035, end =234736228))
c_234953553_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 234953553, end =236676909))
c_236715375_AEK8_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 236715375, end =238518985))

subsetByOverlaps(HSA_2_granges,c_119759005_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_116237319_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_220257590_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_221914076_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_223765205_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_225494159_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_227188227_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_231062187_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_232927035_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_234953553_AEK8_HSA)
subsetByOverlaps(HSA_2_granges,c_236715375_AEK8_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr C1
FCA_C1_OAF_6 <- dplyr::filter(FCA_OAF_coords, grepl("C1",Cat))
isolated_FCA_C1_OAF_6 <- dplyr::filter(FCA_C1_OAF_6, grepl("chr6",Aardvark))
isolated_FCA_C1_OAF_6 <- data.frame(isolated_FCA_C1_OAF_6)
colnames(isolated_FCA_C1_OAF_6) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_C1_117000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=117000000& isolated_FCA_C1_OAF_6$cat_start <=118500000,]
OAF_high_C1_120000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=120000000& isolated_FCA_C1_OAF_6$cat_start <=121500000,]
OAF_high_C1_204000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=204000000& isolated_FCA_C1_OAF_6$cat_start <=205500000,]
OAF_high_C1_205500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=205500000& isolated_FCA_C1_OAF_6$cat_start <=207000000,]
OAF_high_C1_207000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=207000000& isolated_FCA_C1_OAF_6$cat_start <=208500000,]
OAF_high_C1_208500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=208500000& isolated_FCA_C1_OAF_6$cat_start <=210000000,]
OAF_high_C1_210000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=210000000& isolated_FCA_C1_OAF_6$cat_start <=211500000,]
OAF_high_C1_213000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=213000000& isolated_FCA_C1_OAF_6$cat_start <=214500000,]
OAF_high_C1_214500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=214500000& isolated_FCA_C1_OAF_6$cat_start <=216000000,]
OAF_high_C1_216000000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=216000000& isolated_FCA_C1_OAF_6$cat_start <=217500000,]
OAF_high_C1_217500000_window <- isolated_FCA_C1_OAF_6[isolated_FCA_C1_OAF_6$cat_end >=217500000& isolated_FCA_C1_OAF_6$cat_start <=219000000,]

# identifying recombination rate category in aardvark
c_106472095_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 106472095, end =109511769))
c_102666928_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 102666928, end =103443029))
c_122744326_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 122744326, end =123204303))
c_237413615_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 237413615, end =239621134))
c_241596302_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 241596302, end =243647432))
c_243697255_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 243697255, end =245361107))
c_245397999_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 245397999, end =247165136))
c_248227793_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 248227793, end =249670374))
c_249853457_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 249853457, end =250536612))
c_250908437_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 250908437, end =252451281))
c_252592896_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 252592896, end =253607947))

subsetByOverlaps(OAF_6_granges,c_106472095_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_102666928_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_122744326_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_237413615_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_241596302_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_243697255_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_245397999_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_248227793_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_249853457_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_250908437_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_252592896_AEK8_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr C1
FCA_C1_CHO_9 <- dplyr::filter(FCA_CHO_coords, grepl("C1",Cat))
isolated_FCA_C1_CHO_9 <- dplyr::filter(FCA_C1_CHO_9, grepl("chr9",Sloth))
isolated_FCA_C1_CHO_9 <- data.frame(isolated_FCA_C1_CHO_9)
colnames(isolated_FCA_C1_CHO_9) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_C1_117000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=117000000& isolated_FCA_C1_CHO_9$cat_start <=118500000,]
CHO_C1_120000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=120000000& isolated_FCA_C1_CHO_9$cat_start <=121500000,]
CHO_C1_204000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=204000000& isolated_FCA_C1_CHO_9$cat_start <=205500000,]
CHO_C1_205500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=205500000& isolated_FCA_C1_CHO_9$cat_start <=207000000,]
CHO_C1_207000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=207000000& isolated_FCA_C1_CHO_9$cat_start <=208500000,]
CHO_C1_208500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=208500000& isolated_FCA_C1_CHO_9$cat_start <=210000000,]
CHO_C1_210000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=210000000& isolated_FCA_C1_CHO_9$cat_start <=211500000,]
CHO_C1_213000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=213000000& isolated_FCA_C1_CHO_9$cat_start <=214500000,]
CHO_C1_214500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=214500000& isolated_FCA_C1_CHO_9$cat_start <=216000000,]
CHO_C1_216000000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=216000000& isolated_FCA_C1_CHO_9$cat_start <=217500000,]
CHO_C1_217500000_window <- isolated_FCA_C1_CHO_9[isolated_FCA_C1_CHO_9$cat_end >=217500000& isolated_FCA_C1_CHO_9$cat_start <=219000000,]

# identifying recombination rate category in sloth
c_9057690_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 9057690, end =10713745))
c_12183328_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 12183328, end =13791309))
c_108616440_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 108616440, end =110196353))
c_110220717_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 110220717, end =111908824))
c_111978703_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 111978703, end =113660484))
c_113701610_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 113701610, end =115333695))
c_115348142_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 115348142, end =117417583))
c_119358584_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 119358584, end =120996575))
c_121025888_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 121025888, end =122632722))
c_123015324_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 123015324, end =124782419))
c_124826801_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 124826801, end =126560410))

subsetByOverlaps(CHO_9_granges,c_9057690_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_12183328_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_108616440_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_110220717_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_111978703_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_113701610_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_115348142_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_119358584_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_121025888_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_123015324_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_124826801_AEK8_CHO)

###### Ancestral Chromosome 9 (human 7a) ############################################## 

# narrowing down to collinear chromosomes
HSA_7_granges <- toGRanges(HSA_chr7_ordered,start=HSA_chr7_ordered$start,end=HSA_chr7_ordered$end)

OAF_5_granges <- toGRanges(OAF_chr5_ordered,start=OAF_chr5_ordered$start,end=OAF_chr5_ordered$end)

CHO_7_granges <- toGRanges(CHO_chr7_ordered,start=CHO_chr7_ordered$start,end=CHO_chr7_ordered$end)


# gathering coordinates for low regions between cat and human

# cat chr A2
HSA_7_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl("chrA2",Cat))
isolated_HSA_7_FCA_A2 <- dplyr::filter(HSA_7_FCA_A2, grepl("7",Human))
isolated_HSA_7_FCA_A2 <- data.frame(isolated_HSA_7_FCA_A2)
colnames(isolated_HSA_7_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A2_115500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$cat_end >=115500000& isolated_HSA_7_FCA_A2$cat_start <=117000000,]
HSA_A2_132000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$cat_end >=132000000& isolated_HSA_7_FCA_A2$cat_start <=133500000,]

# identifying recombination rate category in human
c_23273126_AEK9_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 23273126, end =24911691))
c_113309733_AEK9_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 113309733, end =115081400))

subsetByOverlaps(HSA_7_granges,c_23273126_AEK9_HSA)
subsetByOverlaps(HSA_7_granges,c_113309733_AEK9_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A2
FCA_A2_OAF_5 <- dplyr::filter(FCA_OAF_coords, grepl("A2",Cat))
isolated_FCA_A2_OAF_5 <- dplyr::filter(FCA_A2_OAF_5, grepl("chr5",Aardvark))
isolated_FCA_A2_OAF_5 <- data.frame(isolated_FCA_A2_OAF_5)
colnames(isolated_FCA_A2_OAF_5) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A2_115500000_window <- isolated_FCA_A2_OAF_5[isolated_FCA_A2_OAF_5$cat_end >=115500000& isolated_FCA_A2_OAF_5$cat_start <=117000000,]
OAF_A2_132000000_window <- isolated_FCA_A2_OAF_5[isolated_FCA_A2_OAF_5$cat_end >=132000000& isolated_FCA_A2_OAF_5$cat_start <=133500000,]

# identifying recombination rate category in aardvark
c_92958197_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 92958197, end =95287697))
c_31894924_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 31894924, end =33994065))

subsetByOverlaps(OAF_5_granges,c_92958197_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_31894924_AEK9_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A2
FCA_A2_CHO_7 <- dplyr::filter(FCA_CHO_coords, grepl("A2",Cat))
isolated_FCA_A2_CHO_7 <- dplyr::filter(FCA_A2_CHO_7, grepl("chr7",Sloth))
isolated_FCA_A2_CHO_7 <- data.frame(isolated_FCA_A2_CHO_7)
colnames(isolated_FCA_A2_CHO_7) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A2_115500000_window <- isolated_FCA_A2_CHO_7[isolated_FCA_A2_CHO_7$cat_end >=115500000& isolated_FCA_A2_CHO_7$cat_start <=117000000,]
CHO_A2_132000000_window <- isolated_FCA_A2_CHO_7[isolated_FCA_A2_CHO_7$cat_end >=132000000& isolated_FCA_A2_CHO_7$cat_start <=133500000,]

# identifying recombination rate category in sloth
c_131059137_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 131059137, end =132768607))
c_77529565_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 77529565, end =79309449))

subsetByOverlaps(CHO_7_granges,c_131059137_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_77529565_AEK9_CHO)

# gathering coordinates for high regions between cat and human

# cat chr A2
HSA_7_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl("chrA2",Cat))
isolated_HSA_7_FCA_A2 <- dplyr::filter(HSA_7_FCA_A2, grepl("7",Human))
isolated_HSA_7_FCA_A2 <- data.frame(isolated_HSA_7_FCA_A2)
colnames(isolated_HSA_7_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_A2_76500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$cat_end >=76500000& isolated_HSA_7_FCA_A2$cat_start <=78000000,]
HSA_high_A2_123000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$cat_end >=123000000& isolated_HSA_7_FCA_A2$cat_start <=124500000,]
HSA_high_A2_142500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$cat_end >=142500000& isolated_HSA_7_FCA_A2$cat_start <=144000000,]

# identifying recombination rate category in human
c_106947095_AEK9_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 106947095, end =108514094))
c_31753213_AEK9_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 31753213, end =33630488))
c_125279572_AEK9_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 125279572, end =127303924))

subsetByOverlaps(HSA_7_granges,c_106947095_AEK9_HSA)
subsetByOverlaps(HSA_7_granges,c_31753213_AEK9_HSA)
subsetByOverlaps(HSA_7_granges,c_125279572_AEK9_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr A2
FCA_A2_OAF_5 <- dplyr::filter(FCA_OAF_coords, grepl("A2",Cat))
isolated_FCA_A2_OAF_5 <- dplyr::filter(FCA_A2_OAF_5, grepl("chr5",Aardvark))
isolated_FCA_A2_OAF_5 <- data.frame(isolated_FCA_A2_OAF_5)
colnames(isolated_FCA_A2_OAF_5) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_A2_76500000_window <- isolated_FCA_A2_OAF_5[isolated_FCA_A2_OAF_5$cat_end >=76500000& isolated_FCA_A2_OAF_5$cat_start <=78000000,]
OAF_high_A2_123000000_window <- isolated_FCA_A2_OAF_5[isolated_FCA_A2_OAF_5$cat_end >=123000000& isolated_FCA_A2_OAF_5$cat_start <=124500000,]
OAF_high_A2_142500000_window <- isolated_FCA_A2_OAF_5[isolated_FCA_A2_OAF_5$cat_end >=142500000& isolated_FCA_A2_OAF_5$cat_start <=144000000,]

# identifying recombination rate category in aardvark
c_40000000_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 40000000, end =41677671))
c_103749322_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 103749322, end =105876650))
c_17996451_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 17996451, end =20001675))

subsetByOverlaps(OAF_5_granges,c_40000000_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_103749322_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_17996451_AEK9_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr A2
FCA_A2_CHO_7 <- dplyr::filter(FCA_CHO_coords, grepl("A2",Cat))
isolated_FCA_A2_CHO_7 <- dplyr::filter(FCA_A2_CHO_7, grepl("chr7",Sloth))
isolated_FCA_A2_CHO_7 <- data.frame(isolated_FCA_A2_CHO_7)
colnames(isolated_FCA_A2_CHO_7) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_A2_76500000_window <- isolated_FCA_A2_CHO_7[isolated_FCA_A2_CHO_7$cat_end >=76500000& isolated_FCA_A2_CHO_7$cat_start <=78000000,]
CHO_high_A2_123000000_window <- isolated_FCA_A2_CHO_7[isolated_FCA_A2_CHO_7$cat_end >=123000000& isolated_FCA_A2_CHO_7$cat_start <=124500000,]
CHO_high_A2_142500000_window <- isolated_FCA_A2_CHO_7[isolated_FCA_A2_CHO_7$cat_end >=142500000& isolated_FCA_A2_CHO_7$cat_start <=144000000,]

# identifying recombination rate category in sloth
c_84742967_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 84742967, end =86574084))
c_139839898_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 139839898, end =141671528))
c_63701289_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 63701289, end =65506864))

subsetByOverlaps(CHO_7_granges,c_84742967_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_139839898_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_63701289_AEK9_CHO)

###### Ancestral Chromosome 10 (human 2pq) ############################################## 

# narrowing down to collinear chromosomes
HSA_2_granges <- toGRanges(HSA_chr2_ordered,start=HSA_chr2_ordered$start,end=HSA_chr2_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_17_19 <- rbind(CHO_chr17_ordered,CHO_chr19_ordered)

CHO_17_19_granges <- toGRanges(CHO_17_19,start=CHO_17_19$start,end=CHO_17_19$end)

# gathering coordinates for low regions between cat and human

# cat chr A3
HSA_2_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl("chrA3",Cat))
isolated_HSA_2_FCA_A3 <- dplyr::filter(HSA_2_FCA_A3, grepl("2",Human))
isolated_HSA_2_FCA_A3 <- data.frame(isolated_HSA_2_FCA_A3)
colnames(isolated_HSA_2_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A3_70500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=70500000& isolated_HSA_2_FCA_A3$cat_start <=72000000,]
HSA_A3_72000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=72000000& isolated_HSA_2_FCA_A3$cat_start <=73500000,]
HSA_A3_73500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=73500000& isolated_HSA_2_FCA_A3$cat_start <=75000000,]
HSA_A3_75000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=75000000& isolated_HSA_2_FCA_A3$cat_start <=76500000,]
HSA_A3_82500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=82500000& isolated_HSA_2_FCA_A3$cat_start <=84000000,]
HSA_A3_84000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=84000000& isolated_HSA_2_FCA_A3$cat_start <=85500000,]
HSA_A3_90000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=90000000& isolated_HSA_2_FCA_A3$cat_start <=91500000,]
HSA_A3_94500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=94500000& isolated_HSA_2_FCA_A3$cat_start <=96000000,]
HSA_A3_96000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=96000000& isolated_HSA_2_FCA_A3$cat_start <=97500000,]
HSA_A3_97500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=97500000& isolated_HSA_2_FCA_A3$cat_start <=99000000,]
HSA_A3_99000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=99000000& isolated_HSA_2_FCA_A3$cat_start <=100500000,]
HSA_A3_114000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$cat_end >=114000000& isolated_HSA_2_FCA_A3$cat_start <=115500000,]

# identifying recombination rate category in human
c_51461336_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 51461336, end =53275070))
c_53283233_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 53283233, end =54859822))
c_54866692_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 54866692, end =56386285))
c_56448577_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 56448577, end =58205315))
c_64989571_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 64989571, end =66566446))
c_66566618_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 66566618, end =68217242))
c_73830592_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 73830592, end =75477120))
c_78968169_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 78968169, end =80621301))
c_80638531_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 80638531, end =82331232))
c_82471048_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 82471048, end =84186475))
c_84190975_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 84190975, end =86030412))
c_30744041_AEK10_HSA <- GRanges(seqnames = 'HSA_chr2', ranges = IRanges(start = 30744041, end =32487950))

subsetByOverlaps(HSA_2_granges,c_51461336_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_53283233_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_54866692_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_56448577_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_64989571_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_66566618_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_73830592_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_78968169_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_80638531_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_82471048_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_84190975_AEK10_HSA)
subsetByOverlaps(HSA_2_granges,c_30744041_AEK10_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A3
FCA_A3_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("A3",Cat))
isolated_FCA_A3_OAF_1 <- dplyr::filter(FCA_A3_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_A3_OAF_1 <- data.frame(isolated_FCA_A3_OAF_1)
colnames(isolated_FCA_A3_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A3_70500000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=70500000& isolated_FCA_A3_OAF_1$cat_start <=72000000,]
OAF_A3_72000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=72000000& isolated_FCA_A3_OAF_1$cat_start <=73500000,]
OAF_A3_73500000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=73500000& isolated_FCA_A3_OAF_1$cat_start <=75000000,]
OAF_A3_75000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=75000000& isolated_FCA_A3_OAF_1$cat_start <=76500000,]
OAF_A3_82500000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=82500000& isolated_FCA_A3_OAF_1$cat_start <=84000000,]
OAF_A3_84000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=84000000& isolated_FCA_A3_OAF_1$cat_start <=85500000,]
OAF_A3_90000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=90000000& isolated_FCA_A3_OAF_1$cat_start <=91500000,]
OAF_A3_94500000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=94500000& isolated_FCA_A3_OAF_1$cat_start <=96000000,]
OAF_A3_96000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=96000000& isolated_FCA_A3_OAF_1$cat_start <=97500000,]
OAF_A3_97500000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=97500000& isolated_FCA_A3_OAF_1$cat_start <=99000000,]
OAF_A3_99000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=99000000& isolated_FCA_A3_OAF_1$cat_start <=100500000,]
OAF_A3_114000000_window <- isolated_FCA_A3_OAF_1[isolated_FCA_A3_OAF_1$cat_end >=114000000& isolated_FCA_A3_OAF_1$cat_start <=115500000,]

# identifying recombination rate category in aardvark
c_309187731_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 309187731, end =312321589))
c_306522789_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 306522789, end =309168143))
c_304271403_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 304271403, end =306522083))
c_301650240_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 301650240, end =304150101))
c_289003746_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 289003746, end =291438831))
c_286360947_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 286360947, end =289003746))
c_276153341_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 276153341, end =278622734))
c_267317885_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 267317885, end =270138828))
c_264502998_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 264502998, end =267284016))
c_261111647_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 261111647, end =264238951))
c_258552943_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 258552943, end =260953545))
c_344132546_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 344132546, end =346571013))

subsetByOverlaps(OAF_1_granges,c_309187731_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_306522789_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_304271403_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_301650240_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_289003746_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_286360947_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_276153341_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_267317885_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_264502998_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_261111647_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_258552943_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_344132546_AEK10_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A3
FCA_A3_CHO_17_19 <- dplyr::filter(FCA_CHO_coords, grepl("A3",Cat))
isolated_FCA_A3_CHO_17_19 <- dplyr::filter(FCA_A3_CHO_17_19, grepl("chr17|chr19",Sloth))
isolated_FCA_A3_CHO_17_19 <- data.frame(isolated_FCA_A3_CHO_17_19)
colnames(isolated_FCA_A3_CHO_17_19) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A3_70500000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=70500000& isolated_FCA_A3_CHO_17_19$cat_start <=72000000,]
CHO_A3_72000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=72000000& isolated_FCA_A3_CHO_17_19$cat_start <=73500000,]
CHO_A3_73500000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=73500000& isolated_FCA_A3_CHO_17_19$cat_start <=75000000,]
CHO_A3_75000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=75000000& isolated_FCA_A3_CHO_17_19$cat_start <=76500000,]
CHO_A3_82500000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=82500000& isolated_FCA_A3_CHO_17_19$cat_start <=84000000,]
CHO_A3_84000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=84000000& isolated_FCA_A3_CHO_17_19$cat_start <=85500000,]
CHO_A3_90000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=90000000& isolated_FCA_A3_CHO_17_19$cat_start <=91500000,]
CHO_A3_94500000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=94500000& isolated_FCA_A3_CHO_17_19$cat_start <=96000000,]
CHO_A3_96000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=96000000& isolated_FCA_A3_CHO_17_19$cat_start <=97500000,]
CHO_A3_97500000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=97500000& isolated_FCA_A3_CHO_17_19$cat_start <=99000000,]
CHO_A3_99000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=99000000& isolated_FCA_A3_CHO_17_19$cat_start <=100500000,]
CHO_A3_114000000_window <- isolated_FCA_A3_CHO_17_19[isolated_FCA_A3_CHO_17_19$cat_end >=114000000& isolated_FCA_A3_CHO_17_19$cat_start <=115500000,]

# identifying recombination rate category in sloth
c_36405584_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 36405584, end =38025097))
c_38101102_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 38101102, end =39815714))
c_39817060_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 39817060, end =41468916))
c_41511301_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 41511301, end =43099540))
c_49902318_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 49902318, end =51646418))
c_51646418_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 51646418, end =53154774))
c_58097092_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 58097092, end =60553319))
c_63683661_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 63683661, end =65261425))
c_65277174_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 65277174, end =67104228))
c_67120030_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 67120030, end =68833686))
c_68917586_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 68917586, end =70729613))
c_15855053_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 15855053, end =17577073))

subsetByOverlaps(CHO_17_19_granges,c_36405584_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_38101102_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_39817060_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_41511301_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_49902318_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_51646418_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_58097092_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_63683661_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_65277174_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_67120030_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_68917586_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_15855053_AEK10_CHO)

###### Ancestral Chromosome 11 (human 9) ############################################## 

# narrowing down to collinear chromosomes
HSA_9_granges <- toGRanges(HSA_chr9_ordered,start=HSA_chr9_ordered$start,end=HSA_chr9_ordered$end)

OAF_7_granges <- toGRanges(OAF_chr7_ordered,start=OAF_chr7_ordered$start,end=OAF_chr7_ordered$end)

CHO_5_granges <- toGRanges(CHO_chr5_ordered,start=CHO_chr5_ordered$start,end=CHO_chr5_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr D4
HSA_9_FCA_D4 <- dplyr::filter(HSA_FCA_coords, grepl("chrD4",Cat))
isolated_HSA_9_FCA_D4 <- dplyr::filter(HSA_9_FCA_D4, grepl("9",Human))
isolated_HSA_9_FCA_D4 <- data.frame(isolated_HSA_9_FCA_D4)
colnames(isolated_HSA_9_FCA_D4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_D4_31500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=31500000& isolated_HSA_9_FCA_D4$cat_start <=33000000,]
HSA_D4_33000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=33000000& isolated_HSA_9_FCA_D4$cat_start <=34500000,]
HSA_D4_37500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=37500000& isolated_HSA_9_FCA_D4$cat_start <=39000000,]
HSA_D4_39000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=39000000& isolated_HSA_9_FCA_D4$cat_start <=40500000,]
HSA_D4_48000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=48000000& isolated_HSA_9_FCA_D4$cat_start <=49500000,]
HSA_D4_57000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=57000000& isolated_HSA_9_FCA_D4$cat_start <=58500000,]
HSA_D4_84000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$cat_end >=84000000& isolated_HSA_9_FCA_D4$cat_start <=85500000,]

# identifying recombination rate category in human
c_5908598_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 5908598, end =7325431))
c_7332020_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 7332020, end =8939373))
c_12056369_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 12056369, end =13652945))
c_13652945_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 13652945, end =15250391))
c_24325496_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 24325496, end =26122163))
c_35295592_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 35295592, end =36961793))
c_125202974_AEK11_HSA <- GRanges(seqnames = 'HSA_chr9', ranges = IRanges(start = 125202974, end =126886042))

subsetByOverlaps(HSA_9_granges,c_5908598_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_7332020_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_12056369_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_13652945_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_24325496_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_35295592_AEK11_HSA)
subsetByOverlaps(HSA_9_granges,c_125202974_AEK11_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr D4
FCA_D4_OAF_7 <- dplyr::filter(FCA_OAF_coords, grepl("D4",Cat))
isolated_FCA_D4_OAF_7 <- dplyr::filter(FCA_D4_OAF_7, grepl("chr7",Aardvark))
isolated_FCA_D4_OAF_7 <- data.frame(isolated_FCA_D4_OAF_7)
colnames(isolated_FCA_D4_OAF_7) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_D4_31500000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=31500000& isolated_FCA_D4_OAF_7$cat_start <=33000000,]
OAF_D4_33000000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=33000000& isolated_FCA_D4_OAF_7$cat_start <=34500000,]
OAF_D4_37500000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=37500000& isolated_FCA_D4_OAF_7$cat_start <=39000000,]
OAF_D4_39000000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=39000000& isolated_FCA_D4_OAF_7$cat_start <=40500000,]
OAF_D4_48000000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=48000000& isolated_FCA_D4_OAF_7$cat_start <=49500000,]
OAF_D4_57000000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=57000000& isolated_FCA_D4_OAF_7$cat_start <=58500000,]
OAF_D4_84000000_window <- isolated_FCA_D4_OAF_7[isolated_FCA_D4_OAF_7$cat_end >=84000000& isolated_FCA_D4_OAF_7$cat_start <=85500000,]

# identifying recombination rate category in aardvark
c_130181987_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 130181987, end =131956581))
c_131960489_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 131960489, end =134289177))
c_138643588_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 138643588, end =141129918))
c_141191873_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 141191873, end =143241610))
c_155293310_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 155293310, end =157445703))
c_234042305_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 234042305, end =234996472))
c_188971100_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 188971100, end =190735681))

subsetByOverlaps(OAF_7_granges,c_130181987_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_131960489_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_138643588_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_141191873_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_155293310_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_234042305_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_188971100_AEK11_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr D4
FCA_D4_CHO_5 <- dplyr::filter(FCA_CHO_coords, grepl("D4",Cat))
isolated_FCA_D4_CHO_5 <- dplyr::filter(FCA_D4_CHO_5, grepl("chr5",Sloth))
isolated_FCA_D4_CHO_5 <- data.frame(isolated_FCA_D4_CHO_5)
colnames(isolated_FCA_D4_CHO_5) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_D4_31500000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=31500000& isolated_FCA_D4_CHO_5$cat_start <=33000000,]
CHO_D4_33000000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=33000000& isolated_FCA_D4_CHO_5$cat_start <=34500000,]
CHO_D4_37500000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=37500000& isolated_FCA_D4_CHO_5$cat_start <=39000000,]
CHO_D4_39000000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=39000000& isolated_FCA_D4_CHO_5$cat_start <=40500000,]
CHO_D4_48000000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=48000000& isolated_FCA_D4_CHO_5$cat_start <=49500000,]
CHO_D4_57000000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=57000000& isolated_FCA_D4_CHO_5$cat_start <=58500000,]
CHO_D4_84000000_window <- isolated_FCA_D4_CHO_5[isolated_FCA_D4_CHO_5$cat_end >=84000000& isolated_FCA_D4_CHO_5$cat_start <=85500000,]

# identifying recombination rate category in sloth
c_54688360_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 54688360, end =56297502))
c_56302444_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 56302444, end =57837097))
c_60985158_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 60985158, end =62652576))
c_62652576_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 62652576, end =64161653))
c_73614728_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 73614728, end =75387230))
c_84532631_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 84532631, end =86126215))
c_93232887_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 93232887, end =95090004))

subsetByOverlaps(CHO_5_granges,c_54688360_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_56302444_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_60985158_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_62652576_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_73614728_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_84532631_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_93232887_AEK11_CHO)

###### Ancestral Chromosome 12 (human 11) ############################################## 

# narrowing down to collinear chromosomes
HSA_11_granges <- toGRanges(HSA_chr11_ordered,start=HSA_chr11_ordered$start,end=HSA_chr11_ordered$end)

OAF_4_granges <- toGRanges(OAF_chr4_ordered,start=OAF_chr4_ordered$start,end=OAF_chr4_ordered$end)

CHO_10_granges <- toGRanges(CHO_chr10_ordered,start=CHO_chr10_ordered$start,end=CHO_chr10_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr D1
HSA_11_FCA_D1 <- dplyr::filter(HSA_FCA_coords, grepl("chrD1",Cat))
isolated_HSA_11_FCA_D1 <- dplyr::filter(HSA_11_FCA_D1, grepl("11",Human))
isolated_HSA_11_FCA_D1 <- data.frame(isolated_HSA_11_FCA_D1)
colnames(isolated_HSA_11_FCA_D1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_D1_251559_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=251559& isolated_HSA_11_FCA_D1$cat_start <=1500000,]
HSA_D1_1500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=1500000& isolated_HSA_11_FCA_D1$cat_start <=3000000,]
HSA_D1_24000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=24000000& isolated_HSA_11_FCA_D1$cat_start <=25500000,]
HSA_D1_31500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=31500000& isolated_HSA_11_FCA_D1$cat_start <=33000000,]
HSA_D1_33000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=33000000& isolated_HSA_11_FCA_D1$cat_start <=34500000,]
HSA_D1_36000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=36000000& isolated_HSA_11_FCA_D1$cat_start <=37500000,]
HSA_D1_37500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=37500000& isolated_HSA_11_FCA_D1$cat_start <=39000000,]
HSA_D1_43500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=43500000& isolated_HSA_11_FCA_D1$cat_start <=45000000,]
HSA_D1_45000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=45000000& isolated_HSA_11_FCA_D1$cat_start <=46500000,]
HSA_D1_46500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=46500000& isolated_HSA_11_FCA_D1$cat_start <=48000000,]
HSA_D1_48000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=48000000& isolated_HSA_11_FCA_D1$cat_start <=49500000,]
HSA_D1_52500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=52500000& isolated_HSA_11_FCA_D1$cat_start <=54000000,]
HSA_D1_63000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=63000000& isolated_HSA_11_FCA_D1$cat_start <=64500000,]
HSA_D1_94500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=94500000& isolated_HSA_11_FCA_D1$cat_start <=96000000,]
HSA_D1_102000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=102000000& isolated_HSA_11_FCA_D1$cat_start <=103500000,]

# identifying recombination rate category in human
c_101505062_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 101505062, end =102776455))
c_102954134_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 102954134, end =104636334))
c_127137788_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 127137788, end =128627474))
c_101038219_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 101038219, end =101352199))
c_99593055_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 99593055, end =100989461))
c_96605597_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 96605597, end =98054405))
c_94963329_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 94963329, end =96539673))
c_88119383_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 88119383, end =89698615))
c_86440706_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 86440706, end =87922312))
c_84719915_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 84719915, end =86346006))
c_83156727_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 83156727, end =84697502))
c_78416326_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 78416326, end =80003896))
c_6129745_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 6129745, end =7539230))
c_42000000_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 42000000, end =43644410))
c_57017976_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 57017976, end =59126340))

subsetByOverlaps(HSA_11_granges,c_101505062_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_102954134_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_127137788_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_101038219_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_99593055_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_96605597_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_94963329_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_88119383_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_86440706_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_84719915_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_83156727_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_78416326_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_6129745_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_42000000_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_57017976_AEK12_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr D4
FCA_D1_OAF_4 <- dplyr::filter(FCA_OAF_coords, grepl("D1",Cat))
isolated_FCA_D1_OAF_4 <- dplyr::filter(FCA_D1_OAF_4, grepl("chr4",Aardvark))
isolated_FCA_D1_OAF_4 <- data.frame(isolated_FCA_D1_OAF_4)
colnames(isolated_FCA_D1_OAF_4) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_D1_251559_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=251559& isolated_FCA_D1_OAF_4$cat_start <=1500000,]
OAF_D1_1500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=1500000& isolated_FCA_D1_OAF_4$cat_start <=3000000,]
OAF_D1_24000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=24000000& isolated_FCA_D1_OAF_4$cat_start <=25500000,]
OAF_D1_31500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=31500000& isolated_FCA_D1_OAF_4$cat_start <=33000000,]
OAF_D1_33000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=33000000& isolated_FCA_D1_OAF_4$cat_start <=34500000,]
OAF_D1_36000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=36000000& isolated_FCA_D1_OAF_4$cat_start <=37500000,]
OAF_D1_37500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=37500000& isolated_FCA_D1_OAF_4$cat_start <=39000000,]
OAF_D1_43500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=43500000& isolated_FCA_D1_OAF_4$cat_start <=45000000,]
OAF_D1_45000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=45000000& isolated_FCA_D1_OAF_4$cat_start <=46500000,]
OAF_D1_46500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=46500000& isolated_FCA_D1_OAF_4$cat_start <=48000000,]
OAF_D1_48000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=48000000& isolated_FCA_D1_OAF_4$cat_start <=49500000,]
OAF_D1_52500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=52500000& isolated_FCA_D1_OAF_4$cat_start <=54000000,]
OAF_D1_63000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=63000000& isolated_FCA_D1_OAF_4$cat_start <=64500000,]
OAF_D1_94500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=94500000& isolated_FCA_D1_OAF_4$cat_start <=96000000,]
OAF_D1_102000000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=102000000& isolated_FCA_D1_OAF_4$cat_start <=103500000,]

# identifying recombination rate category in aardvark
c_98967319_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 98967319, end =99706813))
c_99852693_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 99852693, end =101982392))
c_133629801_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 133629801, end =135706082))
c_139844436_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 139844436, end =141408832))
c_97468267_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 97468267, end =97804771))
c_95664452_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 95664452, end =97416338))
c_92036734_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 92036734, end =93963217))
c_90220481_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 90220481, end =92026624))
c_82237227_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 82237227, end =84242227))
c_80587721_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 80587721, end =82050482))
c_78136718_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 78136718, end =80477985))
c_76112546_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 76112546, end =78093242))
c_69391035_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 69391035, end =71627231))
c_2710774_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 2710774, end =4307476))
c_22625268_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 22625268, end =23078879))
c_47200000_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 47200000, end =48839954))
c_55343649_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 55343649, end =56867676))

subsetByOverlaps(OAF_4_granges,c_98967319_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_99852693_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_133629801_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_139844436_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_97468267_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_95664452_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_92036734_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_90220481_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_82237227_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_80587721_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_78136718_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_76112546_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_69391035_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_2710774_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_22625268_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_47200000_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_55343649_AEK12_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr D4
FCA_D1_CHO_10 <- dplyr::filter(FCA_CHO_coords, grepl("D1",Cat))
isolated_FCA_D1_CHO_10 <- dplyr::filter(FCA_D1_CHO_10, grepl("chr10",Sloth))
isolated_FCA_D1_CHO_10 <- data.frame(isolated_FCA_D1_CHO_10)
colnames(isolated_FCA_D1_CHO_10) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_D1_251559_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=251559& isolated_FCA_D1_CHO_10$cat_start <=1500000,]
CHO_D1_1500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=1500000& isolated_FCA_D1_CHO_10$cat_start <=3000000,]
CHO_D1_24000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=24000000& isolated_FCA_D1_CHO_10$cat_start <=25500000,]
CHO_D1_31500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=31500000& isolated_FCA_D1_CHO_10$cat_start <=33000000,]
CHO_D1_33000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=33000000& isolated_FCA_D1_CHO_10$cat_start <=34500000,]
CHO_D1_36000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=36000000& isolated_FCA_D1_CHO_10$cat_start <=37500000,]
CHO_D1_37500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=37500000& isolated_FCA_D1_CHO_10$cat_start <=39000000,]
CHO_D1_43500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=43500000& isolated_FCA_D1_CHO_10$cat_start <=45000000,]
CHO_D1_45000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=45000000& isolated_FCA_D1_CHO_10$cat_start <=46500000,]
CHO_D1_46500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=46500000& isolated_FCA_D1_CHO_10$cat_start <=48000000,]
CHO_D1_48000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=48000000& isolated_FCA_D1_CHO_10$cat_start <=49500000,]
CHO_D1_52500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=52500000& isolated_FCA_D1_CHO_10$cat_start <=54000000,]
CHO_D1_63000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=63000000& isolated_FCA_D1_CHO_10$cat_start <=64500000,]
CHO_D1_94500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=94500000& isolated_FCA_D1_CHO_10$cat_start <=96000000,]
CHO_D1_102000000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=102000000& isolated_FCA_D1_CHO_10$cat_start <=103500000,]

# identifying recombination rate category in sloth
c_86718011_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 86718011, end =88403090))
c_88688680_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 88688680, end =90215189))
c_114063539_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 114063539, end =115478175))
c_86213360_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 86213360, end =86500843))
c_84893517_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 84893517, end =86170759))
c_82178334_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 82178334, end =83433506))
c_80416167_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 80416167, end =82088639))
c_73184134_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 73184134, end =74711341))
c_71572266_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 71572266, end =73021224))
c_69625325_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 69625325, end =71506894))
c_67989486_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 67989486, end =69625325))
c_63073566_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 63073566, end =64722486))
c_45843216_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 45843216, end =47923636))
c_6475302_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 6475302, end =8200000))
c_123955641_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 123955641, end =125662916))

subsetByOverlaps(CHO_10_granges,c_86718011_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_88688680_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_114063539_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_86213360_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_84893517_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_82178334_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_80416167_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_73184134_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_71572266_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_69625325_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_67989486_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_63073566_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_45843216_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_6475302_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_123955641_AEK12_CHO)

# gathering coordinates for high regions between cat and human

# cat chr D1
HSA_11_FCA_D1 <- dplyr::filter(HSA_FCA_coords, grepl("chrD1",Cat))
isolated_HSA_11_FCA_D1 <- dplyr::filter(HSA_11_FCA_D1, grepl("11",Human))
isolated_HSA_11_FCA_D1 <- data.frame(isolated_HSA_11_FCA_D1)
colnames(isolated_HSA_11_FCA_D1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_D1_22500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=22500000& isolated_HSA_11_FCA_D1$cat_start <=24000000,]
HSA_high_D1_79500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$cat_end >=79500000& isolated_HSA_11_FCA_D1$cat_start <=81000000,]

# identifying recombination rate category in human
c_125575261_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 125575261, end =127129313))
c_24471267_AEK12_HSA <- GRanges(seqnames = 'HSA_chr11', ranges = IRanges(start = 24471267, end =26082013))

subsetByOverlaps(HSA_11_granges,c_125575261_AEK12_HSA)
subsetByOverlaps(HSA_11_granges,c_24471267_AEK12_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr D4
OAF_high_D1_22500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=22500000& isolated_FCA_D1_OAF_4$cat_start <=24000000,]
OAF_high_D1_79500000_window <- isolated_FCA_D1_OAF_4[isolated_FCA_D1_OAF_4$cat_end >=79500000& isolated_FCA_D1_OAF_4$cat_start <=81000000,]

# identifying recombination rate category in aardvark
c_130692078_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 130692078, end =133629801))
c_37139154_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 37139154, end =37941098))

subsetByOverlaps(OAF_4_granges,c_130692078_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_37139154_AEK12_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr D4
FCA_D1_CHO_10 <- dplyr::filter(FCA_CHO_coords, grepl("D1",Cat))
isolated_FCA_D1_CHO_10 <- dplyr::filter(FCA_D1_CHO_10, grepl("chr10",Sloth))
isolated_FCA_D1_CHO_10 <- data.frame(isolated_FCA_D1_CHO_10)
colnames(isolated_FCA_D1_CHO_10) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_D1_22500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=22500000& isolated_FCA_D1_CHO_10$cat_start <=24000000,]
CHO_high_D1_79500000_window <- isolated_FCA_D1_CHO_10[isolated_FCA_D1_CHO_10$cat_end >=79500000& isolated_FCA_D1_CHO_10$cat_start <=81000000,]

# identifying recombination rate category in sloth
c_112418680_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 112418680, end =114055937))
c_24592905_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 24592905, end =26529422))

subsetByOverlaps(CHO_10_granges,c_112418680_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_24592905_AEK12_CHO)

###### Ancestral Chromosome 13 (human 10q) ############################################## 

# narrowing down to collinear chromosomes
HSA_10_granges <- toGRanges(HSA_chr10_ordered,start=HSA_chr10_ordered$start,end=HSA_chr10_ordered$end)

OAF_8_granges <- toGRanges(OAF_chr8_ordered,start=OAF_chr8_ordered$start,end=OAF_chr8_ordered$end)

CHO_14_granges <- toGRanges(CHO_chr14_ordered,start=CHO_chr14_ordered$start,end=CHO_chr14_ordered$end)

# gathering coordinates for high regions between cat and human

# cat chr D2
HSA_10_FCA_D2 <- dplyr::filter(HSA_FCA_coords, grepl("chrD2",Cat))
isolated_HSA_10_FCA_D2 <- dplyr::filter(HSA_10_FCA_D2, grepl("10",Human))
isolated_HSA_10_FCA_D2 <- data.frame(isolated_HSA_10_FCA_D2)
colnames(isolated_HSA_10_FCA_D2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_D2_3202397_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=3202397& isolated_HSA_10_FCA_D2$cat_start <=4500000,]
HSA_D2_4500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=4500000& isolated_HSA_10_FCA_D2$cat_start <=6000000,]
HSA_D2_34500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=34500000& isolated_HSA_10_FCA_D2$cat_start <=36000000,]
HSA_D2_51000000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=51000000& isolated_HSA_10_FCA_D2$cat_start <=52500000,]
HSA_D2_63000000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=63000000& isolated_HSA_10_FCA_D2$cat_start <=64500000,]
HSA_D2_69000000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=69000000& isolated_HSA_10_FCA_D2$cat_start <=70500000,]
HSA_D2_70500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=70500000& isolated_HSA_10_FCA_D2$cat_start <=72000000,]
HSA_D2_72000000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=72000000& isolated_HSA_10_FCA_D2$cat_start <=73500000,]
HSA_D2_76500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=76500000& isolated_HSA_10_FCA_D2$cat_start <=78000000,]
HSA_D2_78000000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=78000000& isolated_HSA_10_FCA_D2$cat_start <=79500000,]
HSA_D2_79500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=79500000& isolated_HSA_10_FCA_D2$cat_start <=81000000,]
HSA_D2_85500000_window <- isolated_HSA_10_FCA_D2[isolated_HSA_10_FCA_D2$cat_end >=85500000& isolated_HSA_10_FCA_D2$cat_start <=87000000,]

# identifying recombination rate category in human
c_53127803_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 53127803, end =54527699))
c_51375872_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 51375872, end =52903713))
c_73997599_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 73997599, end =75695148))
c_90500867_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 90500867, end =92243706))
c_104931716_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 104931716, end =106542688))
c_111923271_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 111923271, end =113595226))
c_113595226_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 113595226, end =115300253))
c_115301743_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 115301743, end =116926727))
c_120381341_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 120381341, end =122127772))
c_122159737_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 122159737, end =123768755))
c_123847838_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 123847838, end =125507706))
c_130631264_AEK13_HSA <- GRanges(seqnames = 'HSA_chr10', ranges = IRanges(start = 130631264, end =132658486))

subsetByOverlaps(HSA_10_granges,c_53127803_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_51375872_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_73997599_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_90500867_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_104931716_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_111923271_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_113595226_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_115301743_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_120381341_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_122159737_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_123847838_AEK13_HSA)
subsetByOverlaps(HSA_10_granges,c_130631264_AEK13_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr D2
FCA_D2_OAF_8 <- dplyr::filter(FCA_OAF_coords, grepl("D2",Cat))
isolated_FCA_D2_OAF_8 <- dplyr::filter(FCA_D2_OAF_8, grepl("chr8",Aardvark))
isolated_FCA_D2_OAF_8 <- data.frame(isolated_FCA_D2_OAF_8)
colnames(isolated_FCA_D2_OAF_8) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_D2_3202397_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=3202397& isolated_FCA_D2_OAF_8$cat_start <=4500000,]
OAF_high_D2_4500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=4500000& isolated_FCA_D2_OAF_8$cat_start <=6000000,]
OAF_high_D2_34500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=34500000& isolated_FCA_D2_OAF_8$cat_start <=36000000,]
OAF_high_D2_51000000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=51000000& isolated_FCA_D2_OAF_8$cat_start <=52500000,]
OAF_high_D2_63000000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=63000000& isolated_FCA_D2_OAF_8$cat_start <=64500000,]
OAF_high_D2_69000000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=69000000& isolated_FCA_D2_OAF_8$cat_start <=70500000,]
OAF_high_D2_70500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=70500000& isolated_FCA_D2_OAF_8$cat_start <=72000000,]
OAF_high_D2_72000000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=72000000& isolated_FCA_D2_OAF_8$cat_start <=73500000,]
OAF_high_D2_76500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=76500000& isolated_FCA_D2_OAF_8$cat_start <=78000000,]
OAF_high_D2_78000000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=78000000& isolated_FCA_D2_OAF_8$cat_start <=79500000,]
OAF_high_D2_79500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=79500000& isolated_FCA_D2_OAF_8$cat_start <=81000000,]
OAF_high_D2_85500000_window <- isolated_FCA_D2_OAF_8[isolated_FCA_D2_OAF_8$cat_end >=85500000& isolated_FCA_D2_OAF_8$cat_start <=87000000,]

# identifying recombination rate category in aardvark
c_72908795_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 72908795, end =73885617))
c_74801111_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 74801111, end =76549828))
c_48412656_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 48412656, end =50649385))
c_81904532_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 81904532, end =83715796))
c_95516195_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 95516195, end =97428609))
c_102147442_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 102147442, end =103936731))
c_103941239_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 103941239, end =105512765))
c_105524014_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 105524014, end =106967356))
c_110167360_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 110167360, end =111770329))
c_111901622_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 111901622, end =112608773))
c_112833919_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 112833919, end =112871927))

subsetByOverlaps(OAF_8_granges,c_72908795_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_74801111_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_48412656_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_81904532_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_95516195_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_102147442_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_103941239_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_105524014_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_110167360_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_111901622_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_112833919_AEK13_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr D2
FCA_D2_CHO_14 <- dplyr::filter(FCA_CHO_coords, grepl("D2",Cat))
isolated_FCA_D2_CHO_14 <- dplyr::filter(FCA_D2_CHO_14, grepl("chr14",Sloth))
isolated_FCA_D2_CHO_14 <- data.frame(isolated_FCA_D2_CHO_14)
colnames(isolated_FCA_D2_CHO_14) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_D2_3202397_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=3202397& isolated_FCA_D2_CHO_14$cat_start <=4500000,]
CHO_high_D2_4500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=4500000& isolated_FCA_D2_CHO_14$cat_start <=6000000,]
CHO_high_D2_34500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=34500000& isolated_FCA_D2_CHO_14$cat_start <=36000000,]
CHO_high_D2_51000000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=51000000& isolated_FCA_D2_CHO_14$cat_start <=52500000,]
CHO_high_D2_63000000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=63000000& isolated_FCA_D2_CHO_14$cat_start <=64500000,]
CHO_high_D2_69000000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=69000000& isolated_FCA_D2_CHO_14$cat_start <=70500000,]
CHO_high_D2_70500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=70500000& isolated_FCA_D2_CHO_14$cat_start <=72000000,]
CHO_high_D2_72000000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=72000000& isolated_FCA_D2_CHO_14$cat_start <=73500000,]
CHO_high_D2_76500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=76500000& isolated_FCA_D2_CHO_14$cat_start <=78000000,]
CHO_high_D2_78000000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=78000000& isolated_FCA_D2_CHO_14$cat_start <=79500000,]
CHO_high_D2_79500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=79500000& isolated_FCA_D2_CHO_14$cat_start <=81000000,]
CHO_high_D2_85500000_window <- isolated_FCA_D2_CHO_14[isolated_FCA_D2_CHO_14$cat_end >=85500000& isolated_FCA_D2_CHO_14$cat_start <=87000000,]

# identifying recombination rate category in sloth
c_3557156_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 3557156, end =4768493))
c_5273926_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 5273926, end =6520811))
c_69055226_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 69055226, end =71111923))
c_12840039_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 12840039, end =14603596))
c_25385179_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 25385179, end =27047712))
c_32227131_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 32227131, end =33668140))
c_33672134_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 33672134, end =35468157))
c_35468909_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 35468909, end =37147268))
c_40650763_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 40650763, end =42333942))
c_42376986_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 42376986, end =43839178))
c_43880744_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 43880744, end =45054003))
c_50202222_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 50202222, end =52171805))

subsetByOverlaps(CHO_14_granges,c_3557156_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_5273926_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_69055226_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_12840039_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_25385179_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_32227131_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_33672134_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_35468909_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_40650763_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_42376986_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_43880744_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_50202222_AEK13_CHO)

###### Ancestral Chromosome 14 (human 13) ############################################## 

# narrowing down to collinear chromosomes
HSA_13_granges <- toGRanges(HSA_chr13_ordered,start=HSA_chr13_ordered$start,end=HSA_chr13_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_12_granges <- toGRanges(CHO_chr12_ordered,start=CHO_chr12_ordered$start,end=CHO_chr12_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr A1
HSA_13_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl("chrA1",Cat))
isolated_HSA_13_FCA_A1 <- dplyr::filter(HSA_13_FCA_A1, grepl("13",Human))
isolated_HSA_13_FCA_A1 <- data.frame(isolated_HSA_13_FCA_A1)
colnames(isolated_HSA_13_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A1_12000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=12000000& isolated_HSA_13_FCA_A1$cat_start <=13500000,]
HSA_A1_30000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=30000000& isolated_HSA_13_FCA_A1$cat_start <=31500000,]
HSA_A1_34500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=34500000& isolated_HSA_13_FCA_A1$cat_start <=36000000,]
HSA_A1_37500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=37500000& isolated_HSA_13_FCA_A1$cat_start <=39000000,]
HSA_A1_39000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=39000000& isolated_HSA_13_FCA_A1$cat_start <=40500000,]
HSA_A1_57000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=57000000& isolated_HSA_13_FCA_A1$cat_start <=58500000,]

# identifying recombination rate category in human
c_32822890_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 32822890, end =34469788))
c_53035708_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 53035708, end =54608035))
c_58294019_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 58294019, end =59891430))
c_61649680_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 61649680, end =63051089))
c_63105799_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 63105799, end =64816756))
c_83655960_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 83655960, end =85332929))

subsetByOverlaps(HSA_13_granges,c_32822890_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_53035708_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_58294019_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_61649680_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_63105799_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_83655960_AEK14_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A1
FCA_A1_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("A1",Cat))
isolated_FCA_A1_OAF_1 <- dplyr::filter(FCA_A1_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_A1_OAF_1 <- data.frame(isolated_FCA_A1_OAF_1)
colnames(isolated_FCA_A1_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A1_12000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=12000000& isolated_FCA_A1_OAF_1$cat_start <=13500000,]
OAF_A1_30000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=30000000& isolated_FCA_A1_OAF_1$cat_start <=31500000,]
OAF_A1_34500000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=34500000& isolated_FCA_A1_OAF_1$cat_start <=36000000,]
OAF_A1_37500000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=37500000& isolated_FCA_A1_OAF_1$cat_start <=39000000,]
OAF_A1_39000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=39000000& isolated_FCA_A1_OAF_1$cat_start <=40500000,]
OAF_A1_57000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=57000000& isolated_FCA_A1_OAF_1$cat_start <=58500000,]

# identifying recombination rate category in aardvark
c_70687611_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 70687611, end =70942705))
c_122337839_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 122337839, end =124798723))
c_131049130_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 131049130, end =133808565))
c_136873916_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 136873916, end =137952649))
c_138019096_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 138019096, end =141311239))
c_175171811_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 175171811, end =178305055))

subsetByOverlaps(OAF_1_granges,c_70687611_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_122337839_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_131049130_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_136873916_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_138019096_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_175171811_AEK14_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A1
FCA_A1_CHO_12 <- dplyr::filter(FCA_CHO_coords, grepl("A1",Cat))
isolated_FCA_A1_CHO_12 <- dplyr::filter(FCA_A1_CHO_12, grepl("chr12",Sloth))
isolated_FCA_A1_CHO_12 <- data.frame(isolated_FCA_A1_CHO_12)
colnames(isolated_FCA_A1_CHO_12) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A1_12000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=12000000& isolated_FCA_A1_CHO_12$cat_start <=13500000,]
CHO_A1_30000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=30000000& isolated_FCA_A1_CHO_12$cat_start <=31500000,]
CHO_A1_34500000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=34500000& isolated_FCA_A1_CHO_12$cat_start <=36000000,]
CHO_A1_37500000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=37500000& isolated_FCA_A1_CHO_12$cat_start <=39000000,]
CHO_A1_39000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=39000000& isolated_FCA_A1_CHO_12$cat_start <=40500000,]
CHO_A1_57000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=57000000& isolated_FCA_A1_CHO_12$cat_start <=58500000,]

# identifying recombination rate category in sloth
c_89294070_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 89294070, end =91814191))
c_12393390_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 12393390, end =13988794))
c_17676175_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 17676175, end =19279810))
c_21187966_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 21187966, end =22864445))
c_22907081_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 22907081, end =24619504))
c_44486366_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 44486366, end =46117368))

subsetByOverlaps(CHO_12_granges,c_89294070_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_12393390_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_17676175_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_21187966_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_22907081_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_44486366_AEK14_CHO)

# gathering coordinates for low regions between cat and human

# cat chr A1
HSA_13_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl("chrA1",Cat))
isolated_HSA_13_FCA_A1 <- dplyr::filter(HSA_13_FCA_A1, grepl("13",Human))
isolated_HSA_13_FCA_A1 <- data.frame(isolated_HSA_13_FCA_A1)
colnames(isolated_HSA_13_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_A1_9000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=9000000& isolated_HSA_13_FCA_A1$cat_start <=10500000,]
HSA_high_A1_19500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=19500000& isolated_HSA_13_FCA_A1$cat_start <=21000000,]
HSA_high_A1_24000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=24000000& isolated_HSA_13_FCA_A1$cat_start <=25500000,]
HSA_high_A1_25500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=25500000& isolated_HSA_13_FCA_A1$cat_start <=27000000,]
HSA_high_A1_66000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=66000000& isolated_HSA_13_FCA_A1$cat_start <=67500000,]
HSA_high_A1_73500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$cat_end >=73500000& isolated_HSA_13_FCA_A1$cat_start <=75000000,]

# identifying recombination rate category in human
c_29679150_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 29679150, end =31323977))
c_50521277_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 50521277, end =51996241))
c_45465242_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 45465242, end =46896023))
c_43744254_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 43744254, end =45409221))
c_93963083_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 93963083, end =95725288))
c_102787530_AEK14_HSA <- GRanges(seqnames = 'HSA_chr13', ranges = IRanges(start = 102787530, end =104436915))

subsetByOverlaps(HSA_13_granges,c_29679150_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_50521277_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_45465242_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_43744254_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_93963083_AEK14_HSA)
subsetByOverlaps(HSA_13_granges,c_102787530_AEK14_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr A1
FCA_A1_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("A1",Cat))
isolated_FCA_A1_OAF_1 <- dplyr::filter(FCA_A1_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_A1_OAF_1 <- data.frame(isolated_FCA_A1_OAF_1)
colnames(isolated_FCA_A1_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_A1_9000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=9000000& isolated_FCA_A1_OAF_1$cat_start <=10500000,]
OAF_high_A1_19500000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=19500000& isolated_FCA_A1_OAF_1$cat_start <=21000000,]
OAF_high_A1_24000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=24000000& isolated_FCA_A1_OAF_1$cat_start <=25500000,]
OAF_high_A1_25500000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=25500000& isolated_FCA_A1_OAF_1$cat_start <=27000000,]
OAF_high_A1_66000000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=66000000& isolated_FCA_A1_OAF_1$cat_start <=67500000,]
OAF_high_A1_73500000_window <- isolated_FCA_A1_OAF_1[isolated_FCA_A1_OAF_1$cat_end >=73500000& isolated_FCA_A1_OAF_1$cat_start <=75000000,]

# identifying recombination rate category in aardvark
c_72919016_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 72919016, end =73806296))
c_101538672_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 101538672, end =104442071))
c_111335292_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 111335292, end =113744888))
c_113949016_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 113949016, end =116600556))
c_194945789_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 194945789, end =197734581))
c_209311669_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 209311669, end =212384990))

subsetByOverlaps(OAF_1_granges,c_72919016_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_101538672_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_111335292_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_113949016_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_194945789_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_209311669_AEK14_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr A1
FCA_A1_CHO_12 <- dplyr::filter(FCA_CHO_coords, grepl("A1",Cat))
isolated_FCA_A1_CHO_12 <- dplyr::filter(FCA_A1_CHO_12, grepl("chr12",Sloth))
isolated_FCA_A1_CHO_12 <- data.frame(isolated_FCA_A1_CHO_12)
colnames(isolated_FCA_A1_CHO_12) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_A1_9000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=9000000& isolated_FCA_A1_CHO_12$cat_start <=10500000,]
CHO_high_A1_19500000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=19500000& isolated_FCA_A1_CHO_12$cat_start <=21000000,]
CHO_high_A1_24000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=24000000& isolated_FCA_A1_CHO_12$cat_start <=25500000,]
CHO_high_A1_25500000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=25500000& isolated_FCA_A1_CHO_12$cat_start <=27000000,]
CHO_high_A1_66000000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=66000000& isolated_FCA_A1_CHO_12$cat_start <=67500000,]
CHO_high_A1_73500000_window <- isolated_FCA_A1_CHO_12[isolated_FCA_A1_CHO_12$cat_end >=73500000& isolated_FCA_A1_CHO_12$cat_start <=75000000,]

# identifying recombination rate category in sloth
c_87221742_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 87221742, end =88578747))
c_289707_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 289707, end =1997779))
c_3389413_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 3389413, end =3468364))
c_6479540_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 6479540, end =7777376))
c_6055906_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 6055906, end =6450284))
c_8082256_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 8082256, end =9287687))
c_55187398_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 55187398, end =56950355))
c_64394365_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 64394365, end =66249065))

subsetByOverlaps(CHO_12_granges,c_87221742_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_289707_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_3389413_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_6479540_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_6055906_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_8082256_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_55187398_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_64394365_AEK14_CHO)

###### Ancestral Chromosome 15 (human 8q) ############################################## 

# narrowing down to collinear chromosomes
HSA_8_granges <- toGRanges(HSA_chr8_ordered,start=HSA_chr8_ordered$start,end=HSA_chr8_ordered$end)

OAF_7_granges <- toGRanges(OAF_chr7_ordered,start=OAF_chr7_ordered$start,end=OAF_chr7_ordered$end)

CHO_13_granges <- toGRanges(CHO_chr13_ordered,start=CHO_chr13_ordered$start,end=CHO_chr13_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr F2
HSA_8_FCA_F2 <- dplyr::filter(HSA_FCA_coords, grepl("chrF2",Cat))
isolated_HSA_8_FCA_F2 <- dplyr::filter(HSA_8_FCA_F2, grepl("8",Human))
isolated_HSA_8_FCA_F2 <- data.frame(isolated_HSA_8_FCA_F2)
colnames(isolated_HSA_8_FCA_F2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_F2_28500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=28500000& isolated_HSA_8_FCA_F2$cat_start <=30000000,]
HSA_F2_34500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=34500000& isolated_HSA_8_FCA_F2$cat_start <=36000000,]

# identifying recombination rate category in human
c_79761915_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 79761915, end =81407309))
c_86735883_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 86735883, end =88495168))

subsetByOverlaps(HSA_8_granges,c_79761915_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_86735883_AEK15_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr F2
FCA_F2_OAF_7 <- dplyr::filter(FCA_OAF_coords, grepl("F2",Cat))
isolated_FCA_F2_OAF_7 <- dplyr::filter(FCA_F2_OAF_7, grepl("chr7",Aardvark))
isolated_FCA_F2_OAF_7 <- data.frame(isolated_FCA_F2_OAF_7)
colnames(isolated_FCA_F2_OAF_7) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_F2_28500000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=28500000& isolated_FCA_F2_OAF_7$cat_start <=30000000,]
OAF_F2_34500000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=34500000& isolated_FCA_F2_OAF_7$cat_start <=36000000,]

# identifying recombination rate category in aardvark
c_61793195_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 61793195, end =63974458))
c_52966960_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 52966960, end =55192388))

subsetByOverlaps(OAF_7_granges,c_61793195_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_52966960_AEK15_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr F2
FCA_F2_CHO_13 <- dplyr::filter(FCA_CHO_coords, grepl("F2",Cat))
isolated_FCA_F2_CHO_13 <- dplyr::filter(FCA_F2_CHO_13, grepl("chr13",Sloth))
isolated_FCA_F2_CHO_13 <- data.frame(isolated_FCA_F2_CHO_13)
colnames(isolated_FCA_F2_CHO_13) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_F2_28500000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=28500000& isolated_FCA_F2_CHO_13$cat_start <=30000000,]
CHO_F2_34500000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=34500000& isolated_FCA_F2_CHO_13$cat_start <=36000000,]

# identifying recombination rate category in sloth
c_61569100_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 61569100, end =63192245))
c_55053333_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 55053333, end =56715525))

subsetByOverlaps(CHO_13_granges,c_61569100_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_55053333_AEK15_CHO)

# gathering coordinates for high regions between cat and human

# cat chr F2
HSA_8_FCA_F2 <- dplyr::filter(HSA_FCA_coords, grepl("chrF2",Cat))
isolated_HSA_8_FCA_F2 <- dplyr::filter(HSA_8_FCA_F2, grepl("8",Human))
isolated_HSA_8_FCA_F2 <- data.frame(isolated_HSA_8_FCA_F2)
colnames(isolated_HSA_8_FCA_F2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_F2_9000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=9000000& isolated_HSA_8_FCA_F2$cat_start <=10500000,]
HSA_high_F2_12000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=12000000& isolated_HSA_8_FCA_F2$cat_start <=13500000,]
HSA_high_F2_13500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=13500000& isolated_HSA_8_FCA_F2$cat_start <=15000000,]
HSA_high_F2_70500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=70500000& isolated_HSA_8_FCA_F2$cat_start <=72000000,]
HSA_high_F2_75000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=75000000& isolated_HSA_8_FCA_F2$cat_start <=76500000,]
HSA_high_F2_76500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$cat_end >=76500000& isolated_HSA_8_FCA_F2$cat_start <=78000000,]

# identifying recombination rate category in human
c_56835536_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 56835536, end =58845815))
c_60677901_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 60677901, end =62333691))
c_62357760_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 62357760, end =64207918))
c_128267624_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 128267624, end =130016763))
c_133889547_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 133889547, end =135592219))
c_135640697_AEK15_HSA <- GRanges(seqnames = 'HSA_chr8', ranges = IRanges(start = 135640697, end =137604133))

subsetByOverlaps(HSA_8_granges,c_56835536_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_60677901_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_62357760_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_128267624_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_133889547_AEK15_HSA)
subsetByOverlaps(HSA_8_granges,c_135640697_AEK15_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr F2
FCA_F2_OAF_7 <- dplyr::filter(FCA_OAF_coords, grepl("F2",Cat))
isolated_FCA_F2_OAF_7 <- dplyr::filter(FCA_F2_OAF_7, grepl("chr7",Aardvark))
isolated_FCA_F2_OAF_7 <- data.frame(isolated_FCA_F2_OAF_7)
colnames(isolated_FCA_F2_OAF_7) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_F2_9000000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=9000000& isolated_FCA_F2_OAF_7$cat_start <=10500000,]
OAF_high_F2_12000000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=12000000& isolated_FCA_F2_OAF_7$cat_start <=13500000,]
OAF_high_F2_13500000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=13500000& isolated_FCA_F2_OAF_7$cat_start <=15000000,]
OAF_high_F2_70500000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=70500000& isolated_FCA_F2_OAF_7$cat_start <=72000000,]
OAF_high_F2_75000000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=75000000& isolated_FCA_F2_OAF_7$cat_start <=76500000,]
OAF_high_F2_76500000_window <- isolated_FCA_F2_OAF_7[isolated_FCA_F2_OAF_7$cat_end >=76500000& isolated_FCA_F2_OAF_7$cat_start <=78000000,]

# identifying recombination rate category in aardvark
c_93533537_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 93533537, end =96516375))
c_88004525_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 88004525, end =90456473))
c_85254158_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 85254158, end =87985657))
c_10012493_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 10012493, end =11958190))
c_6248806_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 6248806, end =7678541))
c_4164274_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 4164274, end =6147787))

subsetByOverlaps(OAF_7_granges,c_93533537_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_88004525_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_85254158_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_10012493_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_6248806_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_4164274_AEK15_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr F2
FCA_F2_CHO_13 <- dplyr::filter(FCA_CHO_coords, grepl("F2",Cat))
isolated_FCA_F2_CHO_13 <- dplyr::filter(FCA_F2_CHO_13, grepl("chr13",Sloth))
isolated_FCA_F2_CHO_13 <- data.frame(isolated_FCA_F2_CHO_13)
colnames(isolated_FCA_F2_CHO_13) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_F2_9000000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=9000000& isolated_FCA_F2_CHO_13$cat_start <=10500000,]
CHO_high_F2_12000000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=12000000& isolated_FCA_F2_CHO_13$cat_start <=13500000,]
CHO_high_F2_13500000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=13500000& isolated_FCA_F2_CHO_13$cat_start <=15000000,]
CHO_high_F2_70500000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=70500000& isolated_FCA_F2_CHO_13$cat_start <=72000000,]
CHO_high_F2_75000000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=75000000& isolated_FCA_F2_CHO_13$cat_start <=76500000,]
CHO_high_F2_76500000_window <- isolated_FCA_F2_CHO_13[isolated_FCA_F2_CHO_13$cat_end >=76500000& isolated_FCA_F2_CHO_13$cat_start <=78000000,]

# identifying recombination rate category in sloth
c_83271471_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 83271471, end =84791464))
c_79950238_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 79950238, end =81516566))
c_78236422_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 78236422, end =79908803))
c_14308597_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 14308597, end =15881083))
c_9287893_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 9287893, end =10935803))
c_7420487_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 7420487, end =9225555))

subsetByOverlaps(CHO_13_granges,c_83271471_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_79950238_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_78236422_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_14308597_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_9287893_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_7420487_AEK15_CHO)

###### Ancestral Chromosome 16 (human 17) ############################################## 

# narrowing down to collinear chromosomes
HSA_17_granges <- toGRanges(HSA_chr17_ordered,start=HSA_chr17_ordered$start,end=HSA_chr17_ordered$end)

OAF_8_granges <- toGRanges(OAF_chr8_ordered,start=OAF_chr8_ordered$start,end=OAF_chr8_ordered$end)

CHO_16_granges <- toGRanges(CHO_chr16_ordered,start=CHO_chr16_ordered$start,end=CHO_chr16_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr E1
HSA_17_FCA_E1 <- dplyr::filter(HSA_FCA_coords, grepl("chrE1",Cat))
isolated_HSA_17_FCA_E1 <- dplyr::filter(HSA_17_FCA_E1, grepl("17",Human))
isolated_HSA_17_FCA_E1 <- data.frame(isolated_HSA_17_FCA_E1)
colnames(isolated_HSA_17_FCA_E1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_E1_25081315_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$cat_end >=25081315& isolated_HSA_17_FCA_E1$cat_start <=25500000,]
HSA_E1_25500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$cat_end >=25500000& isolated_HSA_17_FCA_E1$cat_start <=27000000,]
HSA_E1_27000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$cat_end >=27000000& isolated_HSA_17_FCA_E1$cat_start <=28500000,]

# identifying recombination rate category in human
c_60179659_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 60179659, end =60600991))
c_60623447_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 60623447, end =62199394))
c_58340177_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 58340177, end =60002385))
c_62238006_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 62238006, end =62246831))

subsetByOverlaps(HSA_17_granges,c_60179659_AEK16_HSA)
subsetByOverlaps(HSA_17_granges,c_60623447_AEK16_HSA)
subsetByOverlaps(HSA_17_granges,c_58340177_AEK16_HSA)
subsetByOverlaps(HSA_17_granges,c_62238006_AEK16_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr E1
FCA_E1_OAF_8 <- dplyr::filter(FCA_OAF_coords, grepl("E1",Cat))
isolated_FCA_E1_OAF_8 <- dplyr::filter(FCA_E1_OAF_8, grepl("chr8",Aardvark))
isolated_FCA_E1_OAF_8 <- data.frame(isolated_FCA_E1_OAF_8)
colnames(isolated_FCA_E1_OAF_8) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_E1_25081315_window <- isolated_FCA_E1_OAF_8[isolated_FCA_E1_OAF_8$cat_end >=25081315& isolated_FCA_E1_OAF_8$cat_start <=25500000,]
OAF_E1_25500000_window <- isolated_FCA_E1_OAF_8[isolated_FCA_E1_OAF_8$cat_end >=25500000& isolated_FCA_E1_OAF_8$cat_start <=27000000,]
OAF_E1_27000000_window <- isolated_FCA_E1_OAF_8[isolated_FCA_E1_OAF_8$cat_end >=27000000& isolated_FCA_E1_OAF_8$cat_start <=28500000,]

# identifying recombination rate category in aardvark
c_155060671_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 155060671, end =156069524))
c_156082166_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 156082166, end =157917055))
c_157945882_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 157945882, end =159657281))

subsetByOverlaps(OAF_8_granges,c_155060671_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_156082166_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_157945882_AEK16_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr E1
FCA_E1_CHO_16 <- dplyr::filter(FCA_CHO_coords, grepl("E1",Cat))
isolated_FCA_E1_CHO_16 <- dplyr::filter(FCA_E1_CHO_16, grepl("chr16",Sloth))
isolated_FCA_E1_CHO_16 <- data.frame(isolated_FCA_E1_CHO_16)
colnames(isolated_FCA_E1_CHO_16) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_E1_25081315_window <- isolated_FCA_E1_CHO_16[isolated_FCA_E1_CHO_16$cat_end >=25081315& isolated_FCA_E1_CHO_16$cat_start <=25500000,]
CHO_E1_25500000_window <- isolated_FCA_E1_CHO_16[isolated_FCA_E1_CHO_16$cat_end >=25500000& isolated_FCA_E1_CHO_16$cat_start <=27000000,]
CHO_E1_27000000_window <- isolated_FCA_E1_CHO_16[isolated_FCA_E1_CHO_16$cat_end >=27000000& isolated_FCA_E1_CHO_16$cat_start <=28500000,]

# identifying recombination rate category in sloth
c_28402951_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 28402951, end =28971967))
c_28989166_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 28989166, end =30910078))
c_30930862_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 30930862, end =32655540))

subsetByOverlaps(CHO_16_granges,c_28402951_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_28989166_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_30930862_AEK16_CHO)

# gathering coordinates for high regions between cat and human

# cat chr E1
HSA_17_FCA_E1 <- dplyr::filter(HSA_FCA_coords, grepl("chrE1",Cat))
isolated_HSA_17_FCA_E1 <- dplyr::filter(HSA_17_FCA_E1, grepl("17",Human))
isolated_HSA_17_FCA_E1 <- data.frame(isolated_HSA_17_FCA_E1)
colnames(isolated_HSA_17_FCA_E1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_E1_36000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$cat_end >=36000000& isolated_HSA_17_FCA_E1$cat_start <=37500000,]
HSA_high_E1_55500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$cat_end >=55500000& isolated_HSA_17_FCA_E1$cat_start <=57000000,]

# identifying recombination rate category in human
c_47649147_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 47649147, end =49445973))
c_75033874_AEK16_HSA <- GRanges(seqnames = 'HSA_chr17', ranges = IRanges(start = 75033874, end =76906201))

subsetByOverlaps(HSA_17_granges,c_47649147_AEK16_HSA)
subsetByOverlaps(HSA_17_granges,c_75033874_AEK16_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr E1
FCA_E1_OAF_8 <- dplyr::filter(FCA_OAF_coords, grepl("E1",Cat))
isolated_FCA_E1_OAF_8 <- dplyr::filter(FCA_E1_OAF_8, grepl("chr8",Aardvark))
isolated_FCA_E1_OAF_8 <- data.frame(isolated_FCA_E1_OAF_8)
colnames(isolated_FCA_E1_OAF_8) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_E1_36000000_window <- isolated_FCA_E1_OAF_8[isolated_FCA_E1_OAF_8$cat_end >=36000000& isolated_FCA_E1_OAF_8$cat_start <=37500000,]
OAF_high_E1_55500000_window <- isolated_FCA_E1_OAF_8[isolated_FCA_E1_OAF_8$cat_end >=55500000& isolated_FCA_E1_OAF_8$cat_start <=57000000,]

# identifying recombination rate category in aardvark
c_168019667_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 168019667, end =169198008))
c_123970861_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 123970861, end =125725790))

subsetByOverlaps(OAF_8_granges,c_168019667_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_123970861_AEK16_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr E1
FCA_E1_CHO_16 <- dplyr::filter(FCA_CHO_coords, grepl("E1",Cat))
isolated_FCA_E1_CHO_16 <- dplyr::filter(FCA_E1_CHO_16, grepl("chr16",Sloth))
isolated_FCA_E1_CHO_16 <- data.frame(isolated_FCA_E1_CHO_16)
colnames(isolated_FCA_E1_CHO_16) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_E1_36000000_window <- isolated_FCA_E1_CHO_16[isolated_FCA_E1_CHO_16$cat_end >=36000000& isolated_FCA_E1_CHO_16$cat_start <=37500000,]
CHO_high_E1_55500000_window <- isolated_FCA_E1_CHO_16[isolated_FCA_E1_CHO_16$cat_end >=55500000& isolated_FCA_E1_CHO_16$cat_start <=57000000,]

# identifying recombination rate category in sloth
c_40384771_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 40384771, end =41458979))
c_43286177_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 43286177, end =43300657))
c_60341875_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 60341875, end =62583450))

subsetByOverlaps(CHO_16_granges,c_40384771_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_43286177_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_60341875_AEK16_CHO)

###### Ancestral Chromosome 17 (human 18) ############################################## 

# narrowing down to collinear chromosomes
HSA_18_granges <- toGRanges(HSA_chr18_ordered,start=HSA_chr18_ordered$start,end=HSA_chr18_ordered$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_15_granges <- toGRanges(CHO_chr15_ordered,start=CHO_chr15_ordered$start,end=CHO_chr15_ordered$end)

# gathering coordinates for high regions between cat and human

# cat chr D3
FCA_D3_OAF_6 <- dplyr::filter(FCA_OAF_coords, grepl("D3",Cat))
isolated_FCA_D3_OAF_6 <- dplyr::filter(FCA_D3_OAF_6, grepl("chr6",Aardvark))
isolated_FCA_D3_OAF_6 <- data.frame(isolated_FCA_D3_OAF_6)
colnames(isolated_FCA_D3_OAF_6) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

HSA_high_D3_58500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$cat_end >=58500000& isolated_HSA_18_FCA_D3$cat_start <=60000000,]
HSA_high_D3_70500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$cat_end >=70500000& isolated_HSA_18_FCA_D3$cat_start <=72000000,]
HSA_high_D3_79500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$cat_end >=79500000& isolated_HSA_18_FCA_D3$cat_start <=81000000,]

# identifying recombination rate category in human
c_37457430_AEK17_HSA <- GRanges(seqnames = 'HSA_chr18', ranges = IRanges(start = 37457430, end =39100841))
c_51193573_AEK17_HSA <- GRanges(seqnames = 'HSA_chr18', ranges = IRanges(start = 51193573, end =52858295))
c_61628938_AEK17_HSA <- GRanges(seqnames = 'HSA_chr18', ranges = IRanges(start = 61628938, end =63367167))

subsetByOverlaps(HSA_18_granges,c_37457430_AEK17_HSA)
subsetByOverlaps(HSA_18_granges,c_51193573_AEK17_HSA)
subsetByOverlaps(HSA_18_granges,c_61628938_AEK17_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr D3
FCA_D3_OAF_6 <- dplyr::filter(FCA_OAF_coords, grepl("D3",Cat))
isolated_FCA_D3_OAF_6 <- dplyr::filter(FCA_D3_OAF_6, grepl("chr6",Aardvark))
isolated_FCA_D3_OAF_6 <- data.frame(isolated_FCA_D3_OAF_6)
colnames(isolated_FCA_D3_OAF_6) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_D3_58500000_window <- isolated_FCA_D3_OAF_6[isolated_FCA_D3_OAF_6$cat_end >=58500000& isolated_FCA_D3_OAF_6$cat_start <=60000000,]
OAF_high_D3_70500000_window <- isolated_FCA_D3_OAF_6[isolated_FCA_D3_OAF_6$cat_end >=70500000& isolated_FCA_D3_OAF_6$cat_start <=72000000,]
OAF_high_D3_79500000_window <- isolated_FCA_D3_OAF_6[isolated_FCA_D3_OAF_6$cat_end >=79500000& isolated_FCA_D3_OAF_6$cat_start <=81000000,]

# identifying recombination rate category in aardvark
c_45727892_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 45727892, end =47997660))
c_28783089_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 28783089, end =30726342))
c_16928787_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 16928787, end =18911305))

subsetByOverlaps(OAF_6_granges,c_45727892_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_28783089_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_16928787_AEK17_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr D3
FCA_D3_CHO_15 <- dplyr::filter(FCA_CHO_coords, grepl("D3",Cat))
isolated_FCA_D3_CHO_15 <- dplyr::filter(FCA_D3_CHO_15, grepl("chr15",Sloth))
isolated_FCA_D3_CHO_15 <- data.frame(isolated_FCA_D3_CHO_15)
colnames(isolated_FCA_D3_CHO_15) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_D3_58500000_window <- isolated_FCA_D3_CHO_15[isolated_FCA_D3_CHO_15$cat_end >=58500000& isolated_FCA_D3_CHO_15$cat_start <=60000000,]
CHO_high_D3_70500000_window <- isolated_FCA_D3_CHO_15[isolated_FCA_D3_CHO_15$cat_end >=70500000& isolated_FCA_D3_CHO_15$cat_start <=72000000,]
CHO_high_D3_79500000_window <- isolated_FCA_D3_CHO_15[isolated_FCA_D3_CHO_15$cat_end >=79500000& isolated_FCA_D3_CHO_15$cat_start <=81000000,]

# identifying recombination rate category in sloth
c_41247146_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 41247146, end =42844365))
c_27500602_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 27500602, end =29113442))
c_17076922_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 17076922, end =18853334))

subsetByOverlaps(CHO_15_granges,c_41247146_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_27500602_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_17076922_AEK17_CHO)

###### Ancestral Chromosome 18 (human 19/16) ############################################## 

# narrowing down to collinear chromosomes
HSA_19_16 <- rbind(HSA_chr19_ordered,HSA_chr16_ordered)

HSA_19_16_granges <- toGRanges(HSA_19_16,start=HSA_19_16$start,end=HSA_19_16$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_2_18 <- rbind(CHO_chr2_ordered,CHO_chr18_ordered)

CHO_2_18_granges <- toGRanges(CHO_2_18,start=CHO_2_18$start,end=CHO_2_18$end)

# gathering coordinates for low regions between cat and human

# cat chr E2
HSA_16_19_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl("chrE2",Cat))
isolated_HSA_16_19_FCA_E2 <- dplyr::filter(HSA_16_19_FCA_E2, grepl("16|19",Human))
isolated_HSA_16_19_FCA_E2 <- data.frame(isolated_HSA_16_19_FCA_E2)
colnames(isolated_HSA_16_19_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_E2_24000000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=24000000& isolated_HSA_16_19_FCA_E2$cat_start <=25500000,]
HSA_E2_25500000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=25500000& isolated_HSA_16_19_FCA_E2$cat_start <=27000000,]
HSA_E2_27000000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=27000000& isolated_HSA_16_19_FCA_E2$cat_start <=28500000,]
HSA_E2_40500000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=40500000& isolated_HSA_16_19_FCA_E2$cat_start <=42000000,]

# identifying recombination rate category in human
c_46602646_AEK18_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 46602646, end =47258775))
c_28239085_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 28239085, end =28724478))
c_47260236_AEK18_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 47260236, end =48902696))
c_48905394_AEK18_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 48905394, end =50556407))
c_64633621_AEK18_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 64633621, end =66256290))

subsetByOverlaps(HSA_19_16_granges,c_46602646_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_28239085_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_47260236_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_48905394_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_64633621_AEK18_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr E2
FCA_E2_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("E2",Cat))
isolated_FCA_E2_OAF_1 <- dplyr::filter(FCA_E2_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_E2_OAF_1 <- data.frame(isolated_FCA_E2_OAF_1)
colnames(isolated_FCA_E2_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_E2_24000000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=24000000& isolated_FCA_E2_OAF_1$cat_start <=25500000,]
OAF_E2_25500000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=25500000& isolated_FCA_E2_OAF_1$cat_start <=27000000,]
OAF_E2_27000000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=27000000& isolated_FCA_E2_OAF_1$cat_start <=28500000,]
OAF_E2_40500000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=40500000& isolated_FCA_E2_OAF_1$cat_start <=42000000,]

# identifying recombination rate category in aardvark
c_29581481_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 29581481, end =30934142))
c_30995851_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 30995851, end =32930773))
c_32938676_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 32938676, end =35044207))
c_48391701_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 48391701, end =49978214))

subsetByOverlaps(OAF_1_granges,c_29581481_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_30995851_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_32938676_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_48391701_AEK18_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr E2
FCA_E2_CHO_2_18 <- dplyr::filter(FCA_CHO_coords, grepl("E2",Cat))
isolated_FCA_E2_CHO_2_18 <- dplyr::filter(FCA_E2_CHO_2_18, grepl("chr2|chr18",Sloth))
isolated_FCA_E2_CHO_2_18 <- data.frame(isolated_FCA_E2_CHO_2_18)
colnames(isolated_FCA_E2_CHO_2_18) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_E2_24000000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=24000000& isolated_FCA_E2_CHO_2_18$cat_start <=25500000,]
CHO_E2_25500000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=25500000& isolated_FCA_E2_CHO_2_18$cat_start <=27000000,]
CHO_E2_27000000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=27000000& isolated_FCA_E2_CHO_2_18$cat_start <=28500000,]
CHO_E2_40500000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=40500000& isolated_FCA_E2_CHO_2_18$cat_start <=42000000,]

# identifying recombination rate category in sloth
c_1140840_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 1140840, end =2484658))
c_2485839_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 2485839, end =4380080))
c_4385492_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 4385492, end =5741828))
c_19107872_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 19107872, end =20639877))

subsetByOverlaps(CHO_2_18_granges,c_1140840_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_2485839_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_4385492_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_19107872_AEK18_CHO)

# gathering coordinates for high regions between cat and human

# cat chr E2
HSA_16_19_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl("chrE2",Cat))
isolated_HSA_16_19_FCA_E2 <- dplyr::filter(HSA_16_19_FCA_E2, grepl("16|19",Human))
isolated_HSA_16_19_FCA_E2 <- data.frame(isolated_HSA_16_19_FCA_E2)
colnames(isolated_HSA_16_19_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_E2_9000000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=9000000& isolated_HSA_16_19_FCA_E2$cat_start <=10500000,]
HSA_high_E2_10500000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=10500000& isolated_HSA_16_19_FCA_E2$cat_start <=12000000,]
HSA_high_E2_18000000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=18000000& isolated_HSA_16_19_FCA_E2$cat_start <=19500000,]
HSA_high_E2_19500000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=19500000& isolated_HSA_16_19_FCA_E2$cat_start <=21000000,]
HSA_high_E2_21000000_window <- isolated_HSA_16_19_FCA_E2[isolated_HSA_16_19_FCA_E2$cat_end >=21000000& isolated_HSA_16_19_FCA_E2$cat_start <=22500000,]

# identifying recombination rate category in human
c_46600635_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 46600635, end =48617432))
c_44386545_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 44386545, end =46527081))
c_33546385_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 33546385, end =35459580))
c_31723311_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 31723311, end =33526022))
c_30059483_AEK18_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 30059483, end =31717843))

subsetByOverlaps(HSA_19_16_granges,c_46600635_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_44386545_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_33546385_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_31723311_AEK18_HSA)
subsetByOverlaps(HSA_19_16_granges,c_30059483_AEK18_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr E2
FCA_E2_OAF_1 <- dplyr::filter(FCA_OAF_coords, grepl("E2",Cat))
isolated_FCA_E2_OAF_1 <- dplyr::filter(FCA_E2_OAF_1, grepl("chr1",Aardvark))
isolated_FCA_E2_OAF_1 <- data.frame(isolated_FCA_E2_OAF_1)
colnames(isolated_FCA_E2_OAF_1) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_E2_9000000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=9000000& isolated_FCA_E2_OAF_1$cat_start <=10500000,]
OAF_high_E2_10500000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=10500000& isolated_FCA_E2_OAF_1$cat_start <=12000000,]
OAF_high_E2_18000000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=18000000& isolated_FCA_E2_OAF_1$cat_start <=19500000,]
OAF_high_E2_19500000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=19500000& isolated_FCA_E2_OAF_1$cat_start <=21000000,]
OAF_high_E2_21000000_window <- isolated_FCA_E2_OAF_1[isolated_FCA_E2_OAF_1$cat_end >=21000000& isolated_FCA_E2_OAF_1$cat_start <=22500000,]

# identifying recombination rate category in aardvark
c_5597398_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 5597398, end =7848124))
c_7991500_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 7991500, end =9569195))
c_15285296_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 15285296, end =15574743))
c_20480541_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 20480541, end =22470313))
c_22504368_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 22504368, end =25064481))
c_25064481_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 25064481, end =27459873))

subsetByOverlaps(OAF_1_granges,c_5597398_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_7991500_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_15285296_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_20480541_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_22504368_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_25064481_AEK18_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr E2
FCA_E2_CHO_2_18 <- dplyr::filter(FCA_CHO_coords, grepl("E2",Cat))
isolated_FCA_E2_CHO_2_18 <- dplyr::filter(FCA_E2_CHO_2_18, grepl("chr2|chr18",Sloth))
isolated_FCA_E2_CHO_2_18 <- data.frame(isolated_FCA_E2_CHO_2_18)
colnames(isolated_FCA_E2_CHO_2_18) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_E2_9000000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=9000000& isolated_FCA_E2_CHO_2_18$cat_start <=10500000,]
CHO_high_E2_10500000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=10500000& isolated_FCA_E2_CHO_2_18$cat_start <=12000000,]
CHO_high_E2_18000000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=18000000& isolated_FCA_E2_CHO_2_18$cat_start <=19500000,]
CHO_high_E2_19500000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=19500000& isolated_FCA_E2_CHO_2_18$cat_start <=21000000,]
CHO_high_E2_21000000_window <- isolated_FCA_E2_CHO_2_18[isolated_FCA_E2_CHO_2_18$cat_end >=21000000& isolated_FCA_E2_CHO_2_18$cat_start <=22500000,]

# identifying recombination rate category in sloth
c_7433888_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 7433888, end =9030349))
c_9194201_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 9194201, end =10399615))
c_18361973_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 18361973, end =20199257))
c_20220057_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 20220057, end =21933315))
c_21933315_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 21933315, end =23504912))

subsetByOverlaps(CHO_2_18_granges,c_7433888_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_9194201_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_18361973_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_20220057_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_21933315_AEK18_CHO)

###### Ancestral Chromosome 19 (human 20) ############################################## 

# narrowing down to collinear chromosomes
HSA_20_granges <- toGRanges(HSA_chr20_ordered,start=HSA_chr20_ordered$start,end=HSA_chr20_ordered$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_22_granges <- toGRanges(CHO_chr22_ordered,start=CHO_chr22_ordered$start,end=CHO_chr22_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr A3
HSA_20_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl("chrA3",Cat))
isolated_HSA_20_FCA_A3 <- dplyr::filter(HSA_20_FCA_A3, grepl("20",Human))
isolated_HSA_20_FCA_A3 <- data.frame(isolated_HSA_20_FCA_A3)
colnames(isolated_HSA_20_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A3_22500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$cat_end >=22500000& isolated_HSA_20_FCA_A3$cat_start <=24000000,]

# identifying recombination rate category in human
c_35226714_AEK19_HSA <- GRanges(seqnames = 'HSA_chr20', ranges = IRanges(start = 35226714, end =36917115))

subsetByOverlaps(HSA_20_granges,c_35226714_AEK19_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr A3
FCA_A3_OAF_2 <- dplyr::filter(FCA_OAF_coords, grepl("A3",Cat))
isolated_FCA_A3_OAF_2 <- dplyr::filter(FCA_A3_OAF_2, grepl("chr2",Aardvark))
isolated_FCA_A3_OAF_2 <- data.frame(isolated_FCA_A3_OAF_2)
colnames(isolated_FCA_A3_OAF_2) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_A3_22500000_window <- isolated_FCA_A3_OAF_2[isolated_FCA_A3_OAF_2$cat_end >=22500000& isolated_FCA_A3_OAF_2$cat_start <=24000000,]

# identifying recombination rate category in aardvark
c_21875680_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 21875680, end =23521526))

subsetByOverlaps(OAF_2_granges,c_21875680_AEK19_OAF)

# gathering coordinates for low regions between cat and sloth

# cat chr A3
FCA_A3_CHO_22 <- dplyr::filter(FCA_CHO_coords, grepl("A3",Cat))
isolated_FCA_A3_CHO_22 <- dplyr::filter(FCA_A3_CHO_22, grepl("chr22",Sloth))
isolated_FCA_A3_CHO_22 <- data.frame(isolated_FCA_A3_CHO_22)
colnames(isolated_FCA_A3_CHO_22) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_A3_22500000_window <- isolated_FCA_A3_CHO_22[isolated_FCA_A3_CHO_22$cat_end >=22500000& isolated_FCA_A3_CHO_22$cat_start <=24000000,]

# identifying recombination rate category in sloth
c_31042133_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 31042133, end =32800912))

subsetByOverlaps(CHO_22_granges,c_31042133_AEK19_CHO)

###### Ancestral Chromosome 20 (human 7/16) ############################################## 

# narrowing down to collinear chromosomes
HSA_7_16 <- rbind(HSA_chr7_ordered,HSA_chr16_ordered)

HSA_7_16_granges <- toGRanges(HSA_7_16,start=HSA_7_16$start,end=HSA_7_16$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_21_granges <- toGRanges(CHO_chr21_ordered,start=CHO_chr21_ordered$start,end=CHO_chr21_ordered$end)

# gathering coordinates for high regions between cat and human

# cat chr E3
HSA_7_16_FCA_E3 <- dplyr::filter(HSA_FCA_coords, grepl("chrE3",Cat))
isolated_HSA_7_16_FCA_E3 <- dplyr::filter(HSA_7_16_FCA_E3, grepl("7|16",Human))
isolated_HSA_7_16_FCA_E3 <- data.frame(isolated_HSA_7_16_FCA_E3)
colnames(isolated_HSA_7_16_FCA_E3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_E3_1500000_window <- isolated_HSA_7_16_FCA_E3[isolated_HSA_7_16_FCA_E3$cat_end >=1500000& isolated_HSA_7_16_FCA_E3$cat_start <=3000000,]
HSA_E3_3000000_window <- isolated_HSA_7_16_FCA_E3[isolated_HSA_7_16_FCA_E3$cat_end >=3000000& isolated_HSA_7_16_FCA_E3$cat_start <=4500000,]
HSA_E3_22500000_window <- isolated_HSA_7_16_FCA_E3[isolated_HSA_7_16_FCA_E3$cat_end >=22500000& isolated_HSA_7_16_FCA_E3$cat_start <=24000000,]
HSA_E3_30000000_window <- isolated_HSA_7_16_FCA_E3[isolated_HSA_7_16_FCA_E3$cat_end >=30000000& isolated_HSA_7_16_FCA_E3$cat_start <=31500000,]

# identifying recombination rate category in human
c_1703056_AEK20_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 1703056, end =3498129))
c_3526552_AEK20_HSA <- GRanges(seqnames = 'HSA_chr7', ranges = IRanges(start = 3526552, end =5725494))
c_21597090_AEK20_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 21597090, end =23724417))
c_11750542_AEK20_HSA <- GRanges(seqnames = 'HSA_chr16', ranges = IRanges(start = 11750542, end =13509282))

subsetByOverlaps(HSA_7_16_granges,c_1703056_AEK20_HSA)
subsetByOverlaps(HSA_7_16_granges,c_3526552_AEK20_HSA)
subsetByOverlaps(HSA_7_16_granges,c_21597090_AEK20_HSA)
subsetByOverlaps(HSA_7_16_granges,c_11750542_AEK20_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr E3
FCA_E3_OAF_6 <- dplyr::filter(FCA_OAF_coords, grepl("E3",Cat))
isolated_FCA_E3_OAF_6 <- dplyr::filter(FCA_E3_OAF_6, grepl("chr6",Aardvark))
isolated_FCA_E3_OAF_6 <- data.frame(isolated_FCA_E3_OAF_6)
colnames(isolated_FCA_E3_OAF_6) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_E3_1500000_window <- isolated_FCA_E3_OAF_6[isolated_FCA_E3_OAF_6$cat_end >=1500000& isolated_FCA_E3_OAF_6$cat_start <=3000000,]
OAF_high_E3_3000000_window <- isolated_FCA_E3_OAF_6[isolated_FCA_E3_OAF_6$cat_end >=3000000& isolated_FCA_E3_OAF_6$cat_start <=4500000,]
OAF_high_E3_22500000_window <- isolated_FCA_E3_OAF_6[isolated_FCA_E3_OAF_6$cat_end >=22500000& isolated_FCA_E3_OAF_6$cat_start <=24000000,]
OAF_high_E3_30000000_window <- isolated_FCA_E3_OAF_6[isolated_FCA_E3_OAF_6$cat_end >=30000000& isolated_FCA_E3_OAF_6$cat_start <=31500000,]

# identifying recombination rate category in aardvark
c_257652898_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 257652898, end =258966127))
c_259158850_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 259158850, end =259715055))
c_280448033_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 280448033, end =283016064))
c_285842393_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 285842393, end =287427775))

subsetByOverlaps(OAF_6_granges,c_257652898_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_259158850_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_280448033_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_285842393_AEK20_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr E3
FCA_E3_CHO_21 <- dplyr::filter(FCA_CHO_coords, grepl("E3",Cat))
isolated_FCA_E3_CHO_21 <- dplyr::filter(FCA_E3_CHO_21, grepl("chr21",Sloth))
isolated_FCA_E3_CHO_21 <- data.frame(isolated_FCA_E3_CHO_21)
colnames(isolated_FCA_E3_CHO_21) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_E3_1500000_window <- isolated_FCA_E3_CHO_21[isolated_FCA_E3_CHO_21$cat_end >=1500000& isolated_FCA_E3_CHO_21$cat_start <=3000000,]
CHO_high_E3_3000000_window <- isolated_FCA_E3_CHO_21[isolated_FCA_E3_CHO_21$cat_end >=3000000& isolated_FCA_E3_CHO_21$cat_start <=4500000,]
CHO_high_E3_22500000_window <- isolated_FCA_E3_CHO_21[isolated_FCA_E3_CHO_21$cat_end >=22500000& isolated_FCA_E3_CHO_21$cat_start <=24000000,]
CHO_high_E3_30000000_window <- isolated_FCA_E3_CHO_21[isolated_FCA_E3_CHO_21$cat_end >=30000000& isolated_FCA_E3_CHO_21$cat_start <=31500000,]

# identifying recombination rate category in sloth
c_21447691_AEK19_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 21447691, end =22860370))
c_19948211_AEK19_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 19948211, end =21391931))
c_1814692_AEK19_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 1814692, end =3700896))
c_33500174_AEK19_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 33500174, end =35149728))

subsetByOverlaps(CHO_21_granges,c_21447691_AEK19_CHO)
subsetByOverlaps(CHO_21_granges,c_19948211_AEK19_CHO)
subsetByOverlaps(CHO_21_granges,c_1814692_AEK19_CHO)
subsetByOverlaps(CHO_21_granges,c_33500174_AEK19_CHO)

###### Ancestral Chromosome 22 (human 19p) ############################################## 

# narrowing down to collinear chromosomes
HSA_19_granges <- toGRanges(HSA_chr19_ordered,start=HSA_chr19_ordered$start,end=HSA_chr19_ordered$end)

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end)

CHO_24_granges <- toGRanges(CHO_chr24_ordered,start=CHO_chr24_ordered$start,end=CHO_chr24_ordered$end)

# gathering coordinates for high regions between cat and human

# cat chr A2
HSA_19_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl("chrA2",Cat))
isolated_HSA_19_FCA_A2 <- dplyr::filter(HSA_19_FCA_A2, grepl("19",Human))
isolated_HSA_19_FCA_A2 <- data.frame(isolated_HSA_19_FCA_A2)
colnames(isolated_HSA_19_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_A2_7500000_window <- isolated_HSA_19_FCA_A2[isolated_HSA_19_FCA_A2$cat_end >=7500000& isolated_HSA_19_FCA_A2$cat_start <=9000000,]

# identifying recombination rate category in human
c_9935977_AEK22_HSA <- GRanges(seqnames = 'HSA_chr19', ranges = IRanges(start = 9935977, end =12715776))

subsetByOverlaps(HSA_19_granges,c_9935977_AEK22_HSA)

# gathering coordinates for high regions between cat and aardvark

# cat chr A2
FCA_A2_OAF_3 <- dplyr::filter(FCA_OAF_coords, grepl("A2",Cat))
isolated_FCA_A2_OAF_3 <- dplyr::filter(FCA_A2_OAF_3, grepl("chr3",Aardvark))
isolated_FCA_A2_OAF_3 <- data.frame(isolated_FCA_A2_OAF_3)
colnames(isolated_FCA_A2_OAF_3) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_A2_7500000_window <- isolated_FCA_A2_OAF_3[isolated_FCA_A2_OAF_3$cat_end >=7500000& isolated_FCA_A2_OAF_3$cat_start <=9000000,]

# identifying recombination rate category in aardvark
c_535236340_AEK22_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 535236340, end =537359975))

subsetByOverlaps(OAF_3_granges,c_535236340_AEK22_OAF)

# gathering coordinates for high regions between cat and sloth

# cat chr A2
FCA_A2_CHO_24 <- dplyr::filter(FCA_CHO_coords, grepl("A2",Cat))
isolated_FCA_A2_CHO_24 <- dplyr::filter(FCA_A2_CHO_24, grepl("chr24",Sloth))
isolated_FCA_A2_CHO_24 <- data.frame(isolated_FCA_A2_CHO_24)
colnames(isolated_FCA_A2_CHO_24) <- c("cat_start","cat_end","sloth_start","sloth_end","length_1","length_2","percent_identity","cat_chr","sloth_chr")

CHO_high_A2_7500000_window <- isolated_FCA_A2_CHO_24[isolated_FCA_A2_CHO_24$cat_end >=7500000& isolated_FCA_A2_CHO_24$cat_start <=9000000,]

# identifying recombination rate category in sloth
c_20335329_AEK22_CHO <- GRanges(seqnames = 'CHO_chr24', ranges = IRanges(start = 20335329, end =21926927))

subsetByOverlaps(CHO_24_granges,c_20335329_AEK22_CHO)

###### Ancestral Chromosome 23 (human X) ############################################## 

# narrowing down to collinear chromosomes
HSA_X_granges <- toGRanges(HSA_chrX_ordered,start=HSA_chrX_ordered$start,end=HSA_chrX_ordered$end)

OAF_X_granges <- toGRanges(OAF_chrX_ordered,start=OAF_chrX_ordered$start,end=OAF_chrX_ordered$end)

CHO_X_granges <- toGRanges(CHO_chrX_ordered,start=CHO_chrX_ordered$start,end=CHO_chrX_ordered$end)

# gathering coordinates for low regions between cat and human

# cat chr X
HSA_X_FCA_X <- dplyr::filter(HSA_FCA_coords, grepl("chrX",Cat))
isolated_HSA_X_FCA_X <- dplyr::filter(HSA_X_FCA_X, grepl("X",Human))
isolated_HSA_X_FCA_X <- data.frame(isolated_HSA_X_FCA_X)
colnames(isolated_HSA_X_FCA_X) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_X_42000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=42000000& isolated_HSA_X_FCA_X$cat_start <=43500000,]
HSA_X_45000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=45000000& isolated_HSA_X_FCA_X$cat_start <=46500000,]
HSA_X_54000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=54000000& isolated_HSA_X_FCA_X$cat_start <=55500000,]
HSA_X_75000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=75000000& isolated_HSA_X_FCA_X$cat_start <=76500000,]
HSA_X_88500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=88500000& isolated_HSA_X_FCA_X$cat_start <=90000000,]
HSA_X_90000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=90000000& isolated_HSA_X_FCA_X$cat_start <=91500000,]
HSA_X_105000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=105000000& isolated_HSA_X_FCA_X$cat_start <=106500000,]
HSA_X_106500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=106500000& isolated_HSA_X_FCA_X$cat_start <=108000000,]
HSA_X_108000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=108000000& isolated_HSA_X_FCA_X$cat_start <=109500000,]
HSA_X_109500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=109500000& isolated_HSA_X_FCA_X$cat_start <=111000000,]

# identifying recombination rate category in human
c_48058400_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 48058400, end =50158537))
c_51867726_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 51867726, end =53715047))
c_66913833_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 66913833, end =68274928))
c_95635250_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 95635250, end =96996996))
c_108724999_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 108724999, end =110532723))
c_110552695_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 110552695, end =112248727))
c_128267691_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 128267691, end =129653696))
c_129653696_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 129653696, end =131361303))
c_131361303_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 131361303, end =133249901))
c_133265131_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 133265131, end =134934734))

subsetByOverlaps(HSA_X_granges,c_48058400_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_51867726_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_66913833_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_95635250_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_108724999_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_110552695_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_128267691_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_129653696_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_131361303_AEKX_HSA)
subsetByOverlaps(HSA_X_granges,c_133265131_AEKX_HSA)

# gathering coordinates for low regions between cat and aardvark

## NOTE: initial X chromosome of aardvark was flipped which is reflected in the original recombination map. Therefore, the following code and coordinates below reflects the initial OAF's X 
# End of script shows code to denote the coordinates of the syntenic regions in the inverted aardvark's X chromosome 

# cat chr X
FCA_X_OAF_X <- dplyr::filter(FCA_OAF_coords, grepl("X",Cat))
isolated_FCA_X_OAF_X <- dplyr::filter(FCA_X_OAF_X, grepl("chrX",Aardvark))
isolated_FCA_X_OAF_X <- data.frame(isolated_FCA_X_OAF_X)
colnames(isolated_FCA_X_OAF_X) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_X_42000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=42000000& isolated_FCA_X_OAF_X$cat_start <=43500000,]
OAF_X_45000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=45000000& isolated_FCA_X_OAF_X$cat_start <=46500000,]
OAF_X_54000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=54000000& isolated_FCA_X_OAF_X$cat_start <=55500000,]
OAF_X_75000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=75000000& isolated_FCA_X_OAF_X$cat_start <=76500000,]
OAF_X_88500000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=88500000& isolated_FCA_X_OAF_X$cat_start <=90000000,]
OAF_X_90000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=90000000& isolated_FCA_X_OAF_X$cat_start <=91500000,]
OAF_X_105000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=105000000& isolated_FCA_X_OAF_X$cat_start <=106500000,]
OAF_X_106500000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=106500000& isolated_FCA_X_OAF_X$cat_start <=108000000,]
OAF_X_108000000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=108000000& isolated_FCA_X_OAF_X$cat_start <=109500000,]
OAF_X_109500000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=109500000& isolated_FCA_X_OAF_X$cat_start <=111000000,]

# identifying recombination rate category in aardvark
c_97585232_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 97585232, end =99786332))
c_94664233_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 94664233, end =96007842))
c_85937211_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 85937211, end =86474988))
c_50513159_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 50513159, end =51986211))
c_37012838_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 37012838, end =38735321))
c_34920968_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 34920968, end =36924201))
c_20359529_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 20359529, end =21843803))
c_18378818_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 18378818, end =20351708))
c_16572716_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 16572716, end =18378818))
c_14890260_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 14890260, end =16560467))

subsetByOverlaps(OAF_X_granges,c_97585232_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_94664233_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_85937211_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_50513159_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_37012838_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_34920968_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_20359529_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_18378818_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_16572716_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_14890260_AEKX_OAF)

# gathering coordinates for high regions between cat and human

# cat chr X
HSA_X_FCA_X <- dplyr::filter(HSA_FCA_coords, grepl("chrX",Cat))
isolated_HSA_X_FCA_X <- dplyr::filter(HSA_X_FCA_X, grepl("X",Human))
isolated_HSA_X_FCA_X <- data.frame(isolated_HSA_X_FCA_X)
colnames(isolated_HSA_X_FCA_X) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

HSA_high_X_112500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$cat_end >=112500000& isolated_HSA_X_FCA_X$cat_start <=114000000,]

# identifying recombination rate category in human
c_137012103_AEKX_HSA <- GRanges(seqnames = 'HSA_chrX', ranges = IRanges(start = 137012103, end =139132871))

subsetByOverlaps(HSA_X_granges,c_137012103_AEKX_HSA)

# gathering coordinates for low regions between cat and aardvark

# cat chr X
FCA_X_OAF_X <- dplyr::filter(FCA_OAF_coords, grepl("X",Cat))
isolated_FCA_X_OAF_X <- dplyr::filter(FCA_X_OAF_X, grepl("chrX",Aardvark))
isolated_FCA_X_OAF_X <- data.frame(isolated_FCA_X_OAF_X)
colnames(isolated_FCA_X_OAF_X) <- c("cat_start","cat_end","aardvark_start","aardvark_end","length_3","length_2","percent_identity","cat_chr","aardvark_chr")

OAF_high_X_112500000_window <- isolated_FCA_X_OAF_X[isolated_FCA_X_OAF_X$cat_end >=112500000& isolated_FCA_X_OAF_X$cat_start <=114000000,]

# identifying recombination rate category in aardvark
c_11537093_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 11537093, end =13303519))

subsetByOverlaps(OAF_X_granges,c_11537093_AEKX_OAF)

#######################################################################################

#### Script to decipher the coordinates of the collinear regions in the inverted aardvark X chromosome

# aardvark self
self_X_OAF_coords <- read_tsv("self_X_OAF_output.coords")
self_X_OAF_coords <- self_X_OAF_coords %>% separate("[TAGS]",c("right_X","wrong_X"))
colnames(self_X_OAF_coords) <- c("OAF_invert_start","OAF_invert_end","OAF_noninvert_start","OAF_noninvert_end","length_1","length_2","percent_identity","right_X","wrong_X")

# aardvark with cat
FCA_X_OAF_coords <- read_tsv("FCA_X_OAF_output.coords")
FCA_X_OAF_coords <- FCA_X_OAF_coords %>% separate("[TAGS]",c("OAF_X","FCA_X"))
colnames(FCA_X_OAF_coords) <- c("OAF_invert_start","OAF_invert_end","Cat_start","Cat_end","length_1","length_2","percent_identity","OAF_X","FCA_X")

# investigating coordinates of from cat low recomb windows

# 42 Mb
FCA_42_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=97585232& self_X_OAF_coords$OAF_noninvert_start <=99786332,]
FCA_42_Mb <- FCA_42_Mb[FCA_42_Mb$length_1 >=8000,]
FCA_42_Mb <- FCA_42_Mb[FCA_42_Mb$percent_identity ==100,]

# 45 Mb
FCA_45_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=94664233& self_X_OAF_coords$OAF_noninvert_start <=96007842,]
FCA_45_Mb <- FCA_45_Mb[FCA_45_Mb$length_1 >=8000,]
FCA_45_Mb <- FCA_45_Mb[FCA_45_Mb$percent_identity ==100,]

# 54 Mb
FCA_54_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=85937211& self_X_OAF_coords$OAF_noninvert_start <=86474988,]
FCA_54_Mb <- FCA_54_Mb[FCA_54_Mb$length_1 >=8000,]
FCA_54_Mb <- FCA_54_Mb[FCA_54_Mb$percent_identity ==100,]

# 75 Mb
FCA_75_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=50513159& self_X_OAF_coords$OAF_noninvert_start <=51986211,]
FCA_75_Mb <- FCA_75_Mb[FCA_75_Mb$length_1 >=8000,]
FCA_75_Mb <- FCA_75_Mb[FCA_75_Mb$percent_identity ==100,]

# 88.5 Mb
FCA_88.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=37012838& self_X_OAF_coords$OAF_noninvert_start <=38735321,]
FCA_88.5_Mb <- FCA_88.5_Mb[FCA_88.5_Mb$length_1 >=8000,]
FCA_88.5_Mb <- FCA_88.5_Mb[FCA_88.5_Mb$percent_identity ==100,]

# 90 Mb
FCA_90_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=34920968& self_X_OAF_coords$OAF_noninvert_start <=36924201,]
FCA_90_Mb <- FCA_90_Mb[FCA_90_Mb$length_1 >=8000,]
FCA_90_Mb <- FCA_90_Mb[FCA_90_Mb$percent_identity ==100,]

# 105 Mb
FCA_105_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=20359529& self_X_OAF_coords$OAF_noninvert_start <=21843803,]
FCA_105_Mb <- FCA_105_Mb[FCA_105_Mb$length_1 >=8000,]
FCA_105_Mb <- FCA_105_Mb[FCA_105_Mb$percent_identity ==100,]

# 106.5 Mb
FCA_106.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=18378818& self_X_OAF_coords$OAF_noninvert_start <=20351708,]
FCA_106.5_Mb <- FCA_106.5_Mb[FCA_106.5_Mb$length_1 >=8000,]
FCA_106.5_Mb <- FCA_106.5_Mb[FCA_106.5_Mb$percent_identity ==100,]

# 108 Mb
FCA_108_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=16572716& self_X_OAF_coords$OAF_noninvert_start <=18378818,]
FCA_108_Mb <- FCA_108_Mb[FCA_108_Mb$length_1 >=8000,]
FCA_108_Mb <- FCA_108_Mb[FCA_108_Mb$percent_identity ==100,]

# 109.5 Mb
FCA_109.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=14890260& self_X_OAF_coords$OAF_noninvert_start <=16560467,]
FCA_109.5_Mb <- FCA_109.5_Mb[FCA_109.5_Mb$length_1 >=8000,]
FCA_109.5_Mb <- FCA_109.5_Mb[FCA_109.5_Mb$percent_identity ==100,]

# investigating coordinates of from cat high recomb windows

# 112.5 Mb
FCA_112.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=11537093& self_X_OAF_coords$OAF_noninvert_start <=13303519,]
FCA_112.5_Mb <- FCA_112.5_Mb[FCA_112.5_Mb$length_1 >=8000,]
FCA_112.5_Mb <- FCA_112.5_Mb[FCA_112.5_Mb$percent_identity ==100,]


