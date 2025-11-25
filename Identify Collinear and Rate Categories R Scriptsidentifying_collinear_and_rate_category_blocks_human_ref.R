################################################################################################################

# Identifying Collinear Regions and Their Respective Recombination Rate Category (human reference)

# Note: We have only listed the coordinates that were found to be conserved in sequence and rate category
# Note: This script is based off the lowest and highest rate windows of the human (aka human reference)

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

FCA_C1_D2_F1 <- rbind(FCA_chrC1_ordered,FCA_chrD2_ordered,FCA_chrF1_ordered) 

FCA_C1_D2_F1_granges <- toGRanges(FCA_C1_D2_F1,start=FCA_C1_D2_F1$start,end=FCA_C1_D2_F1$end) # narrow down all windows in cat chr C1, D2, and F1

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end) # narrow down all windows in aardvark chr 3

CHO_1_granges <- toGRanges(CHO_chr1_ordered,start=CHO_chr1_ordered$start,end=CHO_chr1_ordered$end) # narrow down all windows in sloth chr 1

# gathering coordinates for low regions between human and cat

HSA_1_FCA_C1_D2_F1 <- dplyr::filter(HSA_FCA_coords, grepl(1,Human))
isolated_HSA_1_FCA_C1_D2_F1 <- dplyr::filter(HSA_1_FCA_C1_D2_F1, grepl("chrC1|chrD2|chrF1",Cat))
isolated_HSA_1_FCA_C1_D2_F1 <- data.frame(isolated_HSA_1_FCA_C1_D2_F1)
colnames(isolated_HSA_1_FCA_C1_D2_F1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_1_FCA_C1_D2_F1 <- dplyr::filter(isolated_HSA_1_FCA_C1_D2_F1, grepl("^1$",human_chr))

b_45000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=45000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=46500000,]
b_51000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=51000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=52500000,]
b_69000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=69000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=70500000,]
b_91500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=91500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=93000000,]
b_96000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=96000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=97500000,]
b_102000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=102000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=103500000,]
b_117000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=117000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=118500000,]
b_145500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=145500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=147000000,]
b_147000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=147000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=148500000,]
b_150000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=150000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=151500000,]
b_151500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=151500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=153000000,]
b_172500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=172500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=174000000,]

# identifying recombination rate category in cat

c_35450727_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 35450727, end =36917615))
c_40887993_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 40887993, end =42291375))
c_57114110_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 57114110, end =58356793))
c_77469546_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 77469546, end =78897478))
c_81624632_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 81624632, end =82953361))
c_87201986_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 87201986, end =88370218))
c_100021579_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 100021579, end =101399021))
c_103956932_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 103956932, end =104401942))
c_103108526_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 103108526, end =103859299))
c_104799427_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 104799427, end =106051723))
c_106087307_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 106087307, end =107269960))
c_15000000_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 15000000, end =15988502))

subsetByOverlaps(FCA_C1_D2_F1_granges,c_35450727_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_40887993_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_57114110_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_77469546_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_81624632_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_87201986_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_100021579_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_103956932_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_103108526_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_104799427_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_106087307_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_15000000_AEK1_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_1_OAF_3 <- dplyr::filter(HSA_OAF_coords, grepl(1,Human))
isolated_HSA_1_OAF_3 <- dplyr::filter(HSA_1_OAF_3, grepl("chr3",Aardvark))
isolated_HSA_1_OAF_3 <- data.frame(isolated_HSA_1_OAF_3)
colnames(isolated_HSA_1_OAF_3) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_1_OAF_3 <- dplyr::filter(isolated_HSA_1_OAF_3, grepl("^1$",human_chr))

OAF_b_45000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=45000000& isolated_HSA_1_OAF_3$human_start <=46500000,]
OAF_b_51000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=51000000& isolated_HSA_1_OAF_3$human_start <=52500000,]
OAF_b_69000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=69000000& isolated_HSA_1_OAF_3$human_start <=70500000,]
OAF_b_91500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=91500000& isolated_HSA_1_OAF_3$human_start <=93000000,]
OAF_b_96000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=96000000& isolated_HSA_1_OAF_3$human_start <=97500000,]
OAF_b_102000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=102000000& isolated_HSA_1_OAF_3$human_start <=103500000,]
OAF_b_117000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=117000000& isolated_HSA_1_OAF_3$human_start <=118500000,]
OAF_b_145500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=145500000& isolated_HSA_1_OAF_3$human_start <=147000000,]
OAF_b_147000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=147000000& isolated_HSA_1_OAF_3$human_start <=148500000,]
OAF_b_150000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=150000000& isolated_HSA_1_OAF_3$human_start <=151500000,]
OAF_b_151500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=151500000& isolated_HSA_1_OAF_3$human_start <=153000000,]
OAF_b_172500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=172500000& isolated_HSA_1_OAF_3$human_start <=174000000,]

# identifying recombination rate category in aardvark

c_484176363_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 484176363, end =486337562))
c_475952496_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 475952496, end =477635852))
c_448973785_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 448973785, end =450845119))
c_411946242_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 411946242, end =414124424))
c_405400890_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 405400890, end =407543545))
c_396716993_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 396716993, end =399008038))
c_376151312_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 376151312, end =378807636))
c_371682221_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 371682221, end =372284357))
c_372412154_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 372412154, end =373801568))
c_369582232_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 369582232, end =370963229))
c_367824267_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 367824267, end =369454624))
c_340361282_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 340361282, end =342471702))

subsetByOverlaps(OAF_3_granges,c_484176363_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_475952496_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_448973785_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_411946242_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_405400890_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_396716993_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_376151312_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_371682221_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_372412154_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_369582232_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_367824267_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_340361282_AEK1_OAF)

# gathering coordinates for low regions between human and sloth
HSA_1_CHO_1 <- dplyr::filter(HSA_CHO_coords, grepl(1,Human))
isolated_HSA_1_CHO_1 <- dplyr::filter(HSA_1_CHO_1, grepl("chr1",Sloth))
isolated_HSA_1_CHO_1 <- data.frame(isolated_HSA_1_CHO_1)
colnames(isolated_HSA_1_CHO_1) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_1_CHO_1 <- dplyr::filter(isolated_HSA_1_CHO_1, grepl("^1$",human_chr))

CHO_b_45000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=45000000& isolated_HSA_1_CHO_1$human_start <=46500000,]
CHO_b_51000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=51000000& isolated_HSA_1_CHO_1$human_start <=52500000,]
CHO_b_64500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=69000000& isolated_HSA_1_CHO_1$human_start <=70500000,]
CHO_b_91500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=91500000& isolated_HSA_1_CHO_1$human_start <=93000000,]
CHO_b_96000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=96000000& isolated_HSA_1_CHO_1$human_start <=97500000,]
CHO_b_102000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=102000000& isolated_HSA_1_CHO_1$human_start <=103500000,]
CHO_b_117000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=117000000& isolated_HSA_1_CHO_1$human_start <=118500000,]
CHO_b_145500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=145500000& isolated_HSA_1_CHO_1$human_start <=147000000,]
CHO_b_147000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=147000000& isolated_HSA_1_CHO_1$human_start <=148500000,]
CHO_b_150000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=150000000& isolated_HSA_1_CHO_1$human_start <=151500000,]
CHO_b_151500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=151500000& isolated_HSA_1_CHO_1$human_start <=153000000,]
CHO_b_172500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=172500000& isolated_HSA_1_CHO_1$human_start <=174000000,]

# identifying recombination rate category in sloth

c_39881188_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 39881188, end =41547813))
c_46249750_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 46249750, end =47780912))
c_66270082_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 66270082, end =67687463))
c_91143027_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 91143027, end =92726313))
c_96165269_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 96165269, end =97695850))
c_102957978_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 102957978, end =104171914))
c_119055460_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 119055460, end =120794376))
c_123794175_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 123794175, end =124317357))
c_122492804_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 122492804, end =123695737))
c_124785896_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 124785896, end =126505531))
c_126556391_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 126556391, end =128023347))
c_148773501_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 148773501, end =150454883))

subsetByOverlaps(CHO_1_granges,c_39881188_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_46249750_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_66270082_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_91143027_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_96165269_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_102957978_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_119055460_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_123794175_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_122492804_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_124785896_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_126556391_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_148773501_AEK1_CHO)

### gathering coordinates for high regions between human and cat

HSA_1_FCA_C1_D2_F1 <- dplyr::filter(HSA_FCA_coords, grepl(1,Human))
isolated_HSA_1_FCA_C1_D2_F1 <- dplyr::filter(HSA_1_FCA_C1_D2_F1, grepl("chrC1|chrD2|chrF1",Cat))
isolated_HSA_1_FCA_C1_D2_F1 <- data.frame(isolated_HSA_1_FCA_C1_D2_F1)
colnames(isolated_HSA_1_FCA_C1_D2_F1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_1_FCA_C1_D2_F1 <- dplyr::filter(isolated_HSA_1_FCA_C1_D2_F1, grepl("^1$",human_chr))

b_3000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=3000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=4500000,]
b_13500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=13500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=15000000,]
b_15000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=15000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=16500000,]
b_18000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=18000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=19500000,]
b_19500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=19500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=21000000,]
b_30000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=30000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=31500000,]
b_54000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=54000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=55500000,]
b_76500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=76500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=78000000,]
b_106500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=106500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=108000000,]
b_154500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=154500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=156000000,]
b_156000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=156000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=157500000,]
b_163500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=163500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=165000000,]
b_183000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=183000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=184500000,]
b_199500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=199500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=201000000,]
b_229500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=229500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=231000000,]
b_231000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=231000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=232500000,]
b_235500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=235500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=237000000,]
b_238500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=238500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=240000000,]
b_240000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=240000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=241500000,]
b_241500000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=241500000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=243000000,]
b_243000000_window <- isolated_HSA_1_FCA_C1_D2_F1[isolated_HSA_1_FCA_C1_D2_F1$human_end >=243000000& isolated_HSA_1_FCA_C1_D2_F1$human_start <=244500000,]

# identifying recombination rate category in cat

c_1560138_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 1560138, end =2658149))
c_9552712_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 9552712, end =10834314))
c_10870512_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 10870512, end =11769535))
c_12887099_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 12887099, end =14155397))
c_14171234_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 14171234, end =15366034))
c_22287944_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 22287944, end =23748785))
c_43731141_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 43731141, end =44865347))
c_63938622_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 63938622, end =65300562))
c_90665302_AEK1_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 90665302, end =92057924))
c_67425075_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 67425075, end =68456023))
c_66573095_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 66573095, end =67408273))
c_60556317_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 60556317, end =61731767))
c_23723792_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 23723792, end =25106693))
c_38311472_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 38311472, end =39650996))
c_17388758_AEK1_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 17388758, end =18904375))
c_16088119_AEK1_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 16088119, end =17371528))
c_12000458_AEK1_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 12000458, end =13124382))
c_9253677_AEK1_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 9253677, end =10550519))
c_8141942_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 8141942, end =9460910))
c_6980212_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 6980212, end =8137075))
c_5459302_AEK1_FCA <- GRanges(seqnames = 'FCA_chrF1', ranges = IRanges(start = 5459302, end =5975032))

subsetByOverlaps(FCA_C1_D2_F1_granges,c_1560138_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_9552712_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_10870512_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_12887099_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_14171234_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_22287944_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_43731141_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_63938622_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_90665302_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_67425075_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_66573095_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_60556317_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_23723792_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_38311472_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_17388758_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_16088119_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_12000458_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_9253677_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_8141942_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_6980212_AEK1_FCA)
subsetByOverlaps(FCA_C1_D2_F1_granges,c_5459302_AEK1_FCA)

### gathering coordinates for high regions between human and aardvark

HSA_1_OAF_3 <- dplyr::filter(HSA_OAF_coords, grepl(1,Human))
isolated_HSA_1_OAF_3 <- dplyr::filter(HSA_1_OAF_3, grepl("chr3",Aardvark))
isolated_HSA_1_OAF_3 <- data.frame(isolated_HSA_1_OAF_3)
colnames(isolated_HSA_1_OAF_3) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_1_OAF_3 <- dplyr::filter(isolated_HSA_1_OAF_3, grepl("^1$",human_chr))

OAF_b_3000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=3000000& isolated_HSA_1_OAF_3$human_start <=4500000,]
OAF_b_13500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=13500000& isolated_HSA_1_OAF_3$human_start <=15000000,]
OAF_b_15000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=15000000& isolated_HSA_1_OAF_3$human_start <=16500000,]
OAF_b_18000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=18000000& isolated_HSA_1_OAF_3$human_start <=19500000,]
OAF_b_19500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=19500000& isolated_HSA_1_OAF_3$human_start <=21000000,]
OAF_b_30000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=30000000& isolated_HSA_1_OAF_3$human_start <=31500000,]
OAF_b_54000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=54000000& isolated_HSA_1_OAF_3$human_start <=55500000,]
OAF_b_76500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=76500000& isolated_HSA_1_OAF_3$human_start <=78000000,]
OAF_b_106500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=106500000& isolated_HSA_1_OAF_3$human_start <=108000000,]
OAF_b_154500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=154500000& isolated_HSA_1_OAF_3$human_start <=156000000,]
OAF_b_156000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=156000000& isolated_HSA_1_OAF_3$human_start <=157500000,]
OAF_b_163500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=163500000& isolated_HSA_1_OAF_3$human_start <=165000000,]
OAF_b_183000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=183000000& isolated_HSA_1_OAF_3$human_start <=184500000,]
OAF_b_199500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=199500000& isolated_HSA_1_OAF_3$human_start <=201000000,]
OAF_b_229500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=229500000& isolated_HSA_1_OAF_3$human_start <=231000000,]
OAF_b_231000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=231000000& isolated_HSA_1_OAF_3$human_start <=232500000,]
OAF_b_235500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=235500000& isolated_HSA_1_OAF_3$human_start <=237000000,]
OAF_b_238500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=238500000& isolated_HSA_1_OAF_3$human_start <=240000000,]
OAF_b_240000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=240000000& isolated_HSA_1_OAF_3$human_start <=241500000,]
OAF_b_241500000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=241500000& isolated_HSA_1_OAF_3$human_start <=243000000,]
OAF_b_243000000_window <- isolated_HSA_1_OAF_3[isolated_HSA_1_OAF_3$human_end >=243000000& isolated_HSA_1_OAF_3$human_start <=244500000,]

# identifying recombination rate category in aardvark
c_504438620_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 504438620, end =505838359))
c_515006525_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 515006525, end =517150502))
c_517204314_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 517204314, end =518233754))
c_519160476_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 519160476, end =520496179))
c_520528869_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 520528869, end =521665112))
c_501379128_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 501379128, end =501964025))
c_472166210_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 472166210, end =473637894))
c_435305798_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 435305798, end =437874553))
c_390066603_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 390066603, end =392336378))
c_364616845_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 364616845, end =366086989))
c_363993041_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 363993041, end =364000488))
c_353613655_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 353613655, end =355728491))
c_325452002_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 325452002, end =327877174))
c_298751012_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 298751012, end =300995381))
c_225522476_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 225522476, end =228597028))
c_228706119_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 228706119, end =231553798))
c_238330308_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 238330308, end =240947238))
c_244551958_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 244551958, end =246835878))
c_247045085_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 247045085, end =249222377))
c_249292200_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 249292200, end =251582803))
c_253327162_AEK1_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 253327162, end =254176799))

subsetByOverlaps(OAF_3_granges,c_504438620_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_515006525_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_517204314_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_519160476_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_520528869_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_501379128_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_472166210_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_435305798_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_390066603_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_364616845_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_363993041_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_353613655_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_325452002_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_298751012_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_225522476_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_228706119_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_238330308_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_244551958_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_247045085_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_249292200_AEK1_OAF)
subsetByOverlaps(OAF_3_granges,c_253327162_AEK1_OAF)

### gathering coordinates for high regions between human and sloth
HSA_1_CHO_1 <- dplyr::filter(HSA_CHO_coords, grepl(1,Human))
isolated_HSA_1_CHO_1 <- dplyr::filter(HSA_1_CHO_1, grepl("chr1",Sloth))
isolated_HSA_1_CHO_1 <- data.frame(isolated_HSA_1_CHO_1)
colnames(isolated_HSA_1_CHO_1) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_1_CHO_1 <- dplyr::filter(isolated_HSA_1_CHO_1, grepl("^1$",human_chr))

CHO_b_3000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=3000000& isolated_HSA_1_CHO_1$human_start <=4500000,]
CHO_b_13500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=13500000& isolated_HSA_1_CHO_1$human_start <=15000000,]
CHO_b_15000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=15000000& isolated_HSA_1_CHO_1$human_start <=16500000,]
CHO_b_18000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=18000000& isolated_HSA_1_CHO_1$human_start <=19500000,]
CHO_b_19500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=19500000& isolated_HSA_1_CHO_1$human_start <=21000000,]
CHO_b_30000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=30000000& isolated_HSA_1_CHO_1$human_start <=31500000,]
CHO_b_54000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=54000000& isolated_HSA_1_CHO_1$human_start <=55500000,]
CHO_b_76500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=76500000& isolated_HSA_1_CHO_1$human_start <=78000000,]
CHO_b_106500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=106500000& isolated_HSA_1_CHO_1$human_start <=108000000,]
CHO_b_154500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=154500000& isolated_HSA_1_CHO_1$human_start <=156000000,]
CHO_b_156000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=156000000& isolated_HSA_1_CHO_1$human_start <=157500000,]
CHO_b_163500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=163500000& isolated_HSA_1_CHO_1$human_start <=165000000,]
CHO_b_183000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=183000000& isolated_HSA_1_CHO_1$human_start <=184500000,]
CHO_b_199500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=199500000& isolated_HSA_1_CHO_1$human_start <=201000000,]
CHO_b_229500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=229500000& isolated_HSA_1_CHO_1$human_start <=231000000,]
CHO_b_231000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=231000000& isolated_HSA_1_CHO_1$human_start <=232500000,]
CHO_b_235500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=235500000& isolated_HSA_1_CHO_1$human_start <=237000000,]
CHO_b_238500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=238500000& isolated_HSA_1_CHO_1$human_start <=240000000,]
CHO_b_240000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=240000000& isolated_HSA_1_CHO_1$human_start <=241500000,]
CHO_b_241500000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=241500000& isolated_HSA_1_CHO_1$human_start <=243000000,]
CHO_b_243000000_window <- isolated_HSA_1_CHO_1[isolated_HSA_1_CHO_1$human_end >=243000000& isolated_HSA_1_CHO_1$human_start <=244500000,]

# identifying recombination rate category in sloth
c_1547107_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 1547107, end =2244333))
c_9608684_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 9608684, end =10998952))
c_11054525_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 11054525, end =12054641))
c_13334109_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 13334109, end =14485259))
c_14496455_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 14496455, end =15751807))
c_23825529_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 23825529, end =25774061))
c_49589524_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 49589524, end =50955509))
c_74560160_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 74560160, end =76233619))
c_107634126_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 107634126, end =109152685))
c_130248053_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 130248053, end =131845044))
c_131862805_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 131862805, end =132924049))
c_139383211_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 139383211, end =140791054))
c_160163896_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 160163896, end =161803296))
c_178990018_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 178990018, end =180552460))
c_224244104_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 224244104, end =225724339))
c_222828989_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 222828989, end =224228016))
c_218033833_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 218033833, end =219446973))
c_214806117_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 214806117, end =216358802))
c_213289261_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 213289261, end =214714273))
c_212058418_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 212058418, end =213287255))
c_210316500_AEK1_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 210316500, end =210865758))

subsetByOverlaps(CHO_1_granges,c_1547107_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_9608684_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_11054525_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_13334109_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_14496455_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_23825529_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_49589524_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_74560160_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_107634126_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_130248053_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_131862805_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_139383211_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_160163896_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_178990018_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_224244104_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_222828989_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_218033833_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_214806117_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_213289261_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_212058418_AEK1_CHO)
subsetByOverlaps(CHO_1_granges,c_210316500_AEK1_CHO)



###### Ancestral Chromosome 2 (human 4/8p) ############################################## 

# narrowing down to collinear chromosomes

FCA_B1_granges <- toGRanges(FCA_chrB1_ordered,start=FCA_chrB1_ordered$start,end=FCA_chrB1_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_2_19 <- rbind(CHO_chr2_ordered,CHO_chr19_ordered)

CHO_2_19_granges <- toGRanges(CHO_2_19,start=CHO_2_19$start,end=CHO_2_19$end)

# gathering coordinates for low regions between human and cat

# human chr 4
HSA_4_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl(4,Human))
isolated_HSA_4_FCA_B1 <- dplyr::filter(HSA_4_FCA_B1, grepl("chrB1",Cat))
isolated_HSA_4_FCA_B1 <- data.frame(isolated_HSA_4_FCA_B1)
colnames(isolated_HSA_4_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_4_FCA_B1 <- dplyr::filter(isolated_HSA_4_FCA_B1, grepl("^4$",human_chr))

b_9000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=9000000& isolated_HSA_4_FCA_B1$human_start <=10500000,]
b_34500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=34500000& isolated_HSA_4_FCA_B1$human_start <=36000000,]
b_48000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=48000000& isolated_HSA_4_FCA_B1$human_start <=49500000,]
b_51000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=51000000& isolated_HSA_4_FCA_B1$human_start <=52500000,]
b_90000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=90000000& isolated_HSA_4_FCA_B1$human_start <=91500000,]
b_114000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=114000000& isolated_HSA_4_FCA_B1$human_start <=115500000,]
b_115500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=115500000& isolated_HSA_4_FCA_B1$human_start <=117000000,]
b_117000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=117000000& isolated_HSA_4_FCA_B1$human_start <=118500000,]
b_118500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=118500000& isolated_HSA_4_FCA_B1$human_start <=120000000,]
b_148500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=148500000& isolated_HSA_4_FCA_B1$human_start <=150000000,]
b_150000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=150000000& isolated_HSA_4_FCA_B1$human_start <=151500000,]
b_156000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=156000000& isolated_HSA_4_FCA_B1$human_start <=157500000,]
b_159000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=159000000& isolated_HSA_4_FCA_B1$human_start <=160500000,]

# human chr 8
HSA_8_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl(8,Human))
isolated_HSA_8_FCA_B1 <- dplyr::filter(HSA_8_FCA_B1, grepl("chrB1",Cat))
isolated_HSA_8_FCA_B1 <- data.frame(isolated_HSA_8_FCA_B1)
colnames(isolated_HSA_8_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_8_FCA_B1 <- dplyr::filter(isolated_HSA_8_FCA_B1, grepl("^8$",human_chr))

d_33000000_window <- isolated_HSA_8_FCA_B1[isolated_HSA_8_FCA_B1$human_end >=33000000& isolated_HSA_8_FCA_B1$human_start <=34500000,]
d_36000000_window <- isolated_HSA_8_FCA_B1[isolated_HSA_8_FCA_B1$human_end >=36000000& isolated_HSA_8_FCA_B1$human_start <=37500000,]
d_42000000_window <- isolated_HSA_8_FCA_B1[isolated_HSA_8_FCA_B1$human_end >=42000000& isolated_HSA_8_FCA_B1$human_start <=43500000,]

# identifying recombination rate category in cat
c_198049388_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 198049388, end =198610211))
c_175287734_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 175287734, end =176569934))
c_163810700_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 163810700, end =164720776))
c_163264935_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 163264935, end =163758295))
c_129349894_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 129349894, end =130648651))
c_108043837_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 108043837, end =109211638))
c_106200714_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 106200714, end =107960821))
c_105060553_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 105060553, end =106200489))
c_104020103_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 104020103, end =105044650))
c_77356663_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 77356663, end =78734797))
c_75889280_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 75889280, end =77352679))
c_70120013_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 70120013, end =71418603))
c_67450150_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 67450150, end =68768544))
c_30646648_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 30646648, end =31030481))
c_47697953_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 47697953, end =48427630))
c_45014578_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 45014578, end =46257485))
c_39822542_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 39822542, end =40782896))

subsetByOverlaps(FCA_B1_granges,c_198049388_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_175287734_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_163810700_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_163264935_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_129349894_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_108043837_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_106200714_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_105060553_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_104020103_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_77356663_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_75889280_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_70120013_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_67450150_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_30646648_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_47697953_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_45014578_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_39822542_AEK2_FCA)

# gathering coordinates for low regions between human and aardvark

# human chr 4
HSA_4_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(4,Human))
isolated_HSA_4_OAF_1 <- dplyr::filter(HSA_4_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_4_OAF_1 <- data.frame(isolated_HSA_4_OAF_1)
colnames(isolated_HSA_4_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_4_OAF_1 <- dplyr::filter(isolated_HSA_4_OAF_1, grepl("^4$",human_chr))

OAF_b_9000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=9000000& isolated_HSA_4_OAF_1$human_start <=10500000,]
OAF_b_34500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=34500000& isolated_HSA_4_OAF_1$human_start <=36000000,]
OAF_b_48000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=48000000& isolated_HSA_4_OAF_1$human_start <=49500000,]
OAF_b_51000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=51000000& isolated_HSA_4_OAF_1$human_start <=52500000,]
OAF_b_90000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=90000000& isolated_HSA_4_OAF_1$human_start <=91500000,]
OAF_b_114000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=114000000& isolated_HSA_4_OAF_1$human_start <=115500000,]
OAF_b_115500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=115500000& isolated_HSA_4_OAF_1$human_start <=117000000,]
OAF_b_117000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=117000000& isolated_HSA_4_OAF_1$human_start <=118500000,]
OAF_b_118500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=118500000& isolated_HSA_4_OAF_1$human_start <=120000000,]
OAF_b_148500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=148500000& isolated_HSA_4_OAF_1$human_start <=150000000,]
OAF_b_150000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=150000000& isolated_HSA_4_OAF_1$human_start <=151500000,]
OAF_b_156000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=156000000& isolated_HSA_4_OAF_1$human_start <=157500000,]
OAF_b_159000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=159000000& isolated_HSA_4_OAF_1$human_start <=160500000,]

# human chr 8
HSA_8_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(8,Human))
isolated_HSA_8_OAF_1 <- dplyr::filter(HSA_8_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_8_OAF_1 <- data.frame(isolated_HSA_8_OAF_1)
colnames(isolated_HSA_8_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_8_OAF_1 <- dplyr::filter(isolated_HSA_8_OAF_1, grepl("^8$",human_chr))

OAF_d_33000000_window <- isolated_HSA_8_OAF_1[isolated_HSA_8_OAF_1$human_end >=33000000& isolated_HSA_8_OAF_1$human_start <=34500000,]
OAF_d_36000000_window <- isolated_HSA_8_OAF_1[isolated_HSA_8_OAF_1$human_end >=36000000& isolated_HSA_8_OAF_1$human_start <=37500000,]
OAF_d_42000000_window <- isolated_HSA_8_OAF_1[isolated_HSA_8_OAF_1$human_end >=42000000& isolated_HSA_8_OAF_1$human_start <=43500000,]

# identifying recombination rate category in aardvark
c_767244110_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 767244110, end =768051358))
c_724319069_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 724319069, end =726116206))
c_703524001_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 703524001, end =704873738))
c_702335951_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 702335951, end =703436431))
c_638877523_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 638877523, end =640821566))
c_597791625_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 597791625, end =600089998))
c_595708797_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 595708797, end =597523771))
c_591832158_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 591832158, end =593763076))
c_590015319_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 590015319, end =591680986))
c_538461772_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 538461772, end =540962749))
c_537145351_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 537145351, end =538428195))
c_526685489_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 526685489, end =529197000))
c_522385175_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 522385175, end =524634196))
c_453230929_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 453230929, end =455535246))
c_448962366_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 448962366, end =451155589))
c_440399210_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 440399210, end =441962597))

subsetByOverlaps(OAF_1_granges,c_767244110_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_724319069_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_703524001_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_702335951_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_638877523_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_597791625_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_595708797_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_591832158_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_590015319_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_538461772_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_537145351_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_526685489_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_522385175_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_453230929_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_448962366_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_440399210_AEK2_OAF)

# gathering coordinates for low regions between human and sloth

# human chr 4
HSA_4_CHO_2_19 <- dplyr::filter(HSA_CHO_coords, grepl(4,Human))
isolated_HSA_4_CHO_2_19 <- dplyr::filter(HSA_4_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_HSA_4_CHO_2_19 <- data.frame(isolated_HSA_4_CHO_2_19)
colnames(isolated_HSA_4_CHO_2_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_4_CHO_2_19 <- dplyr::filter(isolated_HSA_4_CHO_2_19, grepl("^4$",human_chr))

CHO_b_9000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=9000000& isolated_HSA_4_CHO_2_19$human_start <=10500000,]
CHO_b_34500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=34500000& isolated_HSA_4_CHO_2_19$human_start <=36000000,]
CHO_b_48000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=48000000& isolated_HSA_4_CHO_2_19$human_start <=49500000,]
CHO_b_51000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=51000000& isolated_HSA_4_CHO_2_19$human_start <=52500000,]
CHO_b_90000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=90000000& isolated_HSA_4_CHO_2_19$human_start <=91500000,]
CHO_b_114000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=114000000& isolated_HSA_4_CHO_2_19$human_start <=115500000,]
CHO_b_115500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=115500000& isolated_HSA_4_CHO_2_19$human_start <=117000000,]
CHO_b_117000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=117000000& isolated_HSA_4_CHO_2_19$human_start <=118500000,]
CHO_b_118500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=118500000& isolated_HSA_4_CHO_2_19$human_start <=120000000,]
CHO_b_148500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=148500000& isolated_HSA_4_CHO_2_19$human_start <=150000000,]
CHO_b_150000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=150000000& isolated_HSA_4_CHO_2_19$human_start <=151500000,]
CHO_b_156000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=156000000& isolated_HSA_4_CHO_2_19$human_start <=157500000,]
CHO_b_159000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=159000000& isolated_HSA_4_CHO_2_19$human_start <=160500000,]

# human chr 8
HSA_8_CHO_2_19 <- dplyr::filter(HSA_CHO_coords, grepl(8,Human))
isolated_HSA_8_CHO_2_19 <- dplyr::filter(HSA_8_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_HSA_8_CHO_2_19 <- data.frame(isolated_HSA_8_CHO_2_19)
colnames(isolated_HSA_8_CHO_2_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_8_CHO_2_19 <- dplyr::filter(isolated_HSA_8_CHO_2_19, grepl("^8$",human_chr))

CHO_d_33000000_window <- isolated_HSA_8_CHO_2_19[isolated_HSA_8_CHO_2_19$human_end >=33000000& isolated_HSA_8_CHO_2_19$human_start <=34500000,]
CHO_d_36000000_window <- isolated_HSA_8_CHO_2_19[isolated_HSA_8_CHO_2_19$human_end >=36000000& isolated_HSA_8_CHO_2_19$human_start <=37500000,]
CHO_d_42000000_window <- isolated_HSA_8_CHO_2_19[isolated_HSA_8_CHO_2_19$human_end >=42000000& isolated_HSA_8_CHO_2_19$human_start <=43500000,]

# identifying recombination rate category in sloth
c_236570787_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 236570787, end =237382564))
c_208282316_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 208282316, end =209503385))
c_193484720_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 193484720, end =194784852))
c_192704817_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 192704817, end =193442390))
c_148290821_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 148290821, end =149774654))
c_119847318_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 119847318, end =122686166))
c_118745813_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 118745813, end =119410350))
c_117536840_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 117536840, end =118949675))
c_116391648_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 116391648, end =117456863))
c_84605617_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 84605617, end =86091996))
c_82867260_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 82867260, end =84588682))
c_76342574_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 76342574, end =77980817))
c_73232587_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 73232587, end =74730719))
c_29036397_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 29036397, end =30422535))
c_26193937_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 26193937, end =27540068))
c_21104911_AEK2_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 21104911, end =22129390))

subsetByOverlaps(CHO_2_19_granges,c_236570787_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_208282316_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_193484720_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_192704817_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_148290821_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_119847318_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_118745813_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_117536840_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_116391648_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_84605617_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_82867260_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_76342574_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_73232587_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_29036397_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_26193937_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_21104911_AEK2_CHO)

# gathering coordinates for high regions between human and cat

# human chr 4
HSA_4_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl(4,Human))
isolated_HSA_4_FCA_B1 <- dplyr::filter(HSA_4_FCA_B1, grepl("chrB1",Cat))
isolated_HSA_4_FCA_B1 <- data.frame(isolated_HSA_4_FCA_B1)
colnames(isolated_HSA_4_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_4_FCA_B1 <- dplyr::filter(isolated_HSA_4_FCA_B1, grepl("^4$",human_chr))

b_3000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=3000000& isolated_HSA_4_FCA_B1$human_start <=4500000,]
b_4500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=4500000& isolated_HSA_4_FCA_B1$human_start <=6000000,]
b_6000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=6000000& isolated_HSA_4_FCA_B1$human_start <=7500000,]
b_7500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=7500000& isolated_HSA_4_FCA_B1$human_start <=9000000,]
b_13500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=13500000& isolated_HSA_4_FCA_B1$human_start <=15000000,]
b_16500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=16500000& isolated_HSA_4_FCA_B1$human_start <=18000000,]
b_18000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=18000000& isolated_HSA_4_FCA_B1$human_start <=19500000,]
b_19500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=19500000& isolated_HSA_4_FCA_B1$human_start <=21000000,]
b_24000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=24000000& isolated_HSA_4_FCA_B1$human_start <=25500000,]
b_153000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=153000000& isolated_HSA_4_FCA_B1$human_start <=154500000,]
b_154500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=154500000& isolated_HSA_4_FCA_B1$human_start <=156000000,]
b_177000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=177000000& isolated_HSA_4_FCA_B1$human_start <=178500000,]
b_178500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=178500000& isolated_HSA_4_FCA_B1$human_start <=180000000,]
b_183000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=183000000& isolated_HSA_4_FCA_B1$human_start <=184500000,]
b_184500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=184500000& isolated_HSA_4_FCA_B1$human_start <=186000000,]
b_186000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=186000000& isolated_HSA_4_FCA_B1$human_start <=187500000,]
b_187500000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=187500000& isolated_HSA_4_FCA_B1$human_start <=189000000,]
b_189000000_window <- isolated_HSA_4_FCA_B1[isolated_HSA_4_FCA_B1$human_end >=189000000& isolated_HSA_4_FCA_B1$human_start <=190500000,]

# human chr 8
HSA_8_FCA_B1 <- dplyr::filter(HSA_FCA_coords, grepl(8,Human))
isolated_HSA_8_FCA_B1 <- dplyr::filter(HSA_8_FCA_B1, grepl("chrB1",Cat))
isolated_HSA_8_FCA_B1 <- data.frame(isolated_HSA_8_FCA_B1)
colnames(isolated_HSA_8_FCA_B1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_8_FCA_B1 <- dplyr::filter(isolated_HSA_8_FCA_B1, grepl("^8$",human_chr))

d_1500000_window <- isolated_HSA_8_FCA_B1[isolated_HSA_8_FCA_B1$human_end >=1500000& isolated_HSA_8_FCA_B1$human_start <=3000000,]

# identifying recombination rate category in cat
c_198680369_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 198680369, end =198902732))
c_202558841_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 202558841, end =203148597))
c_198903775_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 198903775, end =200188712))
c_200230276_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 200230276, end =201359330))
c_201509442_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 201509442, end =202344719))
c_194226157_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 194226157, end =195508009))
c_191301207_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 191301207, end =192677184))
c_189989279_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 189989279, end =191251455))
c_188630630_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 188630630, end =189966855))
c_184694272_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 184694272, end =185951149))
c_73088404_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 73088404, end =74442383))
c_71692639_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 71692639, end =73085915))
c_8595454_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 8595454, end =9997067))
c_10003596_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 10003596, end =11343081))
c_14184114_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 14184114, end =15423607))
c_15566456_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 15566456, end =16845587))
c_16866576_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 16866576, end =18207302))
c_18219672_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 18219672, end =19574601))
c_19760906_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 19760906, end =19894829))
c_2732626_AEK2_FCA <- GRanges(seqnames = 'FCA_chrB1', ranges = IRanges(start = 2732626, end =2778189))

subsetByOverlaps(FCA_B1_granges,c_198680369_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_202558841_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_198903775_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_200230276_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_201509442_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_194226157_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_191301207_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_189989279_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_188630630_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_184694272_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_73088404_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_71692639_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_8595454_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_10003596_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_14184114_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_15566456_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_16866576_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_18219672_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_19760906_AEK2_FCA)
subsetByOverlaps(FCA_B1_granges,c_2732626_AEK2_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 4
HSA_4_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(4,Human))
isolated_HSA_4_OAF_1 <- dplyr::filter(HSA_4_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_4_OAF_1 <- data.frame(isolated_HSA_4_OAF_1)
colnames(isolated_HSA_4_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_4_OAF_1 <- dplyr::filter(isolated_HSA_4_OAF_1, grepl("^4$",human_chr))

OAF_b_3000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=3000000& isolated_HSA_4_OAF_1$human_start <=4500000,]
OAF_b_4500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=4500000& isolated_HSA_4_OAF_1$human_start <=6000000,]
OAF_b_6000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=6000000& isolated_HSA_4_OAF_1$human_start <=7500000,]
OAF_b_7500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=7500000& isolated_HSA_4_OAF_1$human_start <=9000000,]
OAF_b_13500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=13500000& isolated_HSA_4_OAF_1$human_start <=15000000,]
OAF_b_16500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=16500000& isolated_HSA_4_OAF_1$human_start <=18000000,]
OAF_b_18000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=18000000& isolated_HSA_4_OAF_1$human_start <=19500000,]
OAF_b_19500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=19500000& isolated_HSA_4_OAF_1$human_start <=21000000,]
OAF_b_24000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=24000000& isolated_HSA_4_OAF_1$human_start <=25500000,]
OAF_b_153000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=153000000& isolated_HSA_4_OAF_1$human_start <=154500000,]
OAF_b_154500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=154500000& isolated_HSA_4_OAF_1$human_start <=156000000,]
OAF_b_177000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=177000000& isolated_HSA_4_OAF_1$human_start <=178500000,]
OAF_b_178500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=178500000& isolated_HSA_4_OAF_1$human_start <=180000000,]
OAF_b_183000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=183000000& isolated_HSA_4_OAF_1$human_start <=184500000,]
OAF_b_184500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=184500000& isolated_HSA_4_OAF_1$human_start <=186000000,]
OAF_b_186000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=186000000& isolated_HSA_4_OAF_1$human_start <=187500000,]
OAF_b_187500000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=187500000& isolated_HSA_4_OAF_1$human_start <=189000000,]
OAF_b_189000000_window <- isolated_HSA_4_OAF_1[isolated_HSA_4_OAF_1$human_end >=189000000& isolated_HSA_4_OAF_1$human_start <=190500000,]

# human chr 8
HSA_8_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(8,Human))
isolated_HSA_8_OAF_1 <- dplyr::filter(HSA_8_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_8_OAF_1 <- data.frame(isolated_HSA_8_OAF_1)
colnames(isolated_HSA_8_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_8_OAF_1 <- dplyr::filter(isolated_HSA_8_OAF_1, grepl("^8$",human_chr))

OAF_d_1500000_window <- isolated_HSA_8_OAF_1[isolated_HSA_8_OAF_1$human_end >=1500000& isolated_HSA_8_OAF_1$human_start <=3000000,]

# identifying recombination rate category in aardvark
c_768124401_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 768124401, end =768507419))
c_772938808_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 772938808, end =773615611))
c_768524821_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 768524821, end =770493030))
c_770723943_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 770723943, end =771412915))
c_771678009_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 771678009, end =772622973))
c_759748412_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 759748412, end =762163773))
c_755001489_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 755001489, end =757203872))
c_752192156_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 752192156, end =754776632))
c_749471864_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 749471864, end =752138843))
c_742321886_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 742321886, end =744664906))
c_531802554_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 531802554, end =533983128))
c_529197000_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 529197000, end =531798582))
c_491584955_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 491584955, end =493905770))
c_488599420_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 488599420, end =491483877))
c_482122153_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 482122153, end =484556095))
c_479776888_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 479776888, end =482048176))
c_477458951_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 477458951, end =479628165))
c_474939570_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 474939570, end =477297701))
c_474288658_AEK2_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 474288658, end =474327175))

subsetByOverlaps(OAF_1_granges,c_768124401_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_772938808_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_768524821_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_770723943_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_771678009_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_759748412_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_755001489_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_752192156_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_749471864_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_742321886_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_531802554_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_529197000_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_491584955_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_488599420_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_482122153_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_479776888_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_477458951_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_474939570_AEK2_OAF)
subsetByOverlaps(OAF_1_granges,c_474288658_AEK2_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 4
HSA_4_CHO_2_19 <- dplyr::filter(HSA_CHO_coords, grepl(4,Human))
isolated_HSA_4_CHO_2_19 <- dplyr::filter(HSA_4_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_HSA_4_CHO_2_19 <- data.frame(isolated_HSA_4_CHO_2_19)
colnames(isolated_HSA_4_CHO_2_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_4_CHO_2_19 <- dplyr::filter(isolated_HSA_4_CHO_2_19, grepl("^4$",human_chr))

CHO_b_3000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=3000000& isolated_HSA_4_CHO_2_19$human_start <=4500000,]
CHO_b_4500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=4500000& isolated_HSA_4_CHO_2_19$human_start <=6000000,]
CHO_b_6000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=6000000& isolated_HSA_4_CHO_2_19$human_start <=7500000,]
CHO_b_7500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=7500000& isolated_HSA_4_CHO_2_19$human_start <=9000000,]
CHO_b_13500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=13500000& isolated_HSA_4_CHO_2_19$human_start <=15000000,]
CHO_b_16500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=16500000& isolated_HSA_4_CHO_2_19$human_start <=18000000,]
CHO_b_18000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=18000000& isolated_HSA_4_CHO_2_19$human_start <=19500000,]
CHO_b_19500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=19500000& isolated_HSA_4_CHO_2_19$human_start <=21000000,]
CHO_b_24000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=24000000& isolated_HSA_4_CHO_2_19$human_start <=25500000,]
CHO_b_153000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=153000000& isolated_HSA_4_CHO_2_19$human_start <=154500000,]
CHO_b_154500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=154500000& isolated_HSA_4_CHO_2_19$human_start <=156000000,]
CHO_b_177000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=177000000& isolated_HSA_4_CHO_2_19$human_start <=178500000,]
CHO_b_178500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=178500000& isolated_HSA_4_CHO_2_19$human_start <=180000000,]
CHO_b_183000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=183000000& isolated_HSA_4_CHO_2_19$human_start <=184500000,]
CHO_b_184500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=184500000& isolated_HSA_4_CHO_2_19$human_start <=186000000,]
CHO_b_186000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=186000000& isolated_HSA_4_CHO_2_19$human_start <=187500000,]
CHO_b_187500000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=187500000& isolated_HSA_4_CHO_2_19$human_start <=189000000,]
CHO_b_189000000_window <- isolated_HSA_4_CHO_2_19[isolated_HSA_4_CHO_2_19$human_end >=189000000& isolated_HSA_4_CHO_2_19$human_start <=190500000,]

# human chr 8
HSA_8_CHO_2_19 <- dplyr::filter(HSA_CHO_coords, grepl(8,Human))
isolated_HSA_8_CHO_2_19 <- dplyr::filter(HSA_8_CHO_2_19, grepl("chr2|chr19",Sloth))
isolated_HSA_8_CHO_2_19 <- data.frame(isolated_HSA_8_CHO_2_19)
colnames(isolated_HSA_8_CHO_2_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_8_CHO_2_19 <- dplyr::filter(isolated_HSA_8_CHO_2_19, grepl("^8$",human_chr))

CHO_d_1500000_window <- isolated_HSA_8_CHO_2_19[isolated_HSA_8_CHO_2_19$human_end >=1500000& isolated_HSA_8_CHO_2_19$human_start <=9000000,]

# identifying recombination rate category in sloth
c_237415057_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start =  237415057, end = 237752901))
c_242328677_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 242328677, end =243166415))
c_237754286_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 237754286, end =239290932))
c_239371253_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 239371253, end =240452390))
c_240669176_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start =  240669176, end = 242024782))
c_231729429_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 231729429, end =233338306))
c_228434720_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 228434720, end =229978633))
c_226842954_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 226842954, end =228370529))
c_225173548_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 225173548, end =226747803))
c_220353373_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 220353373, end =221950427))
c_80125069_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 80125069, end =81016818))
c_78277922_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 78277922, end =79673294))
c_53882792_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 53882792, end =55074996))
c_52506438_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 52506438, end =53870542))
c_47530791_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 47530791, end =49124057))
c_45858863_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 45858863, end =47483670))
c_44495639_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 44495639, end =45830735))
c_43006062_AEK2_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 43006062, end =44485384))
c_37028234_AEK2_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 37028234, end =40988258))

subsetByOverlaps(CHO_2_19_granges,c_237415057_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_242328677_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_237754286_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_239371253_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_240669176_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_231729429_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_228434720_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_226842954_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_225173548_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_220353373_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_80125069_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_78277922_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_53882792_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_52506438_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_47530791_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_45858863_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_44495639_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_43006062_AEK2_CHO)
subsetByOverlaps(CHO_2_19_granges,c_37028234_AEK2_CHO)


###### Ancestral Chromosome 3 (human 3/21) ############################################## 

# narrowing down to collinear chromosomes

FCA_A2_C2 <- rbind(FCA_chrA2_ordered,FCA_chrC2_ordered)

FCA_A2_C2_granges <- toGRanges(FCA_A2_C2,start=FCA_A2_C2$start,end=FCA_A2_C2$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_6_granges <- toGRanges(CHO_chr6_ordered,start=CHO_chr6_ordered$start,end=CHO_chr6_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_3_21_FCA_A2_C2 <- dplyr::filter(HSA_FCA_coords, grepl(3,Human))
isolated_HSA_3_21_FCA_A2_C2 <- dplyr::filter(HSA_3_21_FCA_A2_C2, grepl("chrC2|chrA2",Cat))
isolated_HSA_3_21_FCA_A2_C2 <- data.frame(isolated_HSA_3_21_FCA_A2_C2)
colnames(isolated_HSA_3_21_FCA_A2_C2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_3_21_FCA_A2_C2 <- dplyr::filter(isolated_HSA_3_21_FCA_A2_C2, grepl("^3$",human_chr))

b_33000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=33000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=34500000,]
b_39000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=39000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=40500000,]
b_46500000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=46500000& isolated_HSA_3_21_FCA_A2_C2$human_start <=48000000,]
b_48000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=48000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=49500000,]
b_49500000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=49500000& isolated_HSA_3_21_FCA_A2_C2$human_start <=51000000,]
b_51000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=51000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=52500000,]
b_52500000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=52500000& isolated_HSA_3_21_FCA_A2_C2$human_start <=54000000,]
b_57000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=57000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=58500000,]
b_69000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=69000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=70500000,]
b_99000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=99000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=100500000,]
b_123000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=123000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=124500000,]
b_129000000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=129000000& isolated_HSA_3_21_FCA_A2_C2$human_start <=130500000,]
b_136500000_window <- isolated_HSA_3_21_FCA_A2_C2[isolated_HSA_3_21_FCA_A2_C2$human_end >=136500000& isolated_HSA_3_21_FCA_A2_C2$human_start <=138000000,]

# identifying recombination rate category in cat
c_155432620_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 155432620, end =156882793))
c_148952190_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 148952190, end =151524315))
c_16500000_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 16500000, end =17409716))
c_17413519_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 17413519, end =18584555))
c_18623427_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 18623427, end =19830805))
c_19978879_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 19978879, end =21131434))
c_21137703_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 21137703, end =22446169))
c_25154298_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 25154298, end =26421165))
c_36185965_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 36185965, end =37733118))
c_46862826_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 46862826, end =48182042))
c_68425458_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 68425458, end =69909199))
c_53913911_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 53913911, end =54472285))
c_56886232_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 56886232, end =57170321))
c_131921252_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 131921252, end =132181809))
c_124992330_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 124992330, end =126390226))

subsetByOverlaps(FCA_A2_C2_granges,c_155432620_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_148952190_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_16500000_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_17413519_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_18623427_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_19978879_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_21137703_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_25154298_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_36185965_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_46862826_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_68425458_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_53913911_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_56886232_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_131921252_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_124992330_AEK3_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_3_21_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(3,Human))
isolated_HSA_3_21_OAF_2 <- dplyr::filter(HSA_3_21_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_3_21_OAF_2 <- data.frame(isolated_HSA_3_21_OAF_2)
colnames(isolated_HSA_3_21_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_3_21_OAF_2 <- dplyr::filter(isolated_HSA_3_21_OAF_2, grepl("^3$",human_chr))

OAF_b_33000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=33000000& isolated_HSA_3_21_OAF_2$human_start <=34500000,]
OAF_b_39000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=39000000& isolated_HSA_3_21_OAF_2$human_start <=40500000,]
OAF_b_46500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=46500000& isolated_HSA_3_21_OAF_2$human_start <=48000000,]
OAF_b_48000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=48000000& isolated_HSA_3_21_OAF_2$human_start <=49500000,]
OAF_b_49500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=49500000& isolated_HSA_3_21_OAF_2$human_start <=51000000,]
OAF_b_51000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=51000000& isolated_HSA_3_21_OAF_2$human_start <=52500000,]
OAF_b_52500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=52500000& isolated_HSA_3_21_OAF_2$human_start <=54000000,]
OAF_b_57000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=57000000& isolated_HSA_3_21_OAF_2$human_start <=58500000,]
OAF_b_69000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=69000000& isolated_HSA_3_21_OAF_2$human_start <=70500000,]
OAF_b_99000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=99000000& isolated_HSA_3_21_OAF_2$human_start <=100500000,]
OAF_b_123000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=123000000& isolated_HSA_3_21_OAF_2$human_start <=124500000,]
OAF_b_129000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=129000000& isolated_HSA_3_21_OAF_2$human_start <=130500000,]
OAF_b_136500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=136500000& isolated_HSA_3_21_OAF_2$human_start <=138000000,]

# identifying recombination rate category in aardvark
c_152327834_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 152327834, end =154199736))
c_143885044_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 143885044, end =145908596))
c_135807568_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 135807568, end =136843348))
c_134626349_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 134626349, end =135719116))
c_133885533_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 133885533, end =134572430))
c_132862055_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 132862055, end =133692036))
c_130674193_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 130674193, end =132838003))
c_123560549_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 123560549, end =125364823))
c_105197071_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 105197071, end =107399482))
c_320706614_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 320706614, end =322989263))
c_282175636_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 282175636, end =284474594))
c_86156551_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 86156551, end =86934730))
c_94075361_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 94075361, end =94818344))
c_180334907_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 180334907, end =180836542))
c_189163277_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 189163277, end =191220228))

subsetByOverlaps(OAF_2_granges,c_152327834_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_143885044_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_135807568_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_134626349_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_133885533_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_132862055_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_130674193_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_123560549_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_105197071_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_320706614_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_282175636_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_86156551_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_94075361_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_180334907_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_189163277_AEK3_OAF)

# gathering coordinates for low regions between human and sloth
HSA_3_CHO_6 <- dplyr::filter(HSA_CHO_coords, grepl(3,Human))
isolated_HSA_3_CHO_6 <- dplyr::filter(HSA_3_CHO_6, grepl("chr6",Sloth))
isolated_HSA_3_CHO_6 <- data.frame(isolated_HSA_3_CHO_6)
colnames(isolated_HSA_3_CHO_6) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_3_CHO_6 <- dplyr::filter(isolated_HSA_3_CHO_6, grepl("^3$",human_chr))

CHO_b_33000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=33000000& isolated_HSA_3_CHO_6$human_start <=34500000,]
CHO_b_39000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=39000000& isolated_HSA_3_CHO_6$human_start <=40500000,]
CHO_b_46500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=46500000& isolated_HSA_3_CHO_6$human_start <=48000000,]
CHO_b_48000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=48000000& isolated_HSA_3_CHO_6$human_start <=49500000,]
CHO_b_49500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=49500000& isolated_HSA_3_CHO_6$human_start <=51000000,]
CHO_b_51000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=51000000& isolated_HSA_3_CHO_6$human_start <=52500000,]
CHO_b_52500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=52500000& isolated_HSA_3_CHO_6$human_start <=54000000,]
CHO_b_57000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=57000000& isolated_HSA_3_CHO_6$human_start <=58500000,]
CHO_b_69000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=69000000& isolated_HSA_3_CHO_6$human_start <=70500000,]
CHO_b_99000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=99000000& isolated_HSA_3_CHO_6$human_start <=100500000,]
CHO_b_123000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=123000000& isolated_HSA_3_CHO_6$human_start <=124500000,]
CHO_b_129000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=129000000& isolated_HSA_3_CHO_6$human_start <=130500000,]
CHO_b_136500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=136500000& isolated_HSA_3_CHO_6$human_start <=138000000,]

# identifying recombination rate category in sloth
c_60826848_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 60826848, end =62574419))
c_55171808_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 55171808, end =56294405))
c_48061002_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 48061002, end =49500000))
c_46475357_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 46475357, end =48026881))
c_45223953_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 45223953, end =46415738))
c_43637144_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 43637144, end =44935515))
c_41956984_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 41956984, end =43619350))
c_37114180_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 37114180, end =38622555))
c_24508629_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 24508629, end =26059510))
c_182124043_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 182124043, end =183753713))
c_155414334_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 155414334, end =157080405))
c_3440892_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 3440892, end =7007833))
c_81233209_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 81233209, end =81333002))
c_87804200_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 87804200, end =89371353))

subsetByOverlaps(CHO_6_granges,c_60826848_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_55171808_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_48061002_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_46475357_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_45223953_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_43637144_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_41956984_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_37114180_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_24508629_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_182124043_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_155414334_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_3440892_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_81233209_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_87804200_AEK3_CHO)

# gathering coordinates for high regions between human and cat

# human chr 3
HSA_3_FCA_A2_C2 <- dplyr::filter(HSA_FCA_coords, grepl(3,Human))
isolated_HSA_3_FCA_A2_C2 <- dplyr::filter(HSA_3_FCA_A2_C2, grepl("chrC2|chrA2",Cat))
isolated_HSA_3_FCA_A2_C2 <- data.frame(isolated_HSA_3_FCA_A2_C2)
colnames(isolated_HSA_3_FCA_A2_C2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

three_4500000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=4500000& isolated_HSA_3_FCA_A2_C2$human_start <=6000000,]
three_7500000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=7500000& isolated_HSA_3_FCA_A2_C2$human_start <=9000000,]
three_147000000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=147000000& isolated_HSA_3_FCA_A2_C2$human_start <=148500000,]
three_171000000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=171000000& isolated_HSA_3_FCA_A2_C2$human_start <=172500000,]
three_192000000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=192000000& isolated_HSA_3_FCA_A2_C2$human_start <=193500000,]
three_193500000_window <- isolated_HSA_3_FCA_A2_C2[isolated_HSA_3_FCA_A2_C2$human_end >=193500000& isolated_HSA_3_FCA_A2_C2$human_start <=195000000,]

# human chr 21
HSA_21_FCA_A2_C2 <- dplyr::filter(HSA_FCA_coords, grepl(21,Human))
isolated_HSA_21_FCA_A2_C2 <- dplyr::filter(HSA_21_FCA_A2_C2, grepl("chrC2",Cat))
isolated_HSA_21_FCA_A2_C2 <- data.frame(isolated_HSA_21_FCA_A2_C2)
colnames(isolated_HSA_21_FCA_A2_C2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

twentyone_13500000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=13500000& isolated_HSA_21_FCA_A2_C2$human_start <=15000000,]
twentyone_16500000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=16500000& isolated_HSA_21_FCA_A2_C2$human_start <=18000000,]
twentyone_18000000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=18000000& isolated_HSA_21_FCA_A2_C2$human_start <=19500000,]
twentyone_22500000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=22500000& isolated_HSA_21_FCA_A2_C2$human_start <=24000000,]
twentyone_25500000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=25500000& isolated_HSA_21_FCA_A2_C2$human_start <=27000000,]
twentyone_27000000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=27000000& isolated_HSA_21_FCA_A2_C2$human_start <=28500000,]
twentyone_36000000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=36000000& isolated_HSA_21_FCA_A2_C2$human_start <=37500000,]
twentyone_42000000_window <- isolated_HSA_21_FCA_A2_C2[isolated_HSA_21_FCA_A2_C2$human_end >=42000000& isolated_HSA_21_FCA_A2_C2$human_start <=43500000,]

# identifying recombination rate category in cat
c_46287246_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 46287246, end =47619363))
c_49068718_AEK3_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 49068718, end =50465137))
c_115426156_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 115426156, end =116763260))
c_93570107_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 93570107, end =94971405))
c_74861309_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 74861309, end =76149718))
c_73590224_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 73590224, end =74847968))
c_28489315_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 28489315, end =29195481))
c_25909127_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 25909127, end =27087279))
c_24600453_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 24600453, end =25881128))
c_20611636_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 20611636, end =21839307))
c_17823505_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 17823505, end =19117540))
c_16480402_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 16480402, end =17765040))
c_8077641_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 8077641, end =9517895))
c_2909934_AEK3_FCA <- GRanges(seqnames = 'FCA_chrC2', ranges = IRanges(start = 2909934, end =4014482))

subsetByOverlaps(FCA_A2_C2_granges,c_46287246_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_49068718_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_115426156_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_93570107_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_74861309_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_73590224_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_28489315_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_25909127_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_24600453_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_20611636_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_17823505_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_16480402_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_8077641_AEK3_FCA)
subsetByOverlaps(FCA_A2_C2_granges,c_2909934_AEK3_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 3
HSA_3_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(3,Human))
isolated_HSA_3_OAF_2 <- dplyr::filter(HSA_3_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_3_OAF_2 <- data.frame(isolated_HSA_3_OAF_2)
colnames(isolated_HSA_3_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_3_OAF_2 <- dplyr::filter(isolated_HSA_3_OAF_2, grepl("^3$",human_chr))

OAF_b_4500000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=4500000& isolated_HSA_3_OAF_2$human_start <=6000000,]
OAF_b_7500000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=7500000& isolated_HSA_3_OAF_2$human_start <=9000000,]
OAF_b_147000000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=147000000& isolated_HSA_3_OAF_2$human_start <=148500000,]
OAF_b_171000000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=171000000& isolated_HSA_3_OAF_2$human_start <=172500000,]
OAF_b_192000000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=192000000& isolated_HSA_3_OAF_2$human_start <=193500000,]
OAF_b_193500000_window <- isolated_HSA_3_OAF_2[isolated_HSA_3_OAF_2$human_end >=193500000& isolated_HSA_3_OAF_2$human_start <=195000000,]

# human chr 21
HSA_3_21_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(21,Human))
isolated_HSA_3_21_OAF_2 <- dplyr::filter(HSA_3_21_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_3_21_OAF_2 <- data.frame(isolated_HSA_3_21_OAF_2)
colnames(isolated_HSA_3_21_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_13500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=13500000& isolated_HSA_3_21_OAF_2$human_start <=15000000,]
OAF_b_16500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=16500000& isolated_HSA_3_21_OAF_2$human_start <=18000000,]
OAF_b_18000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=18000000& isolated_HSA_3_21_OAF_2$human_start <=19500000,]
OAF_b_22500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=22500000& isolated_HSA_3_21_OAF_2$human_start <=24000000,]
OAF_b_25500000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=25500000& isolated_HSA_3_21_OAF_2$human_start <=27000000,]
OAF_b_27000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=27000000& isolated_HSA_3_21_OAF_2$human_start <=28500000,]
OAF_b_36000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=36000000& isolated_HSA_3_21_OAF_2$human_start <=37500000,]
OAF_b_42000000_window <- isolated_HSA_3_21_OAF_2[isolated_HSA_3_21_OAF_2$human_end >=42000000& isolated_HSA_3_21_OAF_2$human_start <=43500000,]

# identifying recombination rate category in aardvark
c_77843416_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 77843416, end =79774362))
c_82107359_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 82107359, end =83675039))
c_100064470_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 100064470, end =100186362))
c_204863723_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 204863723, end =207066239))
c_240399562_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 240399562, end =242527193))
c_271865417_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 271865417, end =273911082))
c_273937520_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 273937520, end =275943475))
c_357436908_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 357436908, end =358292182))
c_361160518_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 361160518, end =363486305))
c_363515251_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 363515251, end =366188623))
c_372323757_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 372323757, end =374937590))
c_378136522_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 378136522, end =380421527))
c_380619876_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 380619876, end =382817785))
c_396498388_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 396498388, end =398828905))
c_406690410_AEK3_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 406690410, end =409126545))

subsetByOverlaps(OAF_2_granges,c_77843416_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_82107359_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_100064470_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_204863723_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_240399562_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_271865417_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_273937520_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_357436908_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_361160518_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_363515251_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_372323757_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_378136522_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_380619876_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_396498388_AEK3_OAF)
subsetByOverlaps(OAF_2_granges,c_406690410_AEK3_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 3
HSA_3_CHO_6 <- dplyr::filter(HSA_CHO_coords, grepl(3,Human))
isolated_HSA_3_CHO_6 <- dplyr::filter(HSA_3_CHO_6, grepl("chr6",Sloth))
isolated_HSA_3_CHO_6 <- data.frame(isolated_HSA_3_CHO_6)
colnames(isolated_HSA_3_CHO_6) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

three_4500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=4500000& isolated_HSA_3_CHO_6$human_start <=6000000,]
three_7500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=7500000& isolated_HSA_3_CHO_6$human_start <=9000000,]
three_147000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=147000000& isolated_HSA_3_CHO_6$human_start <=148500000,]
three_171000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=171000000& isolated_HSA_3_CHO_6$human_start <=172500000,]
three_192000000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=192000000& isolated_HSA_3_CHO_6$human_start <=193500000,]
three_193500000_window <- isolated_HSA_3_CHO_6[isolated_HSA_3_CHO_6$human_end >=193500000& isolated_HSA_3_CHO_6$human_start <=195000000,]

# human chr 21
HSA_21_CHO_6 <- dplyr::filter(HSA_CHO_coords, grepl(21,Human))
isolated_HSA_21_CHO_6 <- dplyr::filter(HSA_21_CHO_6, grepl("chr6",Sloth))
isolated_HSA_21_CHO_6 <- data.frame(isolated_HSA_21_CHO_6)
colnames(isolated_HSA_21_CHO_6) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

twentyone_13500000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=13500000& isolated_HSA_21_CHO_6$human_start <=15000000,]
twentyone_16500000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=16500000& isolated_HSA_21_CHO_6$human_start <=18000000,]
twentyone_18000000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=18000000& isolated_HSA_21_CHO_6$human_start <=19500000,]
twentyone_22500000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=22500000& isolated_HSA_21_CHO_6$human_start <=24000000,]
twentyone_25500000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=25500000& isolated_HSA_21_CHO_6$human_start <=27000000,]
twentyone_27000000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=27000000& isolated_HSA_21_CHO_6$human_start <=28500000,]
twentyone_36000000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=36000000& isolated_HSA_21_CHO_6$human_start <=37500000,]
twentyone_42000000_window <- isolated_HSA_21_CHO_6[isolated_HSA_21_CHO_6$human_end >=42000000& isolated_HSA_21_CHO_6$human_start <=43500000,]

# identifying recombination rate category in sloth
c_13607376_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 13607376, end =14922450))
c_10453195_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 10453195, end =11986184))
c_98860343_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 98860343, end =100531455))
c_124761412_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 124761412, end =126299852))
c_147452633_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 147452633, end =148963552))
c_148976011_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 148976011, end =150417193))
c_207735072_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 207735072, end =208313107))
c_209997983_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 209997983, end =211500703))
c_211507360_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 211507360, end =213146843))
c_216793651_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 216793651, end = 218758900))
c_220869494_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 220869494, end =222457568))
c_222561260_AEK3_CHO <- GRanges(seqnames = 'CHO_chr6', ranges = IRanges(start = 222561260, end =224164093))

subsetByOverlaps(CHO_6_granges,c_13607376_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_10453195_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_98860343_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_124761412_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_147452633_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_148976011_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_207735072_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_209997983_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_211507360_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_216793651_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_220869494_AEK3_CHO)
subsetByOverlaps(CHO_6_granges,c_222561260_AEK3_CHO)

###### Ancestral Chromosome 4 (human 5) ############################################## 

# narrowing down to collinear chromosomes

FCA_A1_granges <- toGRanges(FCA_chrA1_ordered,start=FCA_chrA1_ordered$start,end=FCA_chrA1_ordered$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_3_granges <- toGRanges(CHO_chr3_ordered,start=CHO_chr3_ordered$start,end=CHO_chr3_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_5_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl(5,Human))
isolated_HSA_5_FCA_A1 <- dplyr::filter(HSA_5_FCA_A1, grepl("chrA1",Cat))
isolated_HSA_5_FCA_A1 <- data.frame(isolated_HSA_5_FCA_A1)
colnames(isolated_HSA_5_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

b_40500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=40500000& isolated_HSA_5_FCA_A1$human_start <=42000000,]
b_60000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=60000000& isolated_HSA_5_FCA_A1$human_start <=61500000,]
b_63000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=63000000& isolated_HSA_5_FCA_A1$human_start <=64500000,]
b_64500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=64500000& isolated_HSA_5_FCA_A1$human_start <=66000000,]
b_69000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=69000000& isolated_HSA_5_FCA_A1$human_start <=69208379,]
b_87000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=87000000& isolated_HSA_5_FCA_A1$human_start <=88500000,]
b_90000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=90000000& isolated_HSA_5_FCA_A1$human_start <=91500000,]
b_93000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=93000000& isolated_HSA_5_FCA_A1$human_start <=94500000,]
b_97500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=97500000& isolated_HSA_5_FCA_A1$human_start <=99000000,]
b_99000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=99000000& isolated_HSA_5_FCA_A1$human_start <=100500000,]
b_102000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=102000000& isolated_HSA_5_FCA_A1$human_start <=103500000,]
b_111000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=111000000& isolated_HSA_5_FCA_A1$human_start <=112500000,]
b_118500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=118500000& isolated_HSA_5_FCA_A1$human_start <=120000000,]
b_127500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=127500000& isolated_HSA_5_FCA_A1$human_start <=129000000,]
b_130500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=130500000& isolated_HSA_5_FCA_A1$human_start <=132000000,]
b_136500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=136500000& isolated_HSA_5_FCA_A1$human_start <=138000000,]
b_138000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=138000000& isolated_HSA_5_FCA_A1$human_start <=139500000,]
b_156000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=156000000& isolated_HSA_5_FCA_A1$human_start <=157500000,]

# identifying recombination rate category in cat
c_205363499_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 205363499, end =206535399))
c_127891252_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 127891252, end =129104300))
c_130392369_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 130392369, end =131582402))
c_131590381_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 131590381, end =132872841))
c_135539190_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 135539190, end =135686598))
c_149613734_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 149613734, end =150857913))
c_152204722_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 152204722, end =153497048))
c_154971597_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 154971597, end =156260759))
c_158914233_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 158914233, end =159999040))
c_160091571_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 160091571, end =161313588))
c_162582094_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 162582094, end =163852090))
c_170504356_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 170504356, end =171737183))
c_96982008_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 96982008, end =98195328))
c_105000000_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 105000000, end =106256839))
c_107561546_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 107561546, end =108759296))
c_112910188_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 112910188, end =114242170))
c_114256485_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 114256485, end =115433773))
c_190068139_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 190068139, end =191301046))

subsetByOverlaps(FCA_A1_granges,c_205363499_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_127891252_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_130392369_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_131590381_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_135539190_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_149613734_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_152204722_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_154971597_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_158914233_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_160091571_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_162582094_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_170504356_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_96982008_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_105000000_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_107561546_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_112910188_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_114256485_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_190068139_AEK4_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_5_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(5,Human))
isolated_HSA_5_OAF_2 <- dplyr::filter(HSA_5_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_5_OAF_2 <- data.frame(isolated_HSA_5_OAF_2)
colnames(isolated_HSA_5_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_40500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=40500000& isolated_HSA_5_OAF_2$human_start <=42000000,]
OAF_b_60000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=60000000& isolated_HSA_5_OAF_2$human_start <=61500000,]
OAF_b_63000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=63000000& isolated_HSA_5_OAF_2$human_start <=64500000,]
OAF_b_64500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=64500000& isolated_HSA_5_OAF_2$human_start <=66000000,]
OAF_b_69000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=69000000& isolated_HSA_5_OAF_2$human_start <=69208379,]
OAF_b_87000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=87000000& isolated_HSA_5_OAF_2$human_start <=88500000,]
OAF_b_90000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=90000000& isolated_HSA_5_OAF_2$human_start <=91500000,]
OAF_b_93000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=93000000& isolated_HSA_5_OAF_2$human_start <=94500000,]
OAF_b_97500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=97500000& isolated_HSA_5_OAF_2$human_start <=99000000,]
OAF_b_99000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=99000000& isolated_HSA_5_OAF_2$human_start <=100500000,]
OAF_b_102000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=102000000& isolated_HSA_5_OAF_2$human_start <=103500000,]
OAF_b_111000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=111000000& isolated_HSA_5_OAF_2$human_start <=112500000,]
OAF_b_118500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=118500000& isolated_HSA_5_OAF_2$human_start <=120000000,]
OAF_b_127500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=127500000& isolated_HSA_5_OAF_2$human_start <=129000000,]
OAF_b_130500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=130500000& isolated_HSA_5_OAF_2$human_start <=132000000,]
OAF_b_136500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=136500000& isolated_HSA_5_OAF_2$human_start <=138000000,]
OAF_b_138000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=138000000& isolated_HSA_5_OAF_2$human_start <=139500000,]
OAF_b_156000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=156000000& isolated_HSA_5_OAF_2$human_start <=157500000,]

# identifying recombination rate category in aardvark
c_648403036_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 648403036, end =650810555))
c_623456888_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 623456888, end =625908075))
c_618444509_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 618444509, end =620984384))
c_615736831_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 615736831, end =618328401))
c_610406888_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 610406888, end =610667065))
c_580064800_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 580064800, end =582685484))
c_575253161_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 575253161, end =577582339))
c_570190595_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 570190595, end =572363774))
c_562848242_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 562848242, end =565006624))
c_559775641_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 559775641, end =562707814))
c_554379151_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 554379151, end =557582592))
c_539356930_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 539356930, end =541469197))
c_525752578_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 525752578, end =528208977))
c_510097613_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 510097613, end =512600000))
c_505748779_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 505748779, end =507950042))
c_495798293_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 495798293, end =498282229))
c_493670326_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 493670326, end =495776155))
c_464959805_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 464959805, end =467097294))

subsetByOverlaps(OAF_2_granges,c_648403036_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_623456888_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_618444509_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_615736831_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_610406888_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_580064800_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_575253161_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_570190595_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_562848242_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_559775641_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_554379151_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_539356930_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_525752578_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_510097613_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_505748779_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_495798293_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_493670326_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_464959805_AEK4_OAF)

# gathering coordinates for low regions between human and sloth
HSA_5_CHO_3 <- dplyr::filter(HSA_CHO_coords, grepl(5,Human))
isolated_HSA_5_CHO_3 <- dplyr::filter(HSA_5_CHO_3, grepl("chr3",Sloth))
isolated_HSA_5_CHO_3 <- data.frame(isolated_HSA_5_CHO_3)
colnames(isolated_HSA_5_CHO_3) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_40500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=40500000& isolated_HSA_5_CHO_3$human_start <=42000000,]
CHO_b_60000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=60000000& isolated_HSA_5_CHO_3$human_start <=61500000,]
CHO_b_63000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=63000000& isolated_HSA_5_CHO_3$human_start <=64500000,]
CHO_b_64500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=64500000& isolated_HSA_5_CHO_3$human_start <=66000000,]
CHO_b_69000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=69000000& isolated_HSA_5_CHO_3$human_start <=69208379,]
CHO_b_87000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=87000000& isolated_HSA_5_CHO_3$human_start <=88500000,]
CHO_b_90000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=90000000& isolated_HSA_5_CHO_3$human_start <=91500000,]
CHO_b_93000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=93000000& isolated_HSA_5_CHO_3$human_start <=94500000,]
CHO_b_97500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=97500000& isolated_HSA_5_CHO_3$human_start <=99000000,]
CHO_b_99000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=99000000& isolated_HSA_5_CHO_3$human_start <=100500000,]
CHO_b_102000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=102000000& isolated_HSA_5_CHO_3$human_start <=103500000,]
CHO_b_111000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=111000000& isolated_HSA_5_CHO_3$human_start <=112500000,]
CHO_b_118500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=118500000& isolated_HSA_5_CHO_3$human_start <=120000000,]
CHO_b_127500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=127500000& isolated_HSA_5_CHO_3$human_start <=129000000,]
CHO_b_130500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=130500000& isolated_HSA_5_CHO_3$human_start <=132000000,]
CHO_b_136500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=136500000& isolated_HSA_5_CHO_3$human_start <=138000000,]
CHO_b_138000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=138000000& isolated_HSA_5_CHO_3$human_start <=139500000,]
CHO_b_156000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=156000000& isolated_HSA_5_CHO_3$human_start <=157500000,]

# identifying recombination rate category in sloth
c_150984807_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 150984807, end =152517172))
c_134492235_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 134492235, end =136056010))
c_131142009_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 131142009, end =132769212))
c_129012831_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 129012831, end =130908370))
c_125460684_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 125460684, end =125703368))
c_105273861_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 105273861, end =106883238))
c_102237602_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 102237602, end =103738232))
c_98959637_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 98959637, end =100457742))
c_94389252_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 94389252, end =95759537))
c_92663058_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 92663058, end =94296984))
c_89271466_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 89271466, end =90760840))
c_79320017_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 79320017, end =80914962))
c_71009547_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 71009547, end =72449223))
c_61415677_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 61415677, end =62760000))
c_58211663_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 58211663, end =59973288))
c_51254608_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 51254608, end =52875716))
c_49725079_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 49725079, end =51239622))
c_18814604_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 18814604, end =20241444))

subsetByOverlaps(CHO_3_granges,c_150984807_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_134492235_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_131142009_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_129012831_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_125460684_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_105273861_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_102237602_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_98959637_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_94389252_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_92663058_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_89271466_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_79320017_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_71009547_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_61415677_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_58211663_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_51254608_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_49725079_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_18814604_AEK4_CHO)

# gathering coordinates for high regions between human and cat
HSA_5_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl(5,Human))
isolated_HSA_5_FCA_A1 <- dplyr::filter(HSA_5_FCA_A1, grepl("chrA1",Cat))
isolated_HSA_5_FCA_A1 <- data.frame(isolated_HSA_5_FCA_A1)
colnames(isolated_HSA_5_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

b_3000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=3000000& isolated_HSA_5_FCA_A1$human_start <=4500000,]
b_4500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=4500000& isolated_HSA_5_FCA_A1$human_start <=6000000,]
b_7500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=7500000& isolated_HSA_5_FCA_A1$human_start <=9000000,]
b_9000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=9000000& isolated_HSA_5_FCA_A1$human_start <=10500000,]
b_13500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=13500000& isolated_HSA_5_FCA_A1$human_start <=15000000,]
b_22500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=22500000& isolated_HSA_5_FCA_A1$human_start <=24000000,]
b_30000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=30000000& isolated_HSA_5_FCA_A1$human_start <=31500000,]
b_75000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=75000000& isolated_HSA_5_FCA_A1$human_start <=76500000,]
b_79500000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=79500000& isolated_HSA_5_FCA_A1$human_start <=81000000,]
b_108000000_window <- isolated_HSA_5_FCA_A1[isolated_HSA_5_FCA_A1$human_end >=108000000& isolated_HSA_5_FCA_A1$human_start <=109500000,]

# identifying recombination rate category in cat
c_236109663_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 236109663, end =237314706))
c_234960292_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 234960292, end =236074285))
c_232746852_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 232746852, end =233654752))
c_231112043_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 231112043, end =232337220))
c_227111586_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 227111586, end =228444317))
c_220000683_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 220000683, end =221155747))
c_213932369_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 213932369, end =215227385))
c_139344442_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 139344442, end =140497338))
c_143290015_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 143290015, end =144473196))
c_167957918_AEK4_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 167957918, end =169282089))

subsetByOverlaps(FCA_A1_granges,c_236109663_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_234960292_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_232746852_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_231112043_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_227111586_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_220000683_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_213932369_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_139344442_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_143290015_AEK4_FCA)
subsetByOverlaps(FCA_A1_granges,c_167957918_AEK4_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_5_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(5,Human))
isolated_HSA_5_OAF_2 <- dplyr::filter(HSA_5_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_5_OAF_2 <- data.frame(isolated_HSA_5_OAF_2)
colnames(isolated_HSA_5_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_3000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=3000000& isolated_HSA_5_OAF_2$human_start <=4500000,]
OAF_b_4500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=4500000& isolated_HSA_5_OAF_2$human_start <=6000000,]
OAF_b_7500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=7500000& isolated_HSA_5_OAF_2$human_start <=9000000,]
OAF_b_9000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=9000000& isolated_HSA_5_OAF_2$human_start <=10500000,]
OAF_b_13500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=13500000& isolated_HSA_5_OAF_2$human_start <=15000000,]
OAF_b_22500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=22500000& isolated_HSA_5_OAF_2$human_start <=24000000,]
OAF_b_30000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=30000000& isolated_HSA_5_OAF_2$human_start <=31500000,]
OAF_b_75000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=75000000& isolated_HSA_5_OAF_2$human_start <=76500000,]
OAF_b_79500000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=79500000& isolated_HSA_5_OAF_2$human_start <=81000000,]
OAF_b_108000000_window <- isolated_HSA_5_OAF_2[isolated_HSA_5_OAF_2$human_end >=108000000& isolated_HSA_5_OAF_2$human_start <=109500000,]

# identifying recombination rate category in aardvark
c_699675344_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 699675344, end =702268014))
c_702351743_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 702351743, end =704667252))
c_690166047_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 690166047, end =692219268))
c_677033877_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 677033877, end =678291224))
c_664253585_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 664253585, end =665845283))
c_601770878_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 601770878, end =603648954))
c_594261429_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 594261429, end =596626398))
c_544436472_AEK4_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 544436472, end =546778236))

subsetByOverlaps(OAF_2_granges,c_699675344_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_702351743_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_690166047_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_677033877_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_664253585_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_601770878_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_594261429_AEK4_OAF)
subsetByOverlaps(OAF_2_granges,c_544436472_AEK4_OAF)

# gathering coordinates for high regions between human and sloth
HSA_5_CHO_3 <- dplyr::filter(HSA_CHO_coords, grepl(5,Human))
isolated_HSA_5_CHO_3 <- dplyr::filter(HSA_5_CHO_3, grepl("chr3",Sloth))
isolated_HSA_5_CHO_3 <- data.frame(isolated_HSA_5_CHO_3)
colnames(isolated_HSA_5_CHO_3) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_3000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=3000000& isolated_HSA_5_CHO_3$human_start <=4500000,]
CHO_b_4500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=4500000& isolated_HSA_5_CHO_3$human_start <=6000000,]
CHO_b_7500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=7500000& isolated_HSA_5_CHO_3$human_start <=9000000,]
CHO_b_9000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=9000000& isolated_HSA_5_CHO_3$human_start <=10500000,]
CHO_b_13500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=13500000& isolated_HSA_5_CHO_3$human_start <=15000000,]
CHO_b_22500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=22500000& isolated_HSA_5_CHO_3$human_start <=24000000,]
CHO_b_30000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=30000000& isolated_HSA_5_CHO_3$human_start <=31500000,]
CHO_b_75000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=75000000& isolated_HSA_5_CHO_3$human_start <=76500000,]
CHO_b_79500000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=79500000& isolated_HSA_5_CHO_3$human_start <=81000000,]
CHO_b_108000000_window <- isolated_HSA_5_CHO_3[isolated_HSA_5_CHO_3$human_end >=108000000& isolated_HSA_5_CHO_3$human_start <=109500000,]

# identifying recombination rate category in sloth
c_192301108_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 192301108, end =193839367))
c_190657586_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 190657586, end =192149930))
c_188363970_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 188363970, end =188912899))
c_185414942_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 185414942, end =186971516))
c_180346239_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 180346239, end =181936219))
c_171070737_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 171070737, end =172529768))
c_162296248_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 162296248, end =163872047))
c_119000414_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 119000414, end =120599944))
c_113632045_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 113632045, end =115267709))
c_82533549_AEK4_CHO <- GRanges(seqnames = 'CHO_chr3', ranges = IRanges(start = 82533549, end =84339068))

subsetByOverlaps(CHO_3_granges,c_192301108_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_190657586_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_188363970_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_185414942_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_180346239_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_171070737_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_162296248_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_119000414_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_113632045_AEK4_CHO)
subsetByOverlaps(CHO_3_granges,c_82533549_AEK4_CHO)

###### Ancestral Chromosome 5 (human 14/15) ############################################## 

# narrowing down to collinear chromosomes

FCA_B3_granges <- toGRanges(FCA_chrB3_ordered,start=FCA_chrB3_ordered$start,end=FCA_chrB3_ordered$end)

OAF_5_granges <- toGRanges(OAF_chr5_ordered,start=OAF_chr5_ordered$start,end=OAF_chr5_ordered$end)

CHO_4_granges <- toGRanges(CHO_chr4_ordered,start=CHO_chr4_ordered$start,end=CHO_chr4_ordered$end)

# gathering coordinates for low regions between human and cat

# human chr 14
HSA_14_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl(14,Human))
isolated_HSA_14_FCA_B3 <- dplyr::filter(HSA_14_FCA_B3, grepl("chrB3",Cat))
isolated_HSA_14_FCA_B3 <- data.frame(isolated_HSA_14_FCA_B3)
colnames(isolated_HSA_14_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

fourteen_39000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=39000000& isolated_HSA_14_FCA_B3$human_start <=40500000,]
fourteen_45000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=45000000& isolated_HSA_14_FCA_B3$human_start <=46500000,]
fourteen_46500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=46500000& isolated_HSA_14_FCA_B3$human_start <=48000000,]
fourteen_66000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=66000000& isolated_HSA_14_FCA_B3$human_start <=67500000,]
fourteen_84000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=84000000& isolated_HSA_14_FCA_B3$human_start <=85500000,]

# human chr 15
HSA_15_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl(15,Human))
isolated_HSA_15_FCA_B3 <- dplyr::filter(HSA_15_FCA_B3, grepl("chrB3",Cat))
isolated_HSA_15_FCA_B3 <- data.frame(isolated_HSA_15_FCA_B3)
colnames(isolated_HSA_15_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

fifteen_40500000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=40500000& isolated_HSA_15_FCA_B3$human_start <=42000000,]
fifteen_54000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=54000000& isolated_HSA_15_FCA_B3$human_start <=55500000,]
fifteen_63000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=63000000& isolated_HSA_15_FCA_B3$human_start <=64500000,]
fifteen_72000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=72000000& isolated_HSA_15_FCA_B3$human_start <=73500000,]
fifteen_75000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=75000000& isolated_HSA_15_FCA_B3$human_start <=76500000,]
fifteen_76500000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=76500000& isolated_HSA_15_FCA_B3$human_start <=78000000,]
fifteen_82500000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=82500000& isolated_HSA_15_FCA_B3$human_start <=84000000,]

# identifying recombination rate category in cat
c_87847378_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 87847378, end =89118714))
c_93263645_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 93263645, end =94290486))
c_94556947_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 94556947, end =95885148))
c_111894981_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 111894981, end =113237472))
c_127961989_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 127961989, end =129247261))
c_61095070_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 61095070, end =62468280))
c_48953543_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 48953543, end =50346928))
c_40559986_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 40559986, end =41877148))
c_32470162_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 32470162, end =33765699))
c_28638030_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 28638030, end =29381731))
c_29381731_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 29381731, end = 31206046))
c_29392793_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 29392793, end =30716219))
c_3635314_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 3635314, end =4364633))

subsetByOverlaps(FCA_B3_granges,c_87847378_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_93263645_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_94556947_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_111894981_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_127961989_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_61095070_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_48953543_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_40559986_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_32470162_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_28638030_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_29381731_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_29392793_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_3635314_AEK5_FCA)

# gathering coordinates for low regions between human and aardvark

# human chr 15
HSA_14_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(14,Human))
isolated_HSA_14_OAF_5 <- dplyr::filter(HSA_14_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_14_OAF_5 <- data.frame(isolated_HSA_14_OAF_5)
colnames(isolated_HSA_14_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_14_b_39000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=39000000& isolated_HSA_14_OAF_5$human_start <=40500000,]
OAF_14_b_45000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=45000000& isolated_HSA_14_OAF_5$human_start <=46500000,]
OAF_14_b_46500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=46500000& isolated_HSA_14_OAF_5$human_start <=48000000,]
OAF_14_b_66000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=66000000& isolated_HSA_14_OAF_5$human_start <=67500000,]
OAF_14_b_84000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=84000000& isolated_HSA_14_OAF_5$human_start <=85500000,]

# human chr 14
HSA_15_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(15,Human))
isolated_HSA_15_OAF_5 <- dplyr::filter(HSA_15_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_15_OAF_5 <- data.frame(isolated_HSA_15_OAF_5)
colnames(isolated_HSA_15_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_15_b_40500000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=40500000& isolated_HSA_15_OAF_5$human_start <=42000000,]
OAF_15_b_54000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=54000000& isolated_HSA_15_OAF_5$human_start <=55500000,]
OAF_15_b_63000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=63000000& isolated_HSA_15_OAF_5$human_start <=64500000,]
OAF_15_b_72000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=72000000& isolated_HSA_15_OAF_5$human_start <=73500000,]
OAF_15_b_75000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=75000000& isolated_HSA_15_OAF_5$human_start <=76500000,]
OAF_15_b_76500000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=76500000& isolated_HSA_15_OAF_5$human_start <=78000000,]
OAF_15_b_82500000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=82500000& isolated_HSA_15_OAF_5$human_start <=84000000,]

# identifying recombination rate category in aardvark
c_270652628_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 270652628, end =272377400))
c_278738243_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 278738243, end =280079839))
c_280320307_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 280320307, end =281875060))
c_304361287_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 304361287, end =306284138))
c_325683339_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 325683339, end =327784381))
c_233608184_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 233608184, end =235168502))
c_218967732_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 218967732, end =220706101))
c_207438700_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 207438700, end =209064174))
c_198377850_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 198377850, end =199710976))
c_195303506_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 195303506, end =196090892))
c_197318216_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 197318216 , end =197468658))
c_196123826_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 196123826, end =197104979))
c_187661288_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 187661288, end =188796412))

subsetByOverlaps(OAF_5_granges,c_270652628_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_278738243_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_280320307_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_304361287_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_325683339_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_233608184_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_218967732_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_207438700_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_198377850_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_195303506_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_197318216_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_196123826_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_187661288_AEK5_OAF)

# gathering coordinates for low regions between human and sloth

# human chr 14
HSA_14_CHO_4 <- dplyr::filter(HSA_CHO_coords, grepl(14,Human))
isolated_HSA_14_CHO_4 <- dplyr::filter(HSA_14_CHO_4, grepl("chr4",Sloth))
isolated_HSA_14_CHO_4 <- data.frame(isolated_HSA_14_CHO_4)
colnames(isolated_HSA_14_CHO_4) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_14_b_39000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=39000000& isolated_HSA_14_CHO_4$human_start <=40500000,]
CHO_14_b_45000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=45000000& isolated_HSA_14_CHO_4$human_start <=46500000,]
CHO_14_b_46500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=46500000& isolated_HSA_14_CHO_4$human_start <=48000000,]
CHO_14_b_66000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=66000000& isolated_HSA_14_CHO_4$human_start <=67500000,]
CHO_14_b_84000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=84000000& isolated_HSA_14_CHO_4$human_start <=85500000,]

# human chr 15
HSA_15_CHO_4 <- dplyr::filter(HSA_CHO_coords, grepl(15,Human))
isolated_HSA_15_CHO_4 <- dplyr::filter(HSA_15_CHO_4, grepl("chr4",Sloth))
isolated_HSA_15_CHO_4 <- data.frame(isolated_HSA_15_CHO_4)
colnames(isolated_HSA_15_CHO_4) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_15_b_40500000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=40500000& isolated_HSA_15_CHO_4$human_start <=42000000,]
CHO_15_b_54000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=54000000& isolated_HSA_15_CHO_4$human_start <=55500000,]
CHO_15_b_63000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=63000000& isolated_HSA_15_CHO_4$human_start <=64500000,]
CHO_15_b_72000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=72000000& isolated_HSA_15_CHO_4$human_start <=73500000,]
CHO_15_b_75000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=75000000& isolated_HSA_15_CHO_4$human_start <=76500000,]
CHO_15_b_76500000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=76500000& isolated_HSA_15_CHO_4$human_start <=78000000,]
CHO_15_b_82500000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=82500000& isolated_HSA_15_CHO_4$human_start <=84000000,]

# identifying recombination rate category in sloth
c_105802306_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 105802306, end =107280326))
c_112812702_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 112812702, end =114003521))
c_114534863_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 114534863, end =115971744))
c_135756410_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 135756410, end =137467584))
c_154687733_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 154687733, end =156232266))
c_71377208_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 71377208, end =72991425))
c_57017434_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 57017434, end =58579679))
c_47114343_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 47114343, end =48675503))
c_38125459_AEK6_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 38125459, end = 39647715))
c_33999326_AEK6_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 33999326, end = 34814143))
c_36200159_AEK6_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 36200159, end = 36751058))
c_34838229_AEK6_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 34838229, end = 36218252))
c_28315421_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 28315421, end =29048149))

subsetByOverlaps(CHO_4_granges,c_105802306_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_112812702_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_114534863_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_135756410_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_154687733_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_71377208_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_57017434_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_47114343_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_38125459_AEK6_CHO)
subsetByOverlaps(CHO_4_granges,c_33999326_AEK6_CHO)
subsetByOverlaps(CHO_4_granges,c_36200159_AEK6_CHO)
subsetByOverlaps(CHO_4_granges,c_34838229_AEK6_CHO)
subsetByOverlaps(CHO_4_granges,c_28315421_AEK5_CHO)

# gathering coordinates for high regions between human and cat

# human chr 14
HSA_14_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl(14,Human))
isolated_HSA_14_FCA_B3 <- dplyr::filter(HSA_14_FCA_B3, grepl("chrB3",Cat))
isolated_HSA_14_FCA_B3 <- data.frame(isolated_HSA_14_FCA_B3)
colnames(isolated_HSA_14_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

fourteen_19500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=19500000& isolated_HSA_14_FCA_B3$human_start <=21000000,]
fourteen_22500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=22500000& isolated_HSA_14_FCA_B3$human_start <=24000000,]
fourteen_25500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=25500000& isolated_HSA_14_FCA_B3$human_start <=27000000,]
fourteen_54000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=54000000& isolated_HSA_14_FCA_B3$human_start <=55500000,]
fourteen_70500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=70500000& isolated_HSA_14_FCA_B3$human_start <=72000000,]
fourteen_75000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=75000000& isolated_HSA_14_FCA_B3$human_start <=76500000,]
fourteen_87000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=87000000& isolated_HSA_14_FCA_B3$human_start <=88500000,]
fourteen_88500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=88500000& isolated_HSA_14_FCA_B3$human_start <=90000000,]
fourteen_91500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=91500000& isolated_HSA_14_FCA_B3$human_start <=93000000,]
fourteen_93000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=93000000& isolated_HSA_14_FCA_B3$human_start <=94500000,]
fourteen_99000000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=99000000& isolated_HSA_14_FCA_B3$human_start <=100500000,]
fourteen_100500000_window <- isolated_HSA_14_FCA_B3[isolated_HSA_14_FCA_B3$human_end >=100500000& isolated_HSA_14_FCA_B3$human_start <=101161492,]

# human chr 15
HSA_15_FCA_B3 <- dplyr::filter(HSA_FCA_coords, grepl(15,Human))
isolated_HSA_15_FCA_B3 <- dplyr::filter(HSA_15_FCA_B3, grepl("chrB3",Cat))
isolated_HSA_15_FCA_B3 <- data.frame(isolated_HSA_15_FCA_B3)
colnames(isolated_HSA_15_FCA_B3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

fifteen_93000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=93000000& isolated_HSA_15_FCA_B3$human_start <=94500000,]
fifteen_96000000_window <- isolated_HSA_15_FCA_B3[isolated_HSA_15_FCA_B3$human_end >=96000000& isolated_HSA_15_FCA_B3$human_start <=97500000,]

# identifying recombination rate category in cat
c_70831418_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 70831418, end =71725817))
c_73125614_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 73125614, end =74076341))
c_75493200_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 75493200, end =77007695))
c_101345894_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 101345894, end =102574822))
c_115932121_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 115932121, end =117135216))
c_119872341_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 119872341, end =121229644))
c_130634284_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 130634284, end =131867305))
c_131893128_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 131893128, end =133247035))
c_134574525_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 134574525, end =135685250))
c_137122991_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 137122991, end =137123241))
c_141192003_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 141192003, end =142487986))
c_142500532_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 142500532, end =143089217))
c_11956502_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 11956502, end =13233072))
c_14678179_AEK5_FCA <- GRanges(seqnames = 'FCA_chrB3', ranges = IRanges(start = 14678179, end =16103635))

subsetByOverlaps(FCA_B3_granges,c_70831418_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_73125614_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_75493200_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_101345894_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_115932121_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_119872341_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_130634284_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_131893128_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_134574525_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_137122991_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_141192003_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_142500532_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_11956502_AEK5_FCA)
subsetByOverlaps(FCA_B3_granges,c_14678179_AEK5_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 14
HSA_14_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(14,Human))
isolated_HSA_14_OAF_5 <- dplyr::filter(HSA_14_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_14_OAF_5 <- data.frame(isolated_HSA_14_OAF_5)
colnames(isolated_HSA_14_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_14_b_19500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=19500000& isolated_HSA_14_OAF_5$human_start <=21000000,]
OAF_14_b_22500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=22500000& isolated_HSA_14_OAF_5$human_start <=24000000,]
OAF_14_b_25500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=25500000& isolated_HSA_14_OAF_5$human_start <=27000000,]
OAF_14_b_54000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=54000000& isolated_HSA_14_OAF_5$human_start <=55500000,]
OAF_14_b_70500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=70500000& isolated_HSA_14_OAF_5$human_start <=72000000,]
OAF_14_b_75000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=75000000& isolated_HSA_14_OAF_5$human_start <=76500000,]
OAF_14_b_87000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=87000000& isolated_HSA_14_OAF_5$human_start <=88500000,]
OAF_14_b_88500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=88500000& isolated_HSA_14_OAF_5$human_start <=90000000,]
OAF_14_b_91500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=91500000& isolated_HSA_14_OAF_5$human_start <=93000000,]
OAF_14_b_93000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=93000000& isolated_HSA_14_OAF_5$human_start <=94500000,]
OAF_14_b_99000000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=99000000& isolated_HSA_14_OAF_5$human_start <=100500000,]
OAF_14_b_100500000_window <- isolated_HSA_14_OAF_5[isolated_HSA_14_OAF_5$human_end >=100500000& isolated_HSA_14_OAF_5$human_start <=101161492,]

# human chr 15
HSA_15_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(15,Human))
isolated_HSA_15_OAF_5 <- dplyr::filter(HSA_15_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_15_OAF_5 <- data.frame(isolated_HSA_15_OAF_5)
colnames(isolated_HSA_15_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_15_b_93000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=93000000& isolated_HSA_15_OAF_5$human_start <=94500000,]
OAF_15_b_96000000_window <- isolated_HSA_15_OAF_5[isolated_HSA_15_OAF_5$human_end >=96000000& isolated_HSA_15_OAF_5$human_start <=97500000,]

# identifying recombination rate category in aardvark
c_248424129_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 248424129, end =248725875))
c_250558593_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 250558593, end =251075354))
c_252987617_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 252987617, end =255077691))
c_289368486_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 289368486, end =291133530))
c_309898934_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 309898934, end =311349416))
c_314763029_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 314763029, end =316412907))
c_330007786_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 330007786, end =331798652))
c_331831557_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 331831557, end =333576269))
c_335105717_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 335105717, end =335909816))
c_337870312_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 337870312, end =337870623))
c_342584427_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 342584427, end =344151928))
c_341802426_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 341802426, end =342473429))
c_174960018_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 174960018, end =177492886))
c_169347083_AEK5_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 169347083, end =171825035))

subsetByOverlaps(OAF_5_granges,c_248424129_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_250558593_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_252987617_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_289368486_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_309898934_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_314763029_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_330007786_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_331831557_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_335105717_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_337870312_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_342584427_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_341802426_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_174960018_AEK5_OAF)
subsetByOverlaps(OAF_5_granges,c_169347083_AEK5_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 14
HSA_14_CHO_4 <- dplyr::filter(HSA_CHO_coords, grepl(14,Human))
isolated_HSA_14_CHO_4 <- dplyr::filter(HSA_14_CHO_4, grepl("chr4",Sloth))
isolated_HSA_14_CHO_4 <- data.frame(isolated_HSA_14_CHO_4)
colnames(isolated_HSA_14_CHO_4) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_14_b_19500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=19500000& isolated_HSA_14_CHO_4$human_start <=21000000,]
CHO_14_b_22500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=22500000& isolated_HSA_14_CHO_4$human_start <=24000000,]
CHO_14_b_25500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=25500000& isolated_HSA_14_CHO_4$human_start <=27000000,]
CHO_14_b_54000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=54000000& isolated_HSA_14_CHO_4$human_start <=55500000,]
CHO_14_b_70500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=70500000& isolated_HSA_14_CHO_4$human_start <=72000000,]
CHO_14_b_75000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=75000000& isolated_HSA_14_CHO_4$human_start <=76500000,]
CHO_14_b_87000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=87000000& isolated_HSA_14_CHO_4$human_start <=88500000,]
CHO_14_b_88500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=88500000& isolated_HSA_14_CHO_4$human_start <=90000000,]
CHO_14_b_91500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=91500000& isolated_HSA_14_CHO_4$human_start <=93000000,]
CHO_14_b_93000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=93000000& isolated_HSA_14_CHO_4$human_start <=94500000,]
CHO_14_b_99000000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=99000000& isolated_HSA_14_CHO_4$human_start <=100500000,]
CHO_14_b_100500000_window <- isolated_HSA_14_CHO_4[isolated_HSA_14_CHO_4$human_end >=100500000& isolated_HSA_14_CHO_4$human_start <=101161492,]

# human chr 15
HSA_15_CHO_4 <- dplyr::filter(HSA_CHO_coords, grepl(15,Human))
isolated_HSA_15_CHO_4 <- dplyr::filter(HSA_15_CHO_4, grepl("chr4",Sloth))
isolated_HSA_15_CHO_4 <- data.frame(isolated_HSA_15_CHO_4)
colnames(isolated_HSA_15_CHO_4) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_15_b_93000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=93000000& isolated_HSA_15_CHO_4$human_start <=94500000,]
CHO_15_b_96000000_window <- isolated_HSA_15_CHO_4[isolated_HSA_15_CHO_4$human_end >=96000000& isolated_HSA_15_CHO_4$human_start <=97500000,]

# identifying recombination rate category in sloth
c_83765563_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 83765563, end =86005442))
c_88197215_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 88197215, end =89223351))
c_90881247_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 90881247, end =92398402))
c_122647604_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 122647604, end =124276845))
c_140981830_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 140981830, end =142521896))
c_145389619_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 145389619, end =146845423))
c_158451762_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 158451762, end =159444037))
c_159503875_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 159503875, end =161065378))
c_162831468_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 162831468, end =164231709))
c_165950211_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 165950211, end =165966738))
c_167917527_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 167917527, end =168448308))
c_171280437_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 171280437, end =172066484))
c_172120913_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 172120913, end =172621771))
c_19162974_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 19162974, end =20507905))
c_16270986_AEK5_CHO <- GRanges(seqnames = 'CHO_chr4', ranges = IRanges(start = 16270986, end =17702032))

subsetByOverlaps(CHO_4_granges,c_83765563_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_88197215_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_90881247_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_122647604_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_140981830_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_145389619_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_158451762_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_159503875_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_162831468_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_165950211_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_167917527_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_171280437_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_172120913_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_19162974_AEK5_CHO)
subsetByOverlaps(CHO_4_granges,c_16270986_AEK5_CHO)

###### Ancestral Chromosome 6 (human 6) ##############################################

# narrowing down to collinear chromosomes

FCA_B2_granges <- toGRanges(FCA_chrB2_ordered,start=FCA_chrB2_ordered$start,end=FCA_chrB2_ordered$end)

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end)

CHO_1_8_20 <- rbind(CHO_chr1_ordered,CHO_chr8_ordered,CHO_chr20_ordered)

CHO_1_8_20_granges <- toGRanges(CHO_1_8_20,start=CHO_1_8_20$start,end=CHO_1_8_20$end)

# gathering coordinates for low regions between human and cat
HSA_6_FCA_B2 <- dplyr::filter(HSA_FCA_coords, grepl(6,Human))
isolated_HSA_6_FCA_B2 <- dplyr::filter(HSA_6_FCA_B2, grepl("chrB2",Cat))
isolated_HSA_6_FCA_B2 <- data.frame(isolated_HSA_6_FCA_B2)
colnames(isolated_HSA_6_FCA_B2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_6_FCA_B2 <- dplyr::filter(isolated_HSA_6_FCA_B2, human_chr!=16)

b_25500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=25500000& isolated_HSA_6_FCA_B2$human_start <=27000000,]
b_34500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=34500000& isolated_HSA_6_FCA_B2$human_start <=36000000,]
b_51000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=51000000& isolated_HSA_6_FCA_B2$human_start <=52500000,]
b_57000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=57000000& isolated_HSA_6_FCA_B2$human_start <=58500000,]
b_61500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=61500000& isolated_HSA_6_FCA_B2$human_start <=63000000,]
b_78000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=78000000& isolated_HSA_6_FCA_B2$human_start <=79500000,]
b_79500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=79500000& isolated_HSA_6_FCA_B2$human_start <=81000000,]
b_82500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=82500000& isolated_HSA_6_FCA_B2$human_start <=84000000,]
b_84000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=84000000& isolated_HSA_6_FCA_B2$human_start <=85500000,]
b_124500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=124500000& isolated_HSA_6_FCA_B2$human_start <=126000000,]
b_126000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=126000000& isolated_HSA_6_FCA_B2$human_start <=127500000,]

# identifying recombination rate category in cat
c_3479139_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 3479139, end =4343509))
c_33166047_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 33166047, end =34514768))
c_48549083_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 48549083, end =50024494))
c_54166439_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 54166439, end =55542471))
c_55553108_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 55553108, end =56801960))
c_69971942_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 69971942, end =71264538))
c_71314553_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 71314553, end =72571193))
c_73919420_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 73919420, end =75270174))
c_75376570_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 75376570, end =76618516))
c_111805802_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 111805802, end =113151856))
c_113158466_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 113158466, end =114511703))

subsetByOverlaps(FCA_B2_granges,c_3479139_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_33166047_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_48549083_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_54166439_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_55553108_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_69971942_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_71314553_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_73919420_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_75376570_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_111805802_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_113158466_AEK6_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_6_OAF_3 <- dplyr::filter(HSA_OAF_coords, grepl(6,Human))
isolated_HSA_6_OAF_3 <- dplyr::filter(HSA_6_OAF_3, grepl("chr3",Aardvark))
isolated_HSA_6_OAF_3 <- data.frame(isolated_HSA_6_OAF_3)
colnames(isolated_HSA_6_OAF_3) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_6_OAF_3 <- dplyr::filter(isolated_HSA_6_OAF_3, human_chr!=16)

OAF_b_25500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=25500000& isolated_HSA_6_OAF_3$human_start <=27000000,]
OAF_b_34500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=34500000& isolated_HSA_6_OAF_3$human_start <=36000000,]
OAF_b_51000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=51000000& isolated_HSA_6_OAF_3$human_start <=52500000,]
OAF_b_57000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=57000000& isolated_HSA_6_OAF_3$human_start <=58500000,]
OAF_b_61500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=61500000& isolated_HSA_6_OAF_3$human_start <=63000000,]
OAF_b_78000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=78000000& isolated_HSA_6_OAF_3$human_start <=79500000,]
OAF_b_79500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=79500000& isolated_HSA_6_OAF_3$human_start <=81000000,]
OAF_b_82500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=82500000& isolated_HSA_6_OAF_3$human_start <=84000000,]
OAF_b_84000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=84000000& isolated_HSA_6_OAF_3$human_start <=85500000,]
OAF_b_124500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=124500000& isolated_HSA_6_OAF_3$human_start <=126000000,]
OAF_b_126000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=126000000& isolated_HSA_6_OAF_3$human_start <=127500000,]

# identifying recombination rate category in aardvark
c_178846208_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 178846208, end =181145533))
c_171362677_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 171362677, end =172843244))
c_152035566_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 152035566, end =154183222))
c_144831647_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 144831647, end =146704317))
c_143495633_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 143495633, end =144789740))
c_123566342_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 123566342, end =124983714))
c_121372955_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 121372955, end =123534957))
c_117075573_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 117075573, end =118921435))
c_115200399_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 115200399, end =116972864))
c_58320715_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 58320715, end =60461661))
c_56122941_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 56122941, end =58309305))

subsetByOverlaps(OAF_3_granges,c_178846208_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_171362677_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_152035566_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_144831647_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_143495633_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_123566342_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_121372955_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_117075573_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_115200399_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_58320715_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_56122941_AEK6_OAF)

# gathering coordinates for low regions between human and sloth
HSA_6_CHO_1_8_20 <- dplyr::filter(HSA_CHO_coords, grepl(6,Human))
isolated_HSA_6_CHO_1_8_20 <- dplyr::filter(HSA_6_CHO_1_8_20, grepl("chr1|chr8|chr20",Sloth))
isolated_HSA_6_CHO_1_8_20 <- data.frame(isolated_HSA_6_CHO_1_8_20)
colnames(isolated_HSA_6_CHO_1_8_20) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_6_CHO_1_8_20 <- dplyr::filter(isolated_HSA_6_CHO_1_8_20, human_chr!=16)

CHO_b_25500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=25500000& isolated_HSA_6_CHO_1_8_20$human_start <=27000000,]
CHO_b_34500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=34500000& isolated_HSA_6_CHO_1_8_20$human_start <=36000000,]
CHO_b_51000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=51000000& isolated_HSA_6_CHO_1_8_20$human_start <=52500000,]
CHO_b_57000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=57000000& isolated_HSA_6_CHO_1_8_20$human_start <=58500000,]
CHO_b_61500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=61500000& isolated_HSA_6_CHO_1_8_20$human_start <=63000000,]
CHO_b_78000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=78000000& isolated_HSA_6_CHO_1_8_20$human_start <=79500000,]
CHO_b_79500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=79500000& isolated_HSA_6_CHO_1_8_20$human_start <=81000000,]
CHO_b_82500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=82500000& isolated_HSA_6_CHO_1_8_20$human_start <=84000000,]
CHO_b_84000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=84000000& isolated_HSA_6_CHO_1_8_20$human_start <=85500000,]
CHO_b_124500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=124500000& isolated_HSA_6_CHO_1_8_20$human_start <=126000000,]
CHO_b_126000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=126000000& isolated_HSA_6_CHO_1_8_20$human_start <=127500000,]

# identifying recombination rate category in sloth
c_123076971_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 123076971, end =125405954))
c_114038763_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 114038763, end =115525212))
c_98153554_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 98153554, end =99747445))
c_92340109_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 92340109, end =93710023))
c_91007416_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 91007416, end =92317549))
c_73204053_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 73204053, end =74767839))
c_71432992_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 71432992, end =73060897))
c_68227174_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 68227174, end =69811594))
c_66603858_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 66603858, end =68083736))
c_22502688_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 22502688, end =24053384))
c_20776580_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 20776580, end =22430630))

subsetByOverlaps(CHO_1_8_20_granges,c_123076971_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_114038763_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_98153554_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_92340109_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_91007416_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_73204053_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_71432992_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_68227174_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_66603858_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_22502688_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_20776580_AEK6_CHO)

# gathering coordinates for high regions between human and cat
HSA_6_FCA_B2 <- dplyr::filter(HSA_FCA_coords, grepl(6,Human))
isolated_HSA_6_FCA_B2 <- dplyr::filter(HSA_6_FCA_B2, grepl("chrB2",Cat))
isolated_HSA_6_FCA_B2 <- data.frame(isolated_HSA_6_FCA_B2)
colnames(isolated_HSA_6_FCA_B2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_6_FCA_B2 <- dplyr::filter(isolated_HSA_6_FCA_B2, human_chr!=16)

b_10500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=10500000& isolated_HSA_6_FCA_B2$human_start <=12000000,]
b_15000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=15000000& isolated_HSA_6_FCA_B2$human_start <=16500000,]
b_97500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=97500000& isolated_HSA_6_FCA_B2$human_start <=99000000,]
b_117000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=117000000& isolated_HSA_6_FCA_B2$human_start <=118500000,]
b_123000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=123000000& isolated_HSA_6_FCA_B2$human_start <=124500000,]
b_136500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=136500000& isolated_HSA_6_FCA_B2$human_start <=138000000,]
b_151500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=151500000& isolated_HSA_6_FCA_B2$human_start <=153000000,]
b_154500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=154500000& isolated_HSA_6_FCA_B2$human_start <=156000000,]
b_160500000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=160500000& isolated_HSA_6_FCA_B2$human_start <=162000000,]
b_165000000_window <- isolated_HSA_6_FCA_B2[isolated_HSA_6_FCA_B2$human_end >=165000000& isolated_HSA_6_FCA_B2$human_start <=166500000,]

# identifying recombination rate category in cat
c_16771564_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 16771564, end =17894523))
c_12535976_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 12535976, end =13940997))
c_87145338_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 87145338, end =88856848))
c_105332772_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 105332772, end =106526036))
c_110381760_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 110381760, end =111797628))
c_122788685_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 122788685, end =124080178))
c_136079805_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 136079805, end =137442767))
c_138720462_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 138720462, end =140066962))
c_144000428_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 144000428, end =144958141))
c_147706574_AEK6_FCA <- GRanges(seqnames = 'FCA_chrB2', ranges = IRanges(start = 147706574, end =148957567))

subsetByOverlaps(FCA_B2_granges,c_16771564_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_12535976_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_87145338_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_105332772_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_110381760_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_122788685_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_136079805_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_138720462_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_144000428_AEK6_FCA)
subsetByOverlaps(FCA_B2_granges,c_147706574_AEK6_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_6_OAF_3 <- dplyr::filter(HSA_OAF_coords, grepl(6,Human))
isolated_HSA_6_OAF_3 <- dplyr::filter(HSA_6_OAF_3, grepl("chr3",Aardvark))
isolated_HSA_6_OAF_3 <- data.frame(isolated_HSA_6_OAF_3)
colnames(isolated_HSA_6_OAF_3) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_6_OAF_3 <- dplyr::filter(isolated_HSA_6_OAF_3, human_chr!=16)

OAF_b_10500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=10500000& isolated_HSA_6_OAF_3$human_start <=12000000,]
OAF_b_15000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=15000000& isolated_HSA_6_OAF_3$human_start <=16500000,]
OAF_b_97500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=97500000& isolated_HSA_6_OAF_3$human_start <=99000000,]
OAF_b_117000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=117000000& isolated_HSA_6_OAF_3$human_start <=118500000,]
OAF_b_123000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=123000000& isolated_HSA_6_OAF_3$human_start <=124500000,]
OAF_b_136500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=136500000& isolated_HSA_6_OAF_3$human_start <=138000000,]
OAF_b_151500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=151500000& isolated_HSA_6_OAF_3$human_start <=153000000,]
OAF_b_154500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=154500000& isolated_HSA_6_OAF_3$human_start <=156000000,]
OAF_b_160500000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=160500000& isolated_HSA_6_OAF_3$human_start <=162000000,]
OAF_b_165000000_window <- isolated_HSA_6_OAF_3[isolated_HSA_6_OAF_3$human_end >=165000000& isolated_HSA_6_OAF_3$human_start <=166500000,]

# identifying recombination rate category in aardvark
c_201445134_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 201445134, end =203701424))
c_195146532_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 195146532, end =197123255))
c_96697644_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 96697644, end =98937542))
c_69215794_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 69215794, end =71033902))
c_60517870_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 60517870, end =62730559))
c_41699173_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 41699173, end =43522766))
c_20964453_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 20964453, end =23043990))
c_16406641_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 16406641, end =18668633))
c_9878910_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 9878910, end =11092988))
c_4061428_AEK6_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 4061428, end =5374179))

subsetByOverlaps(OAF_3_granges,c_201445134_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_195146532_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_96697644_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_69215794_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_60517870_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_41699173_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_20964453_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_16406641_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_9878910_AEK6_OAF)
subsetByOverlaps(OAF_3_granges,c_4061428_AEK6_OAF)

# gathering coordinates for high regions between human and sloth
HSA_6_CHO_1_8_20 <- dplyr::filter(HSA_CHO_coords, grepl(6,Human))
isolated_HSA_6_CHO_1_8_20 <- dplyr::filter(HSA_6_CHO_1_8_20, grepl("chr1|chr8|chr20",Sloth))
isolated_HSA_6_CHO_1_8_20 <- data.frame(isolated_HSA_6_CHO_1_8_20)
colnames(isolated_HSA_6_CHO_1_8_20) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_6_CHO_1_8_20 <- dplyr::filter(isolated_HSA_6_CHO_1_8_20, human_chr!=16)

CHO_b_10500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=10500000& isolated_HSA_6_CHO_1_8_20$human_start <=12000000,]
CHO_b_15000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=15000000& isolated_HSA_6_CHO_1_8_20$human_start <=16500000,]
CHO_b_97500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=97500000& isolated_HSA_6_CHO_1_8_20$human_start <=99000000,]
CHO_b_117000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=117000000& isolated_HSA_6_CHO_1_8_20$human_start <=118500000,]
CHO_b_123000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=123000000& isolated_HSA_6_CHO_1_8_20$human_start <=124500000,]
CHO_b_136500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=136500000& isolated_HSA_6_CHO_1_8_20$human_start <=138000000,]
CHO_b_151500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=151500000& isolated_HSA_6_CHO_1_8_20$human_start <=153000000,]
CHO_b_154500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=154500000& isolated_HSA_6_CHO_1_8_20$human_start <=156000000,]
CHO_b_160500000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=160500000& isolated_HSA_6_CHO_1_8_20$human_start <=162000000,]
CHO_b_165000000_window <- isolated_HSA_6_CHO_1_8_20[isolated_HSA_6_CHO_1_8_20$human_end >=165000000& isolated_HSA_6_CHO_1_8_20$human_start <=166500000,]

# identifying recombination rate category in sloth
c_139028301_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 139028301, end =140321275))
c_134654592_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 134654592, end =136063832))
c_52248573_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 52248573, end =53800313))
c_30646570_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 30646570, end =32160166))
c_24083064_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 24083064, end =25675995))
c_9586246_AEK6_CHO <- GRanges(seqnames = 'CHO_chr8', ranges = IRanges(start = 9586246, end =10835393))
c_234347100_AEK6_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 234347100, end =235788551))
c_230979431_AEK6_CHO <- GRanges(seqnames = 'CHO_chr1', ranges = IRanges(start = 230979431, end =232630131))
c_5327258_AEK6_CHO <- GRanges(seqnames = 'CHO_chr20', ranges = IRanges(start = 5327258, end =6467948))
c_9932270_AEK6_CHO <- GRanges(seqnames = 'CHO_chr20', ranges = IRanges(start = 9932270, end =11329629))

subsetByOverlaps(CHO_1_8_20_granges,c_139028301_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_134654592_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_52248573_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_30646570_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_24083064_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_9586246_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_234347100_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_230979431_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_5327258_AEK6_CHO)
subsetByOverlaps(CHO_1_8_20_granges,c_9932270_AEK6_CHO)

###### Ancestral Chromosome 7 (human 10/12/22) ##############################################

# narrowing down to collinear chromosomes

FCA_B4_granges <- toGRanges(FCA_chrB4_ordered,start=FCA_chrB4_ordered$start,end=FCA_chrB4_ordered$end)

OAF_4_granges <- toGRanges(OAF_chr4_ordered,start=OAF_chr4_ordered$start,end=OAF_chr4_ordered$end)

CHO_7_11 <- rbind(CHO_chr7_ordered,CHO_chr11_ordered)

CHO_7_11_granges <- toGRanges(CHO_7_11,start=CHO_7_11$start,end=CHO_7_11$end)

# gathering coordinates for low regions between human and cat

# human chr 12
HSA_12_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl(12,Human))
isolated_HSA_12_FCA_B4 <- dplyr::filter(HSA_12_FCA_B4, grepl("chrB4",Cat))
isolated_HSA_12_FCA_B4 <- data.frame(isolated_HSA_12_FCA_B4)
colnames(isolated_HSA_12_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_12_FCA_B4 <- dplyr::filter(isolated_HSA_12_FCA_B4, grepl("^12$",human_chr))

AEK8_12_33000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=33000000& isolated_HSA_12_FCA_B4$human_start <=34500000,]
AEK8_12_45000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=45000000& isolated_HSA_12_FCA_B4$human_start <=46500000,]
AEK8_12_48000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=48000000& isolated_HSA_12_FCA_B4$human_start <=49500000,]
AEK8_12_55500000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=55500000& isolated_HSA_12_FCA_B4$human_start <=57000000,]
AEK8_12_57000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=57000000& isolated_HSA_12_FCA_B4$human_start <=58500000,]
AEK8_12_60000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=60000000& isolated_HSA_12_FCA_B4$human_start <=61500000,]
AEK8_12_63000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=63000000& isolated_HSA_12_FCA_B4$human_start <=64500000,]

# identifying recombination rate category in cat
c_65299886_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 65299886, end =66008901))
c_72252108_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 72252108, end =73630170))
c_74800610_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 74800610, end =76346266))
c_82056003_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 82056003, end =83365029))
c_83367126_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 83367126, end =84664317))
c_86027888_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 86027888, end =87199450))
c_88731867_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 88731867, end =89804190))

subsetByOverlaps(FCA_B4_granges,c_65299886_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_72252108_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_74800610_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_82056003_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_83367126_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_86027888_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_88731867_AEK7_FCA)

# gathering coordinates for low regions between human and aardvark

# human chr 12
HSA_12_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(12,Human))
isolated_HSA_12_OAF_4 <- dplyr::filter(HSA_12_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_12_OAF_4 <- data.frame(isolated_HSA_12_OAF_4)
colnames(isolated_HSA_12_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_10_OAF_4 <- dplyr::filter(isolated_HSA_12_OAF_4, grepl("^12$",human_chr))

OAF_12_b_33000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=33000000& isolated_HSA_12_OAF_4$human_start <=34500000,]
OAF_12_b_45000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=45000000& isolated_HSA_12_OAF_4$human_start <=46500000,]
OAF_12_b_48000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=48000000& isolated_HSA_12_OAF_4$human_start <=49500000,]
OAF_12_b_55500000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=55500000& isolated_HSA_12_OAF_4$human_start <=57000000,]
OAF_12_b_57000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=57000000& isolated_HSA_12_OAF_4$human_start <=58500000,]
OAF_12_b_60000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=60000000& isolated_HSA_12_OAF_4$human_start <=61500000,]
OAF_12_b_63000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=63000000& isolated_HSA_12_OAF_4$human_start <=64500000,]

# identifying recombination rate category in aardvark
c_266364410_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 266364410, end =267006812))
c_276358111_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 276358111, end =278313897))
c_279999068_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 279999068, end =282645964))
c_289055062_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 289055062, end =293038227))
c_294825802_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 294825802, end =296977673))
c_299392947_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 299392947, end =301148713))

subsetByOverlaps(OAF_4_granges,c_266364410_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_276358111_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_279999068_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_289055062_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_294825802_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_299392947_AEK7_OAF)

# gathering coordinates for low regions between human and sloth

# human chr 12
HSA_12_CHO_11 <- dplyr::filter(HSA_CHO_coords, grepl(12,Human))
isolated_HSA_12_CHO_11 <- dplyr::filter(HSA_12_CHO_11, grepl("chr11",Sloth))
isolated_HSA_12_CHO_11 <- data.frame(isolated_HSA_12_CHO_11)
colnames(isolated_HSA_12_CHO_11) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_10_CHO_4 <- dplyr::filter(isolated_HSA_12_CHO_11, grepl("^12$",human_chr))

CHO_12_33000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=33000000& isolated_HSA_12_CHO_11$human_start <=34500000,]
CHO_12_45000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=45000000& isolated_HSA_12_CHO_11$human_start <=46500000,]
CHO_12_48000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=48000000& isolated_HSA_12_CHO_11$human_start <=49500000,]
CHO_12_55500000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=55500000& isolated_HSA_12_CHO_11$human_start <=57000000,]
CHO_12_57000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=57000000& isolated_HSA_12_CHO_11$human_start <=58500000,]
CHO_12_60000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=60000000& isolated_HSA_12_CHO_11$human_start <=61500000,]
CHO_12_63000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=63000000& isolated_HSA_12_CHO_11$human_start <=64500000,]

# identifying recombination rate category in sloth
c_45322260_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 45322260, end =46155242))
c_53324204_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 53324204, end =55064268))
c_56430792_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 56430792, end =58974712))
c_67716252_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 67716252, end =69129673))
c_69131447_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 69131447, end =70299352))
c_71833156_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 71833156, end =73458098))
c_75342177_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 75342177, end =76676108))

subsetByOverlaps(CHO_7_11_granges,c_45322260_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_53324204_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_56430792_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_67716252_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_69131447_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_71833156_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_75342177_AEK7_CHO)

# gathering coordinates for high regions between human and cat

# human chr 10
HSA_10_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl(10,Human))
isolated_HSA_10_FCA_B4 <- dplyr::filter(HSA_10_FCA_B4, grepl("chrB4",Cat))
isolated_HSA_10_FCA_B4 <- data.frame(isolated_HSA_10_FCA_B4)
colnames(isolated_HSA_10_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_10_FCA_B4 <- dplyr::filter(isolated_HSA_10_FCA_B4, grepl("^10$",human_chr))

AEK7_10_1500000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=1500000& isolated_HSA_10_FCA_B4$human_start <=3000000,]
AEK7_10_3000000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=3000000& isolated_HSA_10_FCA_B4$human_start <=4500000,]
AEK7_10_4500000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=4500000& isolated_HSA_10_FCA_B4$human_start <=6000000,]
AEK7_10_6000000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=6000000& isolated_HSA_10_FCA_B4$human_start <=7500000,]
AEK7_10_7500000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=7500000& isolated_HSA_10_FCA_B4$human_start <=9000000,]
AEK7_10_9000000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=9000000& isolated_HSA_10_FCA_B4$human_start <=10500000,]
AEK7_10_10500000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=10500000& isolated_HSA_10_FCA_B4$human_start <=12000000,]
AEK7_10_12000000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=12000000& isolated_HSA_10_FCA_B4$human_start <=13500000,]
AEK7_10_28500000_window <- isolated_HSA_10_FCA_B4[isolated_HSA_10_FCA_B4$human_end >=28500000& isolated_HSA_10_FCA_B4$human_start <=30000000,]

# human chr 12
HSA_12_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl(12,Human))
isolated_HSA_12_FCA_B4 <- dplyr::filter(HSA_12_FCA_B4, grepl("chrB4",Cat))
isolated_HSA_12_FCA_B4 <- data.frame(isolated_HSA_12_FCA_B4)
colnames(isolated_HSA_12_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_12_FCA_B4 <- dplyr::filter(isolated_HSA_12_FCA_B4, grepl("^12$",human_chr))

AEK7_12_12000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=12000000& isolated_HSA_12_FCA_B4$human_start <=13500000,]
AEK7_12_19500000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=19500000& isolated_HSA_12_FCA_B4$human_start <=21000000,]
AEK7_12_67500000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=67500000& isolated_HSA_12_FCA_B4$human_start <=69000000,]
AEK7_12_75000000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=75000000& isolated_HSA_12_FCA_B4$human_start <=76500000,]
AEK7_12_79500000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=79500000& isolated_HSA_12_FCA_B4$human_start <=81000000,]
AEK7_12_97500000_window <- isolated_HSA_12_FCA_B4[isolated_HSA_12_FCA_B4$human_end >=97500000& isolated_HSA_12_FCA_B4$human_start <=99000000,]

# human chr 22
HSA_22_FCA_B4 <- dplyr::filter(HSA_FCA_coords, grepl(22,Human))
isolated_HSA_22_FCA_B4 <- dplyr::filter(HSA_22_FCA_B4, grepl("chrB4",Cat))
isolated_HSA_22_FCA_B4 <- data.frame(isolated_HSA_22_FCA_B4)
colnames(isolated_HSA_22_FCA_B4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_22_FCA_B4 <- dplyr::filter(isolated_HSA_22_FCA_B4, grepl("^22$",human_chr))

AEK8_22_32401735_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=32401735& isolated_HSA_22_FCA_B4$human_start <=33000000,]
AEK8_22_36000000_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=36000000& isolated_HSA_22_FCA_B4$human_start <=37500000,]
AEK8_22_43500000_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=43500000& isolated_HSA_22_FCA_B4$human_start <=45000000,]
AEK8_22_45000000_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=45000000& isolated_HSA_22_FCA_B4$human_start <=46500000,]
AEK8_22_48000000_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=48000000& isolated_HSA_22_FCA_B4$human_start <=49500000,]
AEK8_22_49500000_window <- isolated_HSA_22_FCA_B4[isolated_HSA_22_FCA_B4$human_end >=49500000& isolated_HSA_22_FCA_B4$human_start <=50733206,]

# identifying recombination rate category in cat
c_1783023_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 1783023, end =3246741))
c_3298119_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 3298119, end =4624276))
c_4633698_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 4633698, end =5600846))
c_5773187_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 5773187, end =7109093))
c_7189626_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 7189626, end =8499826))
c_8522377_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 8522377, end =10033055))
c_10056695_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 10056695, end =11493786))
c_11493786_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 11493786, end =12887211))
c_26665922_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 26665922, end =28292790))
c_46665859_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 46665859, end =47461292))
c_52810404_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 52810404, end =54048740))
c_92574844_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 92574844, end =93833649))
c_98776690_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 98776690, end =100036948))
c_102786157_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 102786157, end =104063015))
c_118457162_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 118457162, end =119722385))
c_127391812_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 127391812, end =127790218))
c_130207992_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 130207992, end =131332843))
c_136350935_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 136350935, end =137443941))
c_137453620_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 137453620, end =138674349))
c_139940362_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 139940362, end =140966068))
c_140988476_AEK7_FCA <- GRanges(seqnames = 'FCA_chrB4', ranges = IRanges(start = 140988476, end =141990374))

subsetByOverlaps(FCA_B4_granges,c_1783023_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_3298119_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_4633698_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_5773187_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_7189626_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_8522377_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_10056695_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_11493786_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_26665922_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_46665859_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_52810404_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_92574844_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_98776690_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_102786157_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_118457162_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_127391812_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_130207992_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_136350935_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_137453620_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_139940362_AEK7_FCA)
subsetByOverlaps(FCA_B4_granges,c_140988476_AEK7_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 10
HSA_10_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(10,Human))
isolated_HSA_10_OAF_4 <- dplyr::filter(HSA_10_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_10_OAF_4 <- data.frame(isolated_HSA_10_OAF_4)
colnames(isolated_HSA_10_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_10_OAF_4 <- dplyr::filter(isolated_HSA_10_OAF_4, grepl("^10$",human_chr))

OAF_10_b_1500000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=1500000& isolated_HSA_10_OAF_4$human_start <=3000000,]
OAF_10_b_3000000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=3000000& isolated_HSA_10_OAF_4$human_start <=4500000,]
OAF_10_b_4500000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=4500000& isolated_HSA_10_OAF_4$human_start <=6000000,]
OAF_10_b_6000000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=6000000& isolated_HSA_10_OAF_4$human_start <=7500000,]
OAF_10_b_7500000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=7500000& isolated_HSA_10_OAF_4$human_start <=9000000,]
OAF_10_b_9000000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=9000000& isolated_HSA_10_OAF_4$human_start <=10500000,]
OAF_10_b_10500000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=10500000& isolated_HSA_10_OAF_4$human_start <=12000000,]
OAF_10_b_12000000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=12000000& isolated_HSA_10_OAF_4$human_start <=13500000,]
OAF_10_b_28500000_window <- isolated_HSA_10_OAF_4[isolated_HSA_10_OAF_4$human_end >=28500000& isolated_HSA_10_OAF_4$human_start <=30000000,]

# human chr 12
HSA_12_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(12,Human))
isolated_HSA_12_OAF_4 <- dplyr::filter(HSA_12_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_12_OAF_4 <- data.frame(isolated_HSA_12_OAF_4)
colnames(isolated_HSA_12_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_12_OAF_4 <- dplyr::filter(isolated_HSA_12_OAF_4, grepl("^12$",human_chr))

OAF_12_b_12000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=12000000& isolated_HSA_12_OAF_4$human_start <=13500000,]
OAF_12_b_19500000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=19500000& isolated_HSA_12_OAF_4$human_start <=21000000,]
OAF_12_b_67500000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=67500000& isolated_HSA_12_OAF_4$human_start <=69000000,]
OAF_12_b_75000000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=75000000& isolated_HSA_12_OAF_4$human_start <=76500000,]
OAF_12_b_79500000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=79500000& isolated_HSA_12_OAF_4$human_start <=81000000,]
OAF_12_b_97500000_window <- isolated_HSA_12_OAF_4[isolated_HSA_12_OAF_4$human_end >=97500000& isolated_HSA_12_OAF_4$human_start <=99000000,]

# human chr 22
HSA_22_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(22,Human))
isolated_HSA_22_OAF_4 <- dplyr::filter(HSA_22_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_22_OAF_4 <- data.frame(isolated_HSA_22_OAF_4)
colnames(isolated_HSA_22_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_22_OAF_4 <- dplyr::filter(isolated_HSA_22_OAF_4, grepl("^22$",human_chr))

OAF_22_b_32401735_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=32401735& isolated_HSA_22_OAF_4$human_start <=33000000,]
OAF_22_b_36000000_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=36000000& isolated_HSA_22_OAF_4$human_start <=37500000,]
OAF_22_b_43500000_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=43500000& isolated_HSA_22_OAF_4$human_start <=45000000,]
OAF_22_b_45000000_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=45000000& isolated_HSA_22_OAF_4$human_start <=46500000,]
OAF_22_b_48000000_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=48000000& isolated_HSA_22_OAF_4$human_start <=49500000,]
OAF_22_b_49500000_window <- isolated_HSA_22_OAF_4[isolated_HSA_22_OAF_4$human_end >=49500000& isolated_HSA_22_OAF_4$human_start <=50733206,]

# identifying recombination rate category in aardvark
c_172264452_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 172264452, end =175569119))
c_176063648_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 176063648, end =178090627))
c_178407370_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 178407370, end =178632446))
c_192262829_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 192262829, end =193176553))
c_193516587_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 193516587, end =195462192))
c_195634798_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 195634798, end =197958135))
c_197995136_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 197995136, end =200474684))
c_200490856_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 200490856, end =202246172))
c_202266384_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 202266384, end =204310192))
c_187821252_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 187821252, end =190609542))
c_238827051_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 238827051, end =240562211))
c_249208348_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 249208348, end =250965126))
c_305642126_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 305642126, end =307804872))
c_316837174_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 316837174, end =318883685))
c_323361978_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 323361978, end =325573057))
c_348581491_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 348581491, end =350732994))
c_363581174_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 363581174, end =364027982))
c_366984818_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 366984818, end =368272638))
c_374247930_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 374247930, end =375625658))
c_375683830_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 375683830, end =376630207))
c_378576207_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 378576207, end =380792304))
c_380816169_AEK7_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 380816169, end =381936728))

subsetByOverlaps(OAF_4_granges,c_172264452_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_176063648_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_178407370_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_192262829_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_193516587_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_195634798_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_197995136_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_200490856_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_202266384_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_187821252_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_238827051_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_249208348_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_305642126_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_316837174_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_323361978_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_348581491_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_363581174_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_366984818_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_374247930_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_375683830_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_378576207_AEK7_OAF)
subsetByOverlaps(OAF_4_granges,c_380816169_AEK7_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 10
HSA_10_CHO_7_11 <- dplyr::filter(HSA_CHO_coords, grepl(10,Human))
isolated_HSA_10_CHO_7_11 <- dplyr::filter(HSA_10_CHO_7_11, grepl("chr7|chr11",Sloth))
isolated_HSA_10_CHO_7_11 <- data.frame(isolated_HSA_10_CHO_7_11)
colnames(isolated_HSA_10_CHO_7_11) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_10_CHO_7_11 <- dplyr::filter(isolated_HSA_10_CHO_7_11, grepl("^10$",human_chr))

CHO_10_b_1500000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=1500000& isolated_HSA_10_CHO_7_11$human_start <=3000000,]
CHO_10_b_3000000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=3000000& isolated_HSA_10_CHO_7_11$human_start <=4500000,]
CHO_10_b_4500000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=4500000& isolated_HSA_10_CHO_7_11$human_start <=6000000,]
CHO_10_b_6000000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=6000000& isolated_HSA_10_CHO_7_11$human_start <=7500000,]
CHO_10_b_7500000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=7500000& isolated_HSA_10_CHO_7_11$human_start <=9000000,]
CHO_10_b_9000000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=9000000& isolated_HSA_10_CHO_7_11$human_start <=10500000,]
CHO_10_b_10500000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=10500000& isolated_HSA_10_CHO_7_11$human_start <=12000000,]
CHO_10_b_12000000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=12000000& isolated_HSA_10_CHO_7_11$human_start <=13500000,]
CHO_10_b_28500000_window <- isolated_HSA_10_CHO_7_11[isolated_HSA_10_CHO_7_11$human_end >=28500000& isolated_HSA_10_CHO_7_11$human_start <=30000000,]

# human chr 12
HSA_12_CHO_11 <- dplyr::filter(HSA_CHO_coords, grepl(12,Human))
isolated_HSA_12_CHO_11 <- dplyr::filter(HSA_12_CHO_11, grepl("chr11",Sloth))
isolated_HSA_12_CHO_11 <- data.frame(isolated_HSA_12_CHO_11)
colnames(isolated_HSA_12_CHO_11) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_12_CHO_4 <- dplyr::filter(isolated_HSA_12_CHO_11, grepl("^12$",human_chr))

CHO_12_b_12000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=12000000& isolated_HSA_12_CHO_11$human_start <=13500000,]
CHO_12_b_19500000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=19500000& isolated_HSA_12_CHO_11$human_start <=21000000,]
CHO_12_b_67500000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=67500000& isolated_HSA_12_CHO_11$human_start <=69000000,]
CHO_12_b_75000000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=75000000& isolated_HSA_12_CHO_11$human_start <=76500000,]
CHO_12_b_79500000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=79500000& isolated_HSA_12_CHO_11$human_start <=81000000,]
CHO_12_b_97500000_window <- isolated_HSA_12_CHO_11[isolated_HSA_12_CHO_11$human_end >=97500000& isolated_HSA_12_CHO_11$human_start <=99000000,]

# human chr 22
HSA_22_CHO_11 <- dplyr::filter(HSA_CHO_coords, grepl(22,Human))
isolated_HSA_22_CHO_11 <- dplyr::filter(HSA_22_CHO_11, grepl("chr11",Sloth))
isolated_HSA_22_CHO_11 <- data.frame(isolated_HSA_22_CHO_11)
colnames(isolated_HSA_22_CHO_11) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_22_CHO_11 <- dplyr::filter(isolated_HSA_22_CHO_11, grepl("^22$",human_chr))

CHO_22_b_32401735_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=32401735& isolated_HSA_22_CHO_11$human_start <=33000000,]
CHO_22_b_36000000_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=36000000& isolated_HSA_22_CHO_11$human_start <=37500000,]
CHO_22_b_43500000_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=43500000& isolated_HSA_22_CHO_11$human_start <=45000000,]
CHO_22_b_45000000_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=45000000& isolated_HSA_22_CHO_11$human_start <=46500000,]
CHO_22_b_48000000_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=48000000& isolated_HSA_22_CHO_11$human_start <=49500000,]
CHO_22_b_49500000_window <- isolated_HSA_22_CHO_11[isolated_HSA_22_CHO_11$human_end >=49500000& isolated_HSA_22_CHO_11$human_start <=50733206,]

# identifying recombination rate category in sloth
c_22006927_AEK7_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 22006927, end =24163062))
c_20262690_AEK7_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 20262690, end =21815075))
c_10791227_AEK7_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 10791227, end =11383281))
c_19842576_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 19842576, end =20228758))
c_9080022_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 9080022, end =10630186))
c_7452446_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 7452446, end =8970406))
c_5819059_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 5819059, end =7411531))
c_4285382_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 4285382, end =5792880))
c_2763931_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 2763931, end =4285382))
c_11822668_AEK7_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 11822668, end =13530732))
c_24156320_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 24156320, end =25784339))
c_31864000_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 31864000, end =33284652))
c_80014616_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 80014616, end =81507274))
c_88132797_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 88132797, end =89593525))
c_92856670_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 92856670, end =94461273))
c_111946734_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 111946734, end =113323360))
c_122578303_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 122578303, end =122966338))
c_125917665_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 125917665, end =126802554))
c_132656463_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 132656463, end =134723246))
c_134740803_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 134740803, end =135886247))
c_137479455_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 137479455, end =139096516))
c_139193390_AEK7_CHO <- GRanges(seqnames = 'CHO_chr11', ranges = IRanges(start = 139193390, end =140852202))

subsetByOverlaps(CHO_7_11_granges,c_22006927_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_20262690_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_10791227_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_19842576_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_9080022_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_7452446_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_5819059_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_4285382_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_2763931_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_11822668_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_24156320_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_31864000_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_80014616_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_88132797_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_92856670_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_111946734_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_122578303_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_125917665_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_132656463_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_134740803_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_137479455_AEK7_CHO)
subsetByOverlaps(CHO_7_11_granges,c_139193390_AEK7_CHO)

###### Ancestral Chromosome 8 (human 2q) ##############################################

# narrowing down to collinear chromosomes

FCA_C1_granges <- toGRanges(FCA_chrC1_ordered,start=FCA_chrC1_ordered$start,end=FCA_chrC1_ordered$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_9_granges <- toGRanges(CHO_chr9_ordered,start=CHO_chr9_ordered$start,end=CHO_chr9_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_2_FCA_C1 <- dplyr::filter(HSA_FCA_coords, grepl(2,Human))
isolated_HSA_2_FCA_C1 <- dplyr::filter(HSA_2_FCA_C1, grepl("chrC1",Cat))
isolated_HSA_2_FCA_C1 <- data.frame(isolated_HSA_2_FCA_C1)
colnames(isolated_HSA_2_FCA_C1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_2_FCA_C1 <- dplyr::filter(isolated_HSA_2_FCA_C1, grepl("^2$",human_chr))

AEK8_123000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=123000000& isolated_HSA_2_FCA_C1$human_start <=124500000,]
AEK8_145500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=145500000& isolated_HSA_2_FCA_C1$human_start <=147000000,]
AEK8_148500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=148500000& isolated_HSA_2_FCA_C1$human_start <=150000000,]
AEK8_156000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=156000000& isolated_HSA_2_FCA_C1$human_start <=157500000,]
AEK8_160500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=160500000& isolated_HSA_2_FCA_C1$human_start <=162000000,]
AEK8_181500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=181500000& isolated_HSA_2_FCA_C1$human_start <=183000000,]
AEK8_186000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=186000000& isolated_HSA_2_FCA_C1$human_start <=187500000,]
AEK8_202500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=202500000& isolated_HSA_2_FCA_C1$human_start <=204000000,]
AEK8_208500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=208500000& isolated_HSA_2_FCA_C1$human_start <=210000000,]

# identifying recombination rate category in cat
c_114105172_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 114105172, end =115414925))
c_136474592_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 136474592, end =137923074))
c_139346702_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 139346702, end =140713707))
c_145561937_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 145561937, end =147100770))
c_149995167_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 149995167, end =151196722))
c_169230158_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 169230158, end =170636843))
c_173322226_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 173322226, end =174573165))
c_188357733_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 188357733, end =189651096))
c_193425202_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 193425202, end =194917330))

subsetByOverlaps(FCA_C1_granges,c_114105172_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_136474592_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_139346702_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_145561937_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_149995167_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_169230158_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_173322226_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_188357733_AEK8_FCA)
subsetByOverlaps(FCA_C1_granges,c_193425202_AEK8_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_2_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(2,Human))
isolated_HSA_2_OAF_6 <- dplyr::filter(HSA_2_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_2_OAF_6 <- data.frame(isolated_HSA_2_OAF_6)
colnames(isolated_HSA_2_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_2_OAF_6 <- dplyr::filter(isolated_HSA_2_OAF_6, grepl("^2$",human_chr))

OAF_b_123000000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=123000000& isolated_HSA_2_OAF_6$human_start <=124500000,]
OAF_b_145500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=145500000& isolated_HSA_2_OAF_6$human_start <=147000000,]
OAF_b_148500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=148500000& isolated_HSA_2_OAF_6$human_start <=150000000,]
OAF_b_156000000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=156000000& isolated_HSA_2_OAF_6$human_start <=157500000,]
OAF_b_160500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=160500000& isolated_HSA_2_OAF_6$human_start <=162000000,]
OAF_b_181500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=181500000& isolated_HSA_2_OAF_6$human_start <=183000000,]
OAF_b_186000000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=186000000& isolated_HSA_2_OAF_6$human_start <=187500000,]
OAF_b_202500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=202500000& isolated_HSA_2_OAF_6$human_start <=204000000,]
OAF_b_208500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=208500000& isolated_HSA_2_OAF_6$human_start <=210000000,]

# identifying recombination rate category in aardvark
c_113155448_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 113155448, end =116208261))
c_147181573_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 147181573, end =149746873))
c_152012138_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 152012138, end =155587457))
c_161945548_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 161945548, end =163995077))
c_168200034_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 168200034, end =170190108))
c_193996883_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 193996883, end =195677888))
c_199001430_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 199001430, end =200625060))
c_217920980_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 217920980, end =219373472))
c_225344255_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 225344255, end =226023007))

subsetByOverlaps(OAF_6_granges,c_113155448_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_147181573_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_152012138_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_161945548_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_168200034_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_193996883_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_199001430_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_217920980_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_225344255_AEK8_OAF)

# gathering coordinates for low regions between human and sloth
HSA_2_CHO_9 <- dplyr::filter(HSA_CHO_coords, grepl(2,Human))
isolated_HSA_2_CHO_9 <- dplyr::filter(HSA_2_CHO_9, grepl("chr9",Sloth))
isolated_HSA_2_CHO_9 <- data.frame(isolated_HSA_2_CHO_9)
colnames(isolated_HSA_2_CHO_9) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_2_CHO_9 <- dplyr::filter(isolated_HSA_2_CHO_9, grepl("^2$",human_chr))

CHO_b_123000000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=123000000& isolated_HSA_2_CHO_9$human_start <=124500000,]
CHO_b_145500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=145500000& isolated_HSA_2_CHO_9$human_start <=147000000,]
CHO_b_148500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=148500000& isolated_HSA_2_CHO_9$human_start <=150000000,]
CHO_b_156000000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=156000000& isolated_HSA_2_CHO_9$human_start <=157500000,]
CHO_b_160500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=160500000& isolated_HSA_2_CHO_9$human_start <=162000000,]
CHO_b_181500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=181500000& isolated_HSA_2_CHO_9$human_start <=183000000,]
CHO_b_186000000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=186000000& isolated_HSA_2_CHO_9$human_start <=187500000,]
CHO_b_202500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=202500000& isolated_HSA_2_CHO_9$human_start <=204000000,]
CHO_b_208500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=208500000& isolated_HSA_2_CHO_9$human_start <=210000000,]

# identifying recombination rate category in sloth
c_6080958_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 6080958, end =7443503))
c_29766676_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 29766676, end =31384819))
c_32902924_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 32902924, end =34429507))
c_40245713_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 40245713, end =41575394))
c_44918078_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 44918078, end =46974645))
c_67249923_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 67249923, end =68949860))
c_72131793_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 72131793, end =73612895))
c_90274030_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 90274030, end =92242346))
c_97541135_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 97541135, end =98148668))

subsetByOverlaps(CHO_9_granges,c_6080958_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_29766676_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_32902924_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_40245713_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_44918078_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_67249923_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_72131793_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_90274030_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_97541135_AEK8_CHO)

# gathering coordinates for high regions between human and cat
HSA_2_FCA_C1 <- dplyr::filter(HSA_FCA_coords, grepl(2,Human))
isolated_HSA_2_FCA_C1 <- dplyr::filter(HSA_2_FCA_C1, grepl("chrC1",Cat))
isolated_HSA_2_FCA_C1 <- data.frame(isolated_HSA_2_FCA_C1)
colnames(isolated_HSA_2_FCA_C1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_2_FCA_C1 <- dplyr::filter(isolated_HSA_2_FCA_C1, grepl("^2$",human_chr))

AEK8_172500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=172500000& isolated_HSA_2_FCA_C1$human_start <=174000000,]
AEK8_195000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=195000000& isolated_HSA_2_FCA_C1$human_start <=196500000,]
AEK8_226500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=226500000& isolated_HSA_2_FCA_C1$human_start <=228000000,]
AEK8_229500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=229500000& isolated_HSA_2_FCA_C1$human_start <=231000000,]
AEK8_234000000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=234000000& isolated_HSA_2_FCA_C1$human_start <=235500000,]
AEK8_238500000_window <- isolated_HSA_2_FCA_C1[isolated_HSA_2_FCA_C1$human_end >=238500000& isolated_HSA_2_FCA_C1$human_start <=240000000,]

# identifying recombination rate category in cat
c_160962311_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 160962311, end =162258135))
c_181363364_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 181363364, end =182695490))
c_209392638_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 209392638, end =210671625))
c_211886087_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 211886087, end =212892476))
c_215334069_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 215334069, end =216476221))
c_219022345_AEK8_FCA <- GRanges(seqnames = 'FCA_chrC1', ranges = IRanges(start = 219022345, end =219920325))

# gathering coordinates for high regions between human and aardvark
HSA_2_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(2,Human))
isolated_HSA_2_OAF_6 <- dplyr::filter(HSA_2_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_2_OAF_6 <- data.frame(isolated_HSA_2_OAF_6)
colnames(isolated_HSA_2_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_2_OAF_6 <- dplyr::filter(isolated_HSA_2_OAF_6, grepl("^2$",human_chr))

OAF_b_172500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=172500000& isolated_HSA_2_OAF_6$human_start <=174000000,]
OAF_b_195000000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=195000000& isolated_HSA_2_OAF_6$human_start <=196500000,]
OAF_b_226500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=226500000& isolated_HSA_2_OAF_6$human_start <=228000000,]
OAF_b_229500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=229500000& isolated_HSA_2_OAF_6$human_start <=231000000,]
OAF_b_234000000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=234000000& isolated_HSA_2_OAF_6$human_start <=235500000,]
OAF_b_238500000_window <- isolated_HSA_2_OAF_6[isolated_HSA_2_OAF_6$human_end >=238500000& isolated_HSA_2_OAF_6$human_start <=240000000,]

# identifying recombination rate category in aardvark
c_183084077_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 183084077, end =184674628))
c_209024778_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 209024778, end =210656674))
c_244697494_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 244697494, end =246104463))
c_247675939_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 247675939, end =248216940))
c_250908442_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 250908442, end =251275256))
c_254113860_AEK8_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 254113860, end =254639441))

subsetByOverlaps(OAF_6_granges,c_183084077_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_209024778_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_244697494_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_247675939_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_250908442_AEK8_OAF)
subsetByOverlaps(OAF_6_granges,c_254113860_AEK8_OAF)

# gathering coordinates for high regions between human and sloth
HSA_2_CHO_9 <- dplyr::filter(HSA_CHO_coords, grepl(2,Human))
isolated_HSA_2_CHO_9 <- dplyr::filter(HSA_2_CHO_9, grepl("chr9",Sloth))
isolated_HSA_2_CHO_9 <- data.frame(isolated_HSA_2_CHO_9)
colnames(isolated_HSA_2_CHO_9) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_2_CHO_9 <- dplyr::filter(isolated_HSA_2_CHO_9, grepl("^2$",human_chr))

CHO_b_172500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=172500000& isolated_HSA_2_CHO_9$human_start <=174000000,]
CHO_b_195000000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=195000000& isolated_HSA_2_CHO_9$human_start <=196500000,]
CHO_b_226500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=226500000& isolated_HSA_2_CHO_9$human_start <=228000000,]
CHO_b_229500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=229500000& isolated_HSA_2_CHO_9$human_start <=231000000,]
CHO_b_234000000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=234000000& isolated_HSA_2_CHO_9$human_start <=235500000,]
CHO_b_238500000_window <- isolated_HSA_2_CHO_9[isolated_HSA_2_CHO_9$human_end >=238500000& isolated_HSA_2_CHO_9$human_start <=240000000,]

# identifying recombination rate category in sloth
c_57830743_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 57830743, end =59319143))
c_81706191_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 81706191, end =83258965))
c_114724624_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 114724624, end =116353525))
c_117861360_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 117861360, end =119204646))
c_122120038_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 122120038, end =123608171))
c_126651918_AEK8_CHO <- GRanges(seqnames = 'CHO_chr9', ranges = IRanges(start = 126651918, end =127727931))

subsetByOverlaps(CHO_9_granges,c_57830743_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_81706191_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_114724624_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_117861360_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_122120038_AEK8_CHO)
subsetByOverlaps(CHO_9_granges,c_126651918_AEK8_CHO)

###### Ancestral Chromosome 9 (human 7a) ##############################################

# narrowing down to collinear chromosomes

FCA_A2_granges <- toGRanges(FCA_chrA2_ordered,start=FCA_chrA2_ordered$start,end=FCA_chrA2_ordered$end)

OAF_5_granges <- toGRanges(OAF_chr5_ordered,start=OAF_chr5_ordered$start,end=OAF_chr5_ordered$end)

CHO_7_granges <- toGRanges(CHO_chr7_ordered,start=CHO_chr7_ordered$start,end=CHO_chr7_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_7_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl(7,Human))
isolated_HSA_7_FCA_A2 <- dplyr::filter(HSA_7_FCA_A2, grepl("chrA2",Cat))
isolated_HSA_7_FCA_A2 <- data.frame(isolated_HSA_7_FCA_A2)
colnames(isolated_HSA_7_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_7_FCA_A2 <- dplyr::filter(isolated_HSA_7_FCA_A2, grepl("^7$",human_chr))

AEK9_39000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=39000000& isolated_HSA_7_FCA_A2$human_start <=40500000,]
AEK9_108000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=108000000& isolated_HSA_7_FCA_A2$human_start <=109500000,]

# identifying recombination rate category in cat
c_73838082_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 73838082, end =75160674))
c_127864129_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 127864129, end =128583104))

subsetByOverlaps(FCA_A2_granges,c_73838082_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_127864129_AEK9_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_7_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(7,Human))
isolated_HSA_7_OAF_5 <- dplyr::filter(HSA_7_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_7_OAF_5 <- data.frame(isolated_HSA_7_OAF_5)
colnames(isolated_HSA_7_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_7_OAF_5 <- dplyr::filter(isolated_HSA_7_OAF_5, grepl("^7$",human_chr))

OAF_b_39000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=39000000& isolated_HSA_7_OAF_5$human_start <=40500000,]
OAF_b_108000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=108000000& isolated_HSA_7_OAF_5$human_start <=109500000,]

# identifying recombination rate category in aardvark
c_113737885_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 113737885, end =115784122))
c_38691961_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 38691961, end =40000000))

subsetByOverlaps(OAF_5_granges,c_113737885_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_38691961_AEK9_OAF)

# gathering coordinates for low regions between human and sloth
HSA_7_CHO_7 <- dplyr::filter(HSA_CHO_coords, grepl(7,Human))
isolated_HSA_7_CHO_7 <- dplyr::filter(HSA_7_CHO_7, grepl("chr7",Sloth))
isolated_HSA_7_CHO_7 <- data.frame(isolated_HSA_7_CHO_7)
colnames(isolated_HSA_7_CHO_7) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_7_CHO_7 <- dplyr::filter(isolated_HSA_7_CHO_7, grepl("^7$",human_chr))

CHO_b_39000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=39000000& isolated_HSA_7_CHO_7$human_start <=40500000,]
CHO_b_108000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=108000000& isolated_HSA_7_CHO_7$human_start <=109500000,]

# identifying recombination rate category in sloth
c_146966884_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 146966884, end =148342076))
c_83646553_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 83646553, end =85000000))

subsetByOverlaps(CHO_7_granges,c_146966884_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_83646553_AEK9_CHO)

# gathering coordinates for high regions between human and cat
HSA_7_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl(7,Human))
isolated_HSA_7_FCA_A2 <- dplyr::filter(HSA_7_FCA_A2, grepl("chrA2",Cat))
isolated_HSA_7_FCA_A2 <- data.frame(isolated_HSA_7_FCA_A2)
colnames(isolated_HSA_7_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_7_FCA_A2 <- dplyr::filter(isolated_HSA_7_FCA_A2, grepl("^7$",human_chr))

AEK9_10500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=10500000& isolated_HSA_7_FCA_A2$human_start <=12000000,]
AEK9_19500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=19500000& isolated_HSA_7_FCA_A2$human_start <=21000000,]
AEK9_28500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=28500000& isolated_HSA_7_FCA_A2$human_start <=30000000,]
AEK9_78000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=78000000& isolated_HSA_7_FCA_A2$human_start <=79500000,]
AEK9_82500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=82500000& isolated_HSA_7_FCA_A2$human_start <=84000000,]
AEK9_93000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=93000000& isolated_HSA_7_FCA_A2$human_start <=94500000,]
AEK9_106500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=106500000& isolated_HSA_7_FCA_A2$human_start <=108000000,]
AEK9_111000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=111000000& isolated_HSA_7_FCA_A2$human_start <=112500000,]
AEK9_118500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=118500000& isolated_HSA_7_FCA_A2$human_start <=120000000,]
AEK9_130500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=130500000& isolated_HSA_7_FCA_A2$human_start <=132000000,]
AEK9_153000000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=153000000& isolated_HSA_7_FCA_A2$human_start <=154500000,]
AEK9_154500000_window <- isolated_HSA_7_FCA_A2[isolated_HSA_7_FCA_A2$human_end >=154500000& isolated_HSA_7_FCA_A2$human_start <=156000000,]

# identifying recombination rate category in cat
c_103885878_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 103885878, end =105173502))
c_112155252_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 112155252, end =113480902))
c_120203593_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 120203593, end =121725735))
c_82639157_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 82639157, end =84003227))
c_86983752_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 86983752, end =88378747))
c_96521163_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 96521163, end =97932951))
c_77030073_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 77030073, end =78286985))
c_129933072_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 129933072, end =131281504))
c_136672010_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 136672010, end =137781197))
c_146541296_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 146541296, end =147872227))
c_164754435_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 164754435, end =165751700))
c_166033592_AEK9_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 166033592, end =166922076))

subsetByOverlaps(FCA_A2_granges,c_103885878_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_112155252_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_120203593_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_82639157_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_86983752_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_96521163_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_77030073_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_129933072_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_136672010_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_146541296_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_164754435_AEK9_FCA)
subsetByOverlaps(FCA_A2_granges,c_166033592_AEK9_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_7_OAF_5 <- dplyr::filter(HSA_OAF_coords, grepl(7,Human))
isolated_HSA_7_OAF_5 <- dplyr::filter(HSA_7_OAF_5, grepl("chr5",Aardvark))
isolated_HSA_7_OAF_5 <- data.frame(isolated_HSA_7_OAF_5)
colnames(isolated_HSA_7_OAF_5) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_7_OAF_5 <- dplyr::filter(isolated_HSA_7_OAF_5, grepl("^7$",human_chr))

OAF_b_10500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=10500000& isolated_HSA_7_OAF_5$human_start <=12000000,]
OAF_b_19500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=19500000& isolated_HSA_7_OAF_5$human_start <=21000000,]
OAF_b_28500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=28500000& isolated_HSA_7_OAF_5$human_start <=30000000,]
OAF_b_78000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=78000000& isolated_HSA_7_OAF_5$human_start <=79500000,]
OAF_b_82500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=82500000& isolated_HSA_7_OAF_5$human_start <=84000000,]
OAF_b_93000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=93000000& isolated_HSA_7_OAF_5$human_start <=94500000,]
OAF_b_106500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=106500000& isolated_HSA_7_OAF_5$human_start <=108000000,]
OAF_b_111000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=111000000& isolated_HSA_7_OAF_5$human_start <=112500000,]
OAF_b_118500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=118500000& isolated_HSA_7_OAF_5$human_start <=120000000,]
OAF_b_130500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=130500000& isolated_HSA_7_OAF_5$human_start <=132000000,]
OAF_b_153000000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=153000000& isolated_HSA_7_OAF_5$human_start <=154500000,]
OAF_b_154500000_window <- isolated_HSA_7_OAF_5[isolated_HSA_7_OAF_5$human_end >=154500000& isolated_HSA_7_OAF_5$human_start <=156000000,]

# identifying recombination rate category in aardvark
c_76584685_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 76584685, end =78561852))
c_88266362_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 88266362, end =90032253))
c_99447339_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 99447339, end =101800654))
c_47703107_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 47703107, end =49345066))
c_53246011_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 53246011, end =55041677))
c_66033497_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 66033497, end =67618540))
c_40000000_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 40000000, end =42044753))
c_35011641_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 35011641, end =36912863))
c_26192024_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 26192024, end =27753068))
c_14585400_AEK9_OAF <- GRanges(seqnames = 'OAF_chr5', ranges = IRanges(start = 14585400, end =15638669))

subsetByOverlaps(OAF_5_granges,c_76584685_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_88266362_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_99447339_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_47703107_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_53246011_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_66033497_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_40000000_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_35011641_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_26192024_AEK9_OAF)
subsetByOverlaps(OAF_5_granges,c_14585400_AEK9_OAF)

# gathering coordinates for high regions between human and sloth
HSA_7_CHO_7 <- dplyr::filter(HSA_CHO_coords, grepl(7,Human))
isolated_HSA_7_CHO_7 <- dplyr::filter(HSA_7_CHO_7, grepl("chr7",Sloth))
isolated_HSA_7_CHO_7 <- data.frame(isolated_HSA_7_CHO_7)
colnames(isolated_HSA_7_CHO_7) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_7_CHO_7 <- dplyr::filter(isolated_HSA_7_CHO_7, grepl("^7$",human_chr))

CHO_b_10500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=10500000& isolated_HSA_7_CHO_7$human_start <=12000000,]
CHO_b_19500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=19500000& isolated_HSA_7_CHO_7$human_start <=21000000,]
CHO_b_28500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=28500000& isolated_HSA_7_CHO_7$human_start <=30000000,]
CHO_b_78000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=78000000& isolated_HSA_7_CHO_7$human_start <=79500000,]
CHO_b_82500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=82500000& isolated_HSA_7_CHO_7$human_start <=84000000,]
CHO_b_93000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=93000000& isolated_HSA_7_CHO_7$human_start <=94500000,]
CHO_b_106500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=106500000& isolated_HSA_7_CHO_7$human_start <=108000000,]
CHO_b_111000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=111000000& isolated_HSA_7_CHO_7$human_start <=112500000,]
CHO_b_118500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=118500000& isolated_HSA_7_CHO_7$human_start <=120000000,]
CHO_b_130500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=130500000& isolated_HSA_7_CHO_7$human_start <=132000000,]
CHO_b_153000000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=153000000& isolated_HSA_7_CHO_7$human_start <=154500000,]
CHO_b_154500000_window <- isolated_HSA_7_CHO_7[isolated_HSA_7_CHO_7$human_end >=154500000& isolated_HSA_7_CHO_7$human_start <=156000000,]

# identifying recombination rate category in sloth
c_117574493_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 117574493, end =119056185))
c_127235435_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 127235435, end =128634241))
c_136693382_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 136693382, end =137999780))
c_92033754_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 92033754, end =93533948))
c_96864287_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 96864287, end =98447863))
c_108569384_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 108569384, end =110279494))
c_85000000_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 85000000, end =86911259))
c_80368956_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 80368956, end =81924475))
c_71938282_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 71938282, end =73588775))
c_58833483_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 58833483, end =60496927))
c_33299538_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 33299538, end =34828672))
c_31095637_AEK9_CHO <- GRanges(seqnames = 'CHO_chr7', ranges = IRanges(start = 31095637, end =32938258))

subsetByOverlaps(CHO_7_granges,c_117574493_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_127235435_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_136693382_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_92033754_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_96864287_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_108569384_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_85000000_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_80368956_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_71938282_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_58833483_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_33299538_AEK9_CHO)
subsetByOverlaps(CHO_7_granges,c_31095637_AEK9_CHO)

###### Ancestral Chromosome 10 (human 2pq) ##############################################

# narrowing down to collinear chromosomes

FCA_A3_granges <- toGRanges(FCA_chrA3_ordered,start=FCA_chrA3_ordered$start,end=FCA_chrA3_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_17_19 <- rbind(CHO_chr17_ordered,CHO_chr19_ordered)

CHO_17_19_granges <- toGRanges(CHO_17_19,start=CHO_17_19$start,end=CHO_17_19$end)

# gathering coordinates for low regions between human and cat
HSA_2_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl(2,Human))
isolated_HSA_2_FCA_A3 <- dplyr::filter(HSA_2_FCA_A3, grepl("chrA3",Cat))
isolated_HSA_2_FCA_A3 <- data.frame(isolated_HSA_2_FCA_A3)
colnames(isolated_HSA_2_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_2_FCA_A3 <- dplyr::filter(isolated_HSA_2_FCA_A3, grepl("^2$",human_chr))

AEK10_21000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=21000000& isolated_HSA_2_FCA_A3$human_start <=22500000,]
AEK10_49500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=49500000& isolated_HSA_2_FCA_A3$human_start <=51000000,]
AEK10_51000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=51000000& isolated_HSA_2_FCA_A3$human_start <=52500000,]
AEK10_54000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=54000000& isolated_HSA_2_FCA_A3$human_start <=55500000,]
AEK10_57000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=57000000& isolated_HSA_2_FCA_A3$human_start <=58500000,]
AEK10_58500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=58500000& isolated_HSA_2_FCA_A3$human_start <=60000000,]
AEK10_60000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=60000000& isolated_HSA_2_FCA_A3$human_start <=61500000,]
AEK10_61500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=61500000& isolated_HSA_2_FCA_A3$human_start <=63000000,]
AEK10_63000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=63000000& isolated_HSA_2_FCA_A3$human_start <=64500000,]
AEK10_85500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=85500000& isolated_HSA_2_FCA_A3$human_start <=87000000,]
AEK10_87000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=87000000& isolated_HSA_2_FCA_A3$human_start <=88500000,]
AEK10_94500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=94500000& isolated_HSA_2_FCA_A3$human_start <=96000000,]
AEK10_96000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=96000000& isolated_HSA_2_FCA_A3$human_start <=96208401,]
AEK10_96601574_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=96601574& isolated_HSA_2_FCA_A3$human_start <=97500000,]
AEK10_97500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=97500000& isolated_HSA_2_FCA_A3$human_start <=99000000,]
AEK10_99000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=99000000& isolated_HSA_2_FCA_A3$human_start <=100500000,]
AEK10_106500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=106500000& isolated_HSA_2_FCA_A3$human_start <=108000000,]
AEK10_112500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=112500000& isolated_HSA_2_FCA_A3$human_start <= 113274687,]

# identifying recombination rate category in cat
c_122717509_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 122717509, end =123897743))
c_68622462_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 68622462, end =70052731))
c_70078628_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 70078628, end =71350693))
c_72705171_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 72705171, end =74084084))
c_75536557_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 75536557, end =76740304))
c_76749662_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 76749662, end =78112219))
c_78130265_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 78130265, end =79531839))
c_79547642_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 79547642, end =80806033))
c_80810574_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 80810574, end =82128704))
c_100033732_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 100033732, end =101235622))
c_104601370_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 104601370, end =104842109))
c_62338813_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 62338813, end =62657571))
c_104841705_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 104841705, end =105201087))
c_60969787_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 60969787, end =61834183))
c_59519618_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 59519618, end =60963472))
c_52887048_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 52887048, end =54054631))
c_102099531_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 102099531, end =102730792))

subsetByOverlaps(FCA_A3_granges,c_122717509_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_68622462_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_70078628_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_72705171_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_75536557_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_76749662_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_78130265_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_79547642_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_80810574_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_100033732_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_104601370_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_62338813_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_104841705_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_60969787_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_59519618_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_52887048_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_102099531_AEK10_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_2_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(2,Human))
isolated_HSA_2_OAF_1 <- dplyr::filter(HSA_2_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_2_OAF_1 <- data.frame(isolated_HSA_2_OAF_1)
colnames(isolated_HSA_2_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_2_OAF_1 <- dplyr::filter(isolated_HSA_2_OAF_1, grepl("^2$",human_chr))

OAF_b_21000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=21000000& isolated_HSA_2_OAF_1$human_start <=22500000,]
OAF_b_49500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=49500000& isolated_HSA_2_OAF_1$human_start <=51000000,]
OAF_b_51000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=51000000& isolated_HSA_2_OAF_1$human_start <=52500000,]
OAF_b_54000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=54000000& isolated_HSA_2_OAF_1$human_start <=55500000,]
OAF_b_57000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=57000000& isolated_HSA_2_OAF_1$human_start <=58500000,]
OAF_b_58500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=58500000& isolated_HSA_2_OAF_1$human_start <=60000000,]
OAF_b_60000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=60000000& isolated_HSA_2_OAF_1$human_start <=61500000,]
OAF_b_61500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=61500000& isolated_HSA_2_OAF_1$human_start <=63000000,]
OAF_b_63000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=63000000& isolated_HSA_2_OAF_1$human_start <=64500000,]
OAF_b_85500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=85500000& isolated_HSA_2_OAF_1$human_start <=87000000,]
OAF_b_87000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=87000000& isolated_HSA_2_OAF_1$human_start <=88500000,]
OAF_b_94500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=94500000& isolated_HSA_2_OAF_1$human_start <=96000000,]
OAF_b_96000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=96000000& isolated_HSA_2_OAF_1$human_start <=96208401,]
OAF_b_96601574_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=96601574& isolated_HSA_2_OAF_1$human_start <=97500000,]
OAF_b_97500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=97500000& isolated_HSA_2_OAF_1$human_start <=99000000,]
OAF_b_99000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=99000000& isolated_HSA_2_OAF_1$human_start <=100500000,]
OAF_b_106500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=106500000& isolated_HSA_2_OAF_1$human_start <=108000000,]
OAF_b_112500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=112500000& isolated_HSA_2_OAF_1$human_start <=113274687,]

# identifying recombination rate category in aardvark
c_358717030_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 358717030, end =361240994))
c_313488283_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 313488283, end =315942008))
c_310516765_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 310516765, end =313351663))
c_305626887_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 305626887, end =307779577))
c_301305474_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 301305474, end =302326731))
c_298969611_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 298969611, end =301263826))
c_296886843_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 296886843, end =298916953))
c_294757278_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 294757278, end =296861653))
c_292415671_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 292415671, end =294750540))
c_257440722_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 257440722, end =259334491))
c_256732608_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 256732608, end =257350387))
c_251342988_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 251342988, end =251761805))
c_250597424_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 250597424, end =250937463))
c_251384073_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 251384073, end =251384296))
c_248527362_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 248527362, end =249854059))
c_246088366_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 246088366, end =248477736))
c_234695730_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 234695730, end =236576850))
c_254731224_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 254731224, end =255732040))

subsetByOverlaps(OAF_1_granges,c_358717030_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_313488283_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_310516765_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_305626887_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_301305474_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_298969611_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_296886843_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_294757278_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_292415671_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_257440722_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_256732608_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_251342988_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_250597424_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_251384073_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_248527362_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_246088366_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_234695730_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_254731224_AEK10_OAF)

# gathering coordinates for low regions between human and sloth
HSA_2_CHO_17_19 <- dplyr::filter(HSA_CHO_coords, grepl(2,Human))
isolated_HSA_2_CHO_17_19 <- dplyr::filter(HSA_2_CHO_17_19, grepl("chr17|chr19",Sloth))
isolated_HSA_2_CHO_17_19 <- data.frame(isolated_HSA_2_CHO_17_19)
colnames(isolated_HSA_2_CHO_17_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_2_CHO_17_19 <- dplyr::filter(isolated_HSA_2_CHO_17_19, grepl("^2$",human_chr))

CHO_b_21000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=21000000& isolated_HSA_2_CHO_17_19$human_start <=22500000,]
CHO_b_49500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=49500000& isolated_HSA_2_CHO_17_19$human_start <=51000000,]
CHO_b_51000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=51000000& isolated_HSA_2_CHO_17_19$human_start <=52500000,]
CHO_b_54000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=54000000& isolated_HSA_2_CHO_17_19$human_start <=55500000,]
CHO_b_57000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=57000000& isolated_HSA_2_CHO_17_19$human_start <=58500000,]
CHO_b_58500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=58500000& isolated_HSA_2_CHO_17_19$human_start <=60000000,]
CHO_b_60000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=60000000& isolated_HSA_2_CHO_17_19$human_start <=61500000,]
CHO_b_61500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=61500000& isolated_HSA_2_CHO_17_19$human_start <=63000000,]
CHO_b_63000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=63000000& isolated_HSA_2_CHO_17_19$human_start <=64500000,]
CHO_b_85500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=85500000& isolated_HSA_2_CHO_17_19$human_start <=87000000,]
CHO_b_87000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=87000000& isolated_HSA_2_CHO_17_19$human_start <=88500000,]
CHO_b_94500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=94500000& isolated_HSA_2_CHO_17_19$human_start <=96000000,]
CHO_b_96000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=96000000& isolated_HSA_2_CHO_17_19$human_start <=96208401,]
CHO_b_96601574_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=96601574& isolated_HSA_2_CHO_17_19$human_start <=97500000,]
CHO_b_97500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=97500000& isolated_HSA_2_CHO_17_19$human_start <=99000000,]
CHO_b_99000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=99000000& isolated_HSA_2_CHO_17_19$human_start <=100500000,]
CHO_b_106500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=106500000& isolated_HSA_2_CHO_17_19$human_start <=108000000,]
CHO_b_112500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=112500000& isolated_HSA_2_CHO_17_19$human_start <=113274687,]

# identifying recombination rate category in sloth
c_8978714_AEK10_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 8978714, end =10280380))
c_34362793_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 34362793, end =35948542))
c_35955819_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 35955819, end =37286718))
c_38882762_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 38882762, end =40490717))
c_42032948_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 42032948, end =43391654))
c_43400587_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 43400587, end =44803262))
c_44807452_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 44807452, end =46395204))
c_46396492_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 46396492, end =47913753))
c_47919164_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 47919164, end =49399670))
c_70229740_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 70229740, end =71622008))
c_71761615_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 71761615, end =72265538))
c_2738254_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 2738254, end =2868335))
c_3179102_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 3179102, end =3393154))
c_4393657_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 4393657, end =5041490))
c_5064608_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 5064608, end =6663284))
c_11732801_AEK10_CHO <- GRanges(seqnames = 'CHO_chr17', ranges = IRanges(start = 11732801, end =12841806))

subsetByOverlaps(CHO_17_19_granges,c_8978714_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_34362793_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_35955819_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_38882762_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_42032948_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_43400587_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_44807452_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_46396492_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_47919164_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_70229740_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_71761615_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_2738254_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_3179102_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_4393657_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_5064608_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_11732801_AEK10_CHO)

# gathering coordinates for high regions between human and cat
HSA_2_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl(2,Human))
isolated_HSA_2_FCA_A3 <- dplyr::filter(HSA_2_FCA_A3, grepl("chrA3",Cat))
isolated_HSA_2_FCA_A3 <- data.frame(isolated_HSA_2_FCA_A3)
colnames(isolated_HSA_2_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_2_FCA_A3 <- dplyr::filter(isolated_HSA_2_FCA_A3, grepl("^2$",human_chr))

AEK11_3000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=3000000& isolated_HSA_2_FCA_A3$human_start <=4500000,]
AEK11_7500000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=7500000& isolated_HSA_2_FCA_A3$human_start <=9000000,]
AEK11_9000000_window <- isolated_HSA_2_FCA_A3[isolated_HSA_2_FCA_A3$human_end >=9000000& isolated_HSA_2_FCA_A3$human_start <=10500000,]

# identifying recombination rate category in cat
c_137583497_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 137583497, end =138484873))
c_134009613_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 134009613, end =135210864))
c_132691350_AEK10_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 132691350, end =133925533))

subsetByOverlaps(FCA_A3_granges,c_137583497_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_134009613_AEK10_FCA)
subsetByOverlaps(FCA_A3_granges,c_132691350_AEK10_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_2_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(2,Human))
isolated_HSA_2_OAF_1 <- dplyr::filter(HSA_2_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_2_OAF_1 <- data.frame(isolated_HSA_2_OAF_1)
colnames(isolated_HSA_2_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_2_OAF_1 <- dplyr::filter(isolated_HSA_2_OAF_1, grepl("^2$",human_chr))

OAF_b_3000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=3000000& isolated_HSA_2_OAF_1$human_start <=4500000,]
OAF_b_7500000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=7500000& isolated_HSA_2_OAF_1$human_start <=9000000,]
OAF_b_9000000_window <- isolated_HSA_2_OAF_1[isolated_HSA_2_OAF_1$human_end >=9000000& isolated_HSA_2_OAF_1$human_start <=10500000,]

# identifying recombination rate category in aardvark
c_392861267_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 392861267, end =395961025))
c_383553572_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 383553572, end =386169433))
c_380558648_AEK10_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 380558648, end =383117471))

subsetByOverlaps(OAF_1_granges,c_392861267_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_383553572_AEK10_OAF)
subsetByOverlaps(OAF_1_granges,c_380558648_AEK10_OAF)

# gathering coordinates for high regions between human and sloth
HSA_2_CHO_17_19 <- dplyr::filter(HSA_CHO_coords, grepl(2,Human))
isolated_HSA_2_CHO_17_19 <- dplyr::filter(HSA_2_CHO_17_19, grepl("chr17|chr19",Sloth))
isolated_HSA_2_CHO_17_19 <- data.frame(isolated_HSA_2_CHO_17_19)
colnames(isolated_HSA_2_CHO_17_19) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_2_CHO_17_19 <- dplyr::filter(isolated_HSA_2_CHO_17_19, grepl("^2$",human_chr))

CHO_b_3000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=3000000& isolated_HSA_2_CHO_17_19$human_start <=4500000,]
CHO_b_7500000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=7500000& isolated_HSA_2_CHO_17_19$human_start <=9000000,]
CHO_b_9000000_window <- isolated_HSA_2_CHO_17_19[isolated_HSA_2_CHO_17_19$human_end >=9000000& isolated_HSA_2_CHO_17_19$human_start <=10500000,]

# identifying recombination rate category in sloth
c_49255950_AEK10_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 49255950, end =51166829))
c_54671133_AEK10_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 54671133, end =56273366))
c_56287508_AEK10_CHO <- GRanges(seqnames = 'CHO_chr19', ranges = IRanges(start = 56287508, end =57969027))

subsetByOverlaps(CHO_17_19_granges,c_49255950_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_54671133_AEK10_CHO)
subsetByOverlaps(CHO_17_19_granges,c_56287508_AEK10_CHO)

###### Ancestral Chromosome 11 (human 9) ##############################################

# narrowing down to collinear chromosomes

FCA_D4_granges <- toGRanges(FCA_chrD4_ordered,start=FCA_chrD4_ordered$start,end=FCA_chrD4_ordered$end)

OAF_7_granges <- toGRanges(OAF_chr7_ordered,start=OAF_chr7_ordered$start,end=OAF_chr7_ordered$end)

CHO_5_granges <- toGRanges(CHO_chr5_ordered,start=CHO_chr5_ordered$start,end=CHO_chr5_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_9_FCA_D4 <- dplyr::filter(HSA_FCA_coords, grepl(9,Human))
isolated_HSA_9_FCA_D4 <- dplyr::filter(HSA_9_FCA_D4, grepl("chrD4",Cat))
isolated_HSA_9_FCA_D4 <- data.frame(isolated_HSA_9_FCA_D4)
colnames(isolated_HSA_9_FCA_D4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK11_22500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=22500000& isolated_HSA_9_FCA_D4$human_start <=24000000,]
AEK11_72000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=72000000& isolated_HSA_9_FCA_D4$human_start <=73500000,]
AEK11_120000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=120000000& isolated_HSA_9_FCA_D4$human_start <=121500000,]
AEK11_124500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=124500000& isolated_HSA_9_FCA_D4$human_start <=126000000,]

# identifying recombination rate category in cat
c_46594629_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 46594629, end =47748625))
c_14470056_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 14470056, end =15655445))
c_79199534_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 79199534, end =80497626))
c_83420534_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 83420534, end =84693656))

subsetByOverlaps(FCA_D4_granges,c_46594629_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_14470056_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_79199534_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_83420534_AEK11_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_9_OAF_7 <- dplyr::filter(HSA_OAF_coords, grepl(9,Human))
isolated_HSA_9_OAF_7 <- dplyr::filter(HSA_9_OAF_7, grepl("chr7",Aardvark))
isolated_HSA_9_OAF_7 <- data.frame(isolated_HSA_9_OAF_7)
colnames(isolated_HSA_9_OAF_7) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_22500000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=22500000& isolated_HSA_9_OAF_7$human_start <=24000000,]
OAF_b_72000000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=72000000& isolated_HSA_9_OAF_7$human_start <=73500000,]
OAF_b_120000000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=120000000& isolated_HSA_9_OAF_7$human_start <=121500000,]
OAF_b_124500000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=124500000& isolated_HSA_9_OAF_7$human_start <=126000000,]

# identifying recombination rate category in aardvark
c_153006061_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 153006061, end =154851989))
c_198736670_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 198736670, end =200470105))
c_184271726_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 184271726, end =185638249))
c_188274083_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 188274083, end =189944601))

subsetByOverlaps(OAF_7_granges,c_153006061_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_198736670_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_184271726_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_188274083_AEK11_OAF)

# gathering coordinates for low regions between human and sloth
HSA_9_CHO_5 <- dplyr::filter(HSA_CHO_coords, grepl(9,Human))
isolated_HSA_9_CHO_5 <- dplyr::filter(HSA_9_CHO_5, grepl("chr5",Sloth))
isolated_HSA_9_CHO_5 <- data.frame(isolated_HSA_9_CHO_5)
colnames(isolated_HSA_9_CHO_5) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_22500000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=22500000& isolated_HSA_9_CHO_5$human_start <=24000000,]
CHO_b_72000000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=72000000& isolated_HSA_9_CHO_5$human_start <=73500000,]
CHO_b_120000000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=120000000& isolated_HSA_9_CHO_5$human_start <=121500000,]
CHO_b_124500000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=124500000& isolated_HSA_9_CHO_5$human_start <=126000000,]

# identifying recombination rate category in sloth
c_71810068_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 71810068, end =73200038))
c_43426943_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 43426943, end =44769264))
c_100082436_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 100082436, end =101951196))
c_94176167_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 94176167, end =95763627))

subsetByOverlaps(CHO_5_granges,c_71810068_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_43426943_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_100082436_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_94176167_AEK11_CHO)

# gathering coordinates for high regions between human and cat
HSA_9_FCA_D4 <- dplyr::filter(HSA_FCA_coords, grepl(9,Human))
isolated_HSA_9_FCA_D4 <- dplyr::filter(HSA_9_FCA_D4, grepl("chrD4",Cat))
isolated_HSA_9_FCA_D4 <- data.frame(isolated_HSA_9_FCA_D4)
colnames(isolated_HSA_9_FCA_D4) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

high_1500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=1500000& isolated_HSA_9_FCA_D4$human_start <=3000000,]
high_9000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=9000000& isolated_HSA_9_FCA_D4$human_start <=10500000,]
high_103500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=103500000& isolated_HSA_9_FCA_D4$human_start <=105000000,]
high_111000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=111000000& isolated_HSA_9_FCA_D4$human_start <=112500000,]
high_118500000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=118500000& isolated_HSA_9_FCA_D4$human_start <=120000000,]
high_123000000_window <- isolated_HSA_9_FCA_D4[isolated_HSA_9_FCA_D4$human_end >=123000000& isolated_HSA_9_FCA_D4$human_start <=124500000,]

# identifying recombination rate category in cat
c_8465323_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 8465323, end =9741614))
c_34698571_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 34698571, end =35985269))
c_64875479_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 64875479, end =66358220))
c_71385712_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 71385712, end =72613756))
c_77896470_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 77896470, end =79197055))
c_82093747_AEK11_FCA <- GRanges(seqnames = 'FCA_chrD4', ranges = IRanges(start = 82093747, end =83419197))

subsetByOverlaps(FCA_D4_granges,c_8465323_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_34698571_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_64875479_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_71385712_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_77896470_AEK11_FCA)
subsetByOverlaps(FCA_D4_granges,c_82093747_AEK11_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_9_OAF_7 <- dplyr::filter(HSA_OAF_coords, grepl(9,Human))
isolated_HSA_9_OAF_7 <- dplyr::filter(HSA_9_OAF_7, grepl("chr7",Aardvark))
isolated_HSA_9_OAF_7 <- data.frame(isolated_HSA_9_OAF_7)
colnames(isolated_HSA_9_OAF_7) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_1500000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=1500000& isolated_HSA_9_OAF_7$human_start <=3000000,]
OAF_b_9000000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=9000000& isolated_HSA_9_OAF_7$human_start <=10500000,]
OAF_b_103500000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=103500000& isolated_HSA_9_OAF_7$human_start <=105000000,]
OAF_b_111000000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=111000000& isolated_HSA_9_OAF_7$human_start <=112500000,]
OAF_b_118500000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=118500000& isolated_HSA_9_OAF_7$human_start <=120000000,]
OAF_b_123000000_window <- isolated_HSA_9_OAF_7[isolated_HSA_9_OAF_7$human_end >=123000000& isolated_HSA_9_OAF_7$human_start <=124500000,]

# identifying recombination rate category in aardvark
c_224284737_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 224284737, end =225640193))
c_134602841_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 134602841, end =136411791))
c_168486862_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 168486862, end =168669168))
c_226894982_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 226894982, end =227920112))
c_174604957_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 174604957, end =175625962))
c_182369997_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 182369997, end =184243108))
c_187077615_AEK11_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 187077615, end =188251641))

subsetByOverlaps(OAF_7_granges,c_224284737_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_134602841_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_168486862_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_226894982_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_174604957_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_182369997_AEK11_OAF)
subsetByOverlaps(OAF_7_granges,c_187077615_AEK11_OAF)

# gathering coordinates for high regions between human and sloth
HSA_9_CHO_5 <- dplyr::filter(HSA_CHO_coords, grepl(9,Human))
isolated_HSA_9_CHO_5 <- dplyr::filter(HSA_9_CHO_5, grepl("chr5",Sloth))
isolated_HSA_9_CHO_5 <- data.frame(isolated_HSA_9_CHO_5)
colnames(isolated_HSA_9_CHO_5) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_1500000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=1500000& isolated_HSA_9_CHO_5$human_start <=3000000,]
CHO_b_9000000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=9000000& isolated_HSA_9_CHO_5$human_start <=10500000,]
CHO_b_103500000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=103500000& isolated_HSA_9_CHO_5$human_start <=105000000,]
CHO_b_111000000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=111000000& isolated_HSA_9_CHO_5$human_start <=112500000,]
CHO_b_118500000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=118500000& isolated_HSA_9_CHO_5$human_start <=120000000,]
CHO_b_123000000_window <- isolated_HSA_9_CHO_5[isolated_HSA_9_CHO_5$human_end >=123000000& isolated_HSA_9_CHO_5$human_start <=124500000,]

# identifying recombination rate category in sloth
c_50194160_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 50194160, end =51655167))
c_58053946_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 58053946, end =59461886))
c_116328367_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 116328367, end =118775727))
c_108288737_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 108288737, end =110415167))
c_101959989_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 101959989, end =103361185))
c_95764849_AEK11_CHO <- GRanges(seqnames = 'CHO_chr5', ranges = IRanges(start = 95764849, end =97403025))

subsetByOverlaps(CHO_5_granges,c_50194160_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_58053946_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_116328367_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_108288737_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_101959989_AEK11_CHO)
subsetByOverlaps(CHO_5_granges,c_95764849_AEK11_CHO)

###### Ancestral Chromosome 12 (human 11) ##############################################

# narrowing down to collinear chromosomes

FCA_D1_granges <- toGRanges(FCA_chrD1_ordered,start=FCA_chrD1_ordered$start,end=FCA_chrD1_ordered$end)

OAF_4_granges <- toGRanges(OAF_chr4_ordered,start=OAF_chr4_ordered$start,end=OAF_chr4_ordered$end)

CHO_10_granges <- toGRanges(CHO_chr10_ordered,start=CHO_chr10_ordered$start,end=CHO_chr10_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_11_FCA_D1 <- dplyr::filter(HSA_FCA_coords, grepl(11,Human))
isolated_HSA_11_FCA_D1 <- dplyr::filter(HSA_11_FCA_D1, grepl("chrD1",Cat))
isolated_HSA_11_FCA_D1 <- data.frame(isolated_HSA_11_FCA_D1)
colnames(isolated_HSA_11_FCA_D1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK12_30000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=30000000& isolated_HSA_11_FCA_D1$human_start <=31500000,]
AEK12_64500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=64500000& isolated_HSA_11_FCA_D1$human_start <=66000000,]
AEK12_66000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=66000000& isolated_HSA_11_FCA_D1$human_start <=67500000,]
AEK12_67500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=67500000& isolated_HSA_11_FCA_D1$human_start <=69000000,]
AEK12_75000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=75000000& isolated_HSA_11_FCA_D1$human_start <=76500000,]
AEK12_81000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=81000000& isolated_HSA_11_FCA_D1$human_start <=82500000,]
AEK12_84000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=84000000& isolated_HSA_11_FCA_D1$human_start <=85500000,]
AEK12_90000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=90000000& isolated_HSA_11_FCA_D1$human_start <=91500000,]
AEK12_91500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=91500000& isolated_HSA_11_FCA_D1$human_start <=93000000,]

# identifying recombination rate category in cat
c_84353001_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 84353001, end =85734235))
c_107557651_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 107557651, end =108796506))
c_108818805_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 108818805, end =110119861))
c_110119861_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 110119861, end =110986687))
c_55846372_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 55846372, end =57108339))
c_50047958_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 50047958, end =51513500))
c_47296908_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 47296908, end =48675233))
c_41953642_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 41953642, end =43069276))
c_40572172_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 40572172, end =41923516))

subsetByOverlaps(FCA_D1_granges,c_84353001_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_107557651_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_108818805_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_110119861_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_55846372_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_50047958_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_47296908_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_41953642_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_40572172_AEK12_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_11_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(11,Human))
isolated_HSA_11_OAF_4 <- dplyr::filter(HSA_11_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_11_OAF_4 <- data.frame(isolated_HSA_11_OAF_4)
colnames(isolated_HSA_11_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_30000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=30000000& isolated_HSA_11_OAF_4$human_start <=31500000,]
OAF_b_64500000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=64500000& isolated_HSA_11_OAF_4$human_start <=66000000,]
OAF_b_66000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=66000000& isolated_HSA_11_OAF_4$human_start <=67500000,]
OAF_b_67500000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=67500000& isolated_HSA_11_OAF_4$human_start <=69000000,]
OAF_b_75000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=75000000& isolated_HSA_11_OAF_4$human_start <=76500000,]
OAF_b_81000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=81000000& isolated_HSA_11_OAF_4$human_start <=82500000,]
OAF_b_84000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=84000000& isolated_HSA_11_OAF_4$human_start <=85500000,]
OAF_b_90000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=90000000& isolated_HSA_11_OAF_4$human_start <=91500000,]
OAF_b_91500000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=91500000& isolated_HSA_11_OAF_4$human_start <=93000000,]

# identifying recombination rate category in aardvark
c_29155674_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 29155674, end =30963039))
c_61778388_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 61778388, end =62425579))
c_62468647_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 62468647, end =63486163))
c_66189413_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 66189413, end =67328932))
c_73091901_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 73091901, end =75163292))
c_77326162_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 77326162, end =79170625))
c_84622384_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 84622384, end =85891770))
c_86001290_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 86001290, end =87854611))

subsetByOverlaps(OAF_4_granges,c_29155674_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_61778388_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_62468647_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_66189413_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_73091901_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_77326162_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_84622384_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_86001290_AEK12_OAF)

# gathering coordinates for low regions between human and sloth
HSA_11_CHO_10 <- dplyr::filter(HSA_CHO_coords, grepl(11,Human))
isolated_HSA_11_CHO_10 <- dplyr::filter(HSA_11_CHO_10, grepl("chr10",Sloth))
isolated_HSA_11_CHO_10 <- data.frame(isolated_HSA_11_CHO_10)
colnames(isolated_HSA_11_CHO_10) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_30000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=30000000& isolated_HSA_11_CHO_10$human_start <=31500000,]
CHO_b_64500000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=64500000& isolated_HSA_11_CHO_10$human_start <=66000000,]
CHO_b_66000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=66000000& isolated_HSA_11_CHO_10$human_start <=67500000,]
CHO_b_67500000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=67500000& isolated_HSA_11_CHO_10$human_start <=69000000,]
CHO_b_75000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=75000000& isolated_HSA_11_CHO_10$human_start <=76500000,]
CHO_b_81000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=81000000& isolated_HSA_11_CHO_10$human_start <=82500000,]
CHO_b_84000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=84000000& isolated_HSA_11_CHO_10$human_start <=85500000,]
CHO_b_90000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=90000000& isolated_HSA_11_CHO_10$human_start <=91500000,]
CHO_b_91500000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=91500000& isolated_HSA_11_CHO_10$human_start <=93000000,]

# identifying recombination rate category in sloth
c_18916902_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 18916902, end =20663542))
c_132241187_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 132241187, end =133813655))
c_133857558_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 133857558, end =135205178))
c_135206719_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 135206719, end =136383376))
c_59541566_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 59541566, end =60916353))
c_65770637_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 65770637, end =67290215))
c_68900084_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 68900084, end =70328325))
c_75744122_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 75744122, end =76967994))
c_77023415_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 77023415, end =78447620))

subsetByOverlaps(CHO_10_granges,c_18916902_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_132241187_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_133857558_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_135206719_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_59541566_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_65770637_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_68900084_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_75744122_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_77023415_AEK12_CHO)

# gathering coordinates for high regions between human and cat
HSA_11_FCA_D1 <- dplyr::filter(HSA_FCA_coords, grepl(11,Human))
isolated_HSA_11_FCA_D1 <- dplyr::filter(HSA_11_FCA_D1, grepl("chrD1",Cat))
isolated_HSA_11_FCA_D1 <- data.frame(isolated_HSA_11_FCA_D1)
colnames(isolated_HSA_11_FCA_D1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK12_12000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=12000000& isolated_HSA_11_FCA_D1$human_start <=13500000,]
AEK12_34500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=34500000& isolated_HSA_11_FCA_D1$human_start <=36000000,]
AEK12_36000000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=36000000& isolated_HSA_11_FCA_D1$human_start <=37500000,]
AEK12_40500000_window <- isolated_HSA_11_FCA_D1[isolated_HSA_11_FCA_D1$human_end >=40500000& isolated_HSA_11_FCA_D1$human_start <=42000000,]

# identifying recombination rate category in cat
c_68417403_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 68417403, end =69771808))
c_88376910_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 88376910, end =89647755))
c_89653404_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 89653404, end =90968658))
c_93392177_AEK12_FCA <- GRanges(seqnames = 'FCA_chrD1', ranges = IRanges(start = 93392177, end =94500000))

subsetByOverlaps(FCA_D1_granges,c_68417403_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_88376910_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_89653404_AEK12_FCA)
subsetByOverlaps(FCA_D1_granges,c_93392177_AEK12_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_11_OAF_4 <- dplyr::filter(HSA_OAF_coords, grepl(11,Human))
isolated_HSA_11_OAF_4 <- dplyr::filter(HSA_11_OAF_4, grepl("chr4",Aardvark))
isolated_HSA_11_OAF_4 <- data.frame(isolated_HSA_11_OAF_4)
colnames(isolated_HSA_11_OAF_4) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_12000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=12000000& isolated_HSA_11_OAF_4$human_start <=13500000,]
OAF_b_34500000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=34500000& isolated_HSA_11_OAF_4$human_start <=36000000,]
OAF_b_36000000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=36000000& isolated_HSA_11_OAF_4$human_start <=37500000,]
OAF_b_40500000_window <- isolated_HSA_11_OAF_4[isolated_HSA_11_OAF_4$human_end >=40500000& isolated_HSA_11_OAF_4$human_start <=42000000,]

# identifying recombination rate category in aardvark
c_9593665_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 9593665, end =11267202))
c_23977859_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 23977859, end =25727750))
c_23090066_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 23090066, end =23949630))
c_41464469_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 41464469, end =41979347))
c_45758828_AEK12_OAF <- GRanges(seqnames = 'OAF_chr4', ranges = IRanges(start = 45758828, end =47200000))

subsetByOverlaps(OAF_4_granges,c_9593665_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_23977859_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_23090066_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_41464469_AEK12_OAF)
subsetByOverlaps(OAF_4_granges,c_45758828_AEK12_OAF)

# gathering coordinates for high regions between human and sloth
HSA_11_CHO_10 <- dplyr::filter(HSA_CHO_coords, grepl(11,Human))
isolated_HSA_11_CHO_10 <- dplyr::filter(HSA_11_CHO_10, grepl("chr10",Sloth))
isolated_HSA_11_CHO_10 <- data.frame(isolated_HSA_11_CHO_10)
colnames(isolated_HSA_11_CHO_10) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_12000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=12000000& isolated_HSA_11_CHO_10$human_start <=13500000,]
CHO_b_34500000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=34500000& isolated_HSA_11_CHO_10$human_start <=36000000,]
CHO_b_36000000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=36000000& isolated_HSA_11_CHO_10$human_start <=37500000,]
CHO_b_40500000_window <- isolated_HSA_11_CHO_10[isolated_HSA_11_CHO_10$human_end >=40500000& isolated_HSA_11_CHO_10$human_start <=42000000,]

# identifying recombination rate category in sloth
c_38309573_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 38309573, end =39895863))
c_14129315_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start =  14129315, end = 15618946))
c_12587148_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start =  12587148, end = 14097578))
c_8200000_AEK12_CHO <- GRanges(seqnames = 'CHO_chr10', ranges = IRanges(start = 8200000, end =9575012))

subsetByOverlaps(CHO_10_granges,c_38309573_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_14129315_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_12587148_AEK12_CHO)
subsetByOverlaps(CHO_10_granges,c_8200000_AEK12_CHO)

###### Ancestral Chromosome 13 (human 10q) ##############################################

# narrowing down to collinear chromosomes

FCA_D2_granges <- toGRanges(FCA_chrD2_ordered,start=FCA_chrD2_ordered$start,end=FCA_chrD2_ordered$end)

OAF_8_granges <- toGRanges(OAF_chr8_ordered,start=OAF_chr8_ordered$start,end=OAF_chr8_ordered$end)

CHO_14_granges <- toGRanges(CHO_chr14_ordered,start=CHO_chr14_ordered$start,end=CHO_chr14_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_10q_FCA_D2 <- dplyr::filter(HSA_FCA_coords, grepl(10,Human))
isolated_HSA_10q_FCA_D2 <- dplyr::filter(HSA_10q_FCA_D2, grepl("chrD2",Cat))
isolated_HSA_10q_FCA_D2 <- data.frame(isolated_HSA_10q_FCA_D2)
colnames(isolated_HSA_10q_FCA_D2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK13_61500000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=61500000& isolated_HSA_10q_FCA_D2$human_start <=63000000,]
AEK13_63000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=63000000& isolated_HSA_10q_FCA_D2$human_start <=64500000,]

# identifying recombination rate category in cat
c_23306005_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 23306005, end =24684596))
c_24684596_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 24684596, end =25964755))

subsetByOverlaps(FCA_D2_granges,c_23306005_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_24684596_AEK13_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_10q_OAF_8 <- dplyr::filter(HSA_OAF_coords, grepl(10,Human))
isolated_HSA_10q_OAF_8 <- dplyr::filter(HSA_10q_OAF_8, grepl("chr8",Aardvark))
isolated_HSA_10q_OAF_8 <- data.frame(isolated_HSA_10q_OAF_8)
colnames(isolated_HSA_10q_OAF_8) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_61500000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=61500000& isolated_HSA_10q_OAF_8$human_start <=63000000,]
OAF_b_63000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=63000000& isolated_HSA_10q_OAF_8$human_start <=64500000,]

# identifying recombination rate category in aardvark
c_62376494_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 62376494, end =64441139))
c_60805698_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 60805698, end =62371717))

subsetByOverlaps(OAF_8_granges,c_62376494_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_60805698_AEK13_OAF)

# gathering coordinates for low regions between human and sloth
HSA_10q_CHO_14 <- dplyr::filter(HSA_CHO_coords, grepl(10,Human))
isolated_HSA_10q_CHO_14 <- dplyr::filter(HSA_10q_CHO_14, grepl("chr14",Sloth))
isolated_HSA_10q_CHO_14 <- data.frame(isolated_HSA_10q_CHO_14)
colnames(isolated_HSA_10q_CHO_14) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_61500000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=61500000& isolated_HSA_10q_CHO_14$human_start <=63000000,]
CHO_b_63000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=63000000& isolated_HSA_10q_CHO_14$human_start <=64500000,]

# identifying recombination rate category in sloth
c_81502347_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 81502347, end =82890913))
c_80058333_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 80058333, end =81502347))

subsetByOverlaps(CHO_14_granges,c_81502347_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_80058333_AEK13_CHO)

# gathering coordinates for high regions between human and cat
HSA_10q_FCA_D2 <- dplyr::filter(HSA_FCA_coords, grepl(10,Human))
isolated_HSA_10q_FCA_D2 <- dplyr::filter(HSA_10q_FCA_D2, grepl("chrD2",Cat))
isolated_HSA_10q_FCA_D2 <- data.frame(isolated_HSA_10q_FCA_D2)
colnames(isolated_HSA_10q_FCA_D2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK13_70500000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=70500000& isolated_HSA_10q_FCA_D2$human_start <=72000000,]
AEK13_94500000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=94500000& isolated_HSA_10q_FCA_D2$human_start <=96000000,]
AEK13_106500000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=106500000& isolated_HSA_10q_FCA_D2$human_start <=108000000,]
AEK13_108000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=108000000& isolated_HSA_10q_FCA_D2$human_start <=109500000,]
AEK13_117000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=117000000& isolated_HSA_10q_FCA_D2$human_start <=118500000,]
AEK13_120000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=120000000& isolated_HSA_10q_FCA_D2$human_start <=121500000,]
AEK13_126000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=126000000& isolated_HSA_10q_FCA_D2$human_start <=127500000,]
AEK13_127500000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=127500000& isolated_HSA_10q_FCA_D2$human_start <=129000000,]
AEK13_129000000_window <- isolated_HSA_10q_FCA_D2[isolated_HSA_10q_FCA_D2$human_end >=129000000& isolated_HSA_10q_FCA_D2$human_start <=130500000,]

# identifying recombination rate category in cat
c_31412514_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 31412514, end =32671706))
c_54418722_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 54418722, end =55224259))
c_64443450_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 64443450, end =65522547))
c_65668269_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 65668269, end =66861229))
c_73553791_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 73553791, end =74912447))
c_76206552_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 76206552, end =77455836))
c_81428942_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 81428942, end =82737849))
c_82792367_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 82792367, end =84066709))
c_84082023_AEK13_FCA <- GRanges(seqnames = 'FCA_chrD2', ranges = IRanges(start = 84082023, end =85358287))

subsetByOverlaps(FCA_D2_granges,c_31412514_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_54418722_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_64443450_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_65668269_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_73553791_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_76206552_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_81428942_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_82792367_AEK13_FCA)
subsetByOverlaps(FCA_D2_granges,c_84082023_AEK13_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_10q_OAF_8 <- dplyr::filter(HSA_OAF_coords, grepl(10,Human))
isolated_HSA_10q_OAF_8 <- dplyr::filter(HSA_10q_OAF_8, grepl("chr8",Aardvark))
isolated_HSA_10q_OAF_8 <- data.frame(isolated_HSA_10q_OAF_8)
colnames(isolated_HSA_10q_OAF_8) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_70500000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=70500000& isolated_HSA_10q_OAF_8$human_start <=72000000,]
OAF_b_94500000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=94500000& isolated_HSA_10q_OAF_8$human_start <=96000000,]
OAF_b_106500000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=106500000& isolated_HSA_10q_OAF_8$human_start <=108000000,]
OAF_b_108000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=108000000& isolated_HSA_10q_OAF_8$human_start <=109500000,]
OAF_b_117000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=117000000& isolated_HSA_10q_OAF_8$human_start <=118500000,]
OAF_b_120000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=120000000& isolated_HSA_10q_OAF_8$human_start <=121500000,]
OAF_b_126000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=126000000& isolated_HSA_10q_OAF_8$human_start <=127500000,]
OAF_b_127500000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=127500000& isolated_HSA_10q_OAF_8$human_start <=129000000,]
OAF_b_129000000_window <- isolated_HSA_10q_OAF_8[isolated_HSA_10q_OAF_8$human_end >=129000000& isolated_HSA_10q_OAF_8$human_start <=130500000,]

# identifying recombination rate category in aardvark

c_52638786_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 52638786, end =53872130))
c_86182698_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 86182698, end =87623531))
c_97371965_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 97371965, end =98595462))
c_98812259_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 98812259, end =99391003))
c_107040494_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 107040494, end =108632565))
c_110002072_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 110002072, end =111397934))
c_113020766_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 113020766, end =114199229))
c_114282717_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 114282717, end =115365588))
c_115381102_AEK13_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 115381102, end =116367376))

subsetByOverlaps(OAF_8_granges,c_52638786_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_86182698_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_97371965_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_98812259_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_107040494_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_110002072_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_113020766_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_114282717_AEK13_OAF)
subsetByOverlaps(OAF_8_granges,c_115381102_AEK13_OAF)

# gathering coordinates for high regions between human and sloth
HSA_10q_CHO_14 <- dplyr::filter(HSA_CHO_coords, grepl(10,Human))
isolated_HSA_10q_CHO_14 <- dplyr::filter(HSA_10q_CHO_14, grepl("chr14",Sloth))
isolated_HSA_10q_CHO_14 <- data.frame(isolated_HSA_10q_CHO_14)
colnames(isolated_HSA_10q_CHO_14) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_70500000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=70500000& isolated_HSA_10q_CHO_14$human_start <=72000000,]
CHO_b_94500000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=94500000& isolated_HSA_10q_CHO_14$human_start <=96000000,]
CHO_b_106500000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=106500000& isolated_HSA_10q_CHO_14$human_start <=108000000,]
CHO_b_108000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=108000000& isolated_HSA_10q_CHO_14$human_start <=109500000,]
CHO_b_117000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=117000000& isolated_HSA_10q_CHO_14$human_start <=118500000,]
CHO_b_120000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=120000000& isolated_HSA_10q_CHO_14$human_start <=121500000,]
CHO_b_126000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=126000000& isolated_HSA_10q_CHO_14$human_start <=127500000,]
CHO_b_127500000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=127500000& isolated_HSA_10q_CHO_14$human_start <=129000000,]
CHO_b_129000000_window <- isolated_HSA_10q_CHO_14[isolated_HSA_10q_CHO_14$human_end >=129000000& isolated_HSA_10q_CHO_14$human_start <=130500000,]

# identifying recombination rate category in sloth
c_72996056_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 72996056, end =74277308))
c_10512461_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 10512461, end =10601402))
c_15708384_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 15708384, end =16694873))
c_27009714_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 27009714, end =28093355))
c_28576006_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 28576006, end =29731537))
c_37212965_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 37212965, end =38785967))
c_40357114_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 40357114, end =41771821))
c_45562426_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 45562426, end =46998672))
c_47043406_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 47043406, end =48526755))
c_48549786_AEK13_CHO <- GRanges(seqnames = 'CHO_chr14', ranges = IRanges(start = 48549786, end =50013838))

subsetByOverlaps(CHO_14_granges,c_72996056_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_10512461_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_15708384_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_27009714_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_28576006_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_37212965_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_40357114_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_45562426_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_47043406_AEK13_CHO)
subsetByOverlaps(CHO_14_granges,c_48549786_AEK13_CHO)

###### Ancestral Chromosome 14 (human 13) ##############################################

# narrowing down to collinear chromosomes

FCA_A1_granges <- toGRanges(FCA_chrA1_ordered,start=FCA_chrA1_ordered$start,end=FCA_chrA1_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_12_granges <- toGRanges(CHO_chr12_ordered,start=CHO_chr12_ordered$start,end=CHO_chr12_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_13_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl(13,Human))
isolated_HSA_13_FCA_A1 <- dplyr::filter(HSA_13_FCA_A1, grepl("chrA1",Cat))
isolated_HSA_13_FCA_A1 <- data.frame(isolated_HSA_13_FCA_A1)
colnames(isolated_HSA_13_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK14_54000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=54000000& isolated_HSA_13_FCA_A1$human_start <=55500000,]
AEK14_55500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=55500000& isolated_HSA_13_FCA_A1$human_start <=57000000,]
AEK14_57000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=57000000& isolated_HSA_13_FCA_A1$human_start <=58500000,]
AEK14_76500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=76500000& isolated_HSA_13_FCA_A1$human_start <=78000000,]
AEK14_79500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=79500000& isolated_HSA_13_FCA_A1$human_start <=81000000,]
AEK14_82500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=82500000& isolated_HSA_13_FCA_A1$human_start <=84000000,]
AEK14_85500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=85500000& isolated_HSA_13_FCA_A1$human_start <=87000000,]
AEK14_87000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=87000000& isolated_HSA_13_FCA_A1$human_start <=88500000,]

# identifying recombination rate category in cat
c_30932308_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 30932308, end =32151896))
c_32173231_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 32173231, end =33399024))
c_33490867_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 33490867, end =34681682))
c_50778833_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 50778833, end =52129647))
c_53466739_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 53466739, end =54591157))
c_55961497_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 55961497, end =57326630))
c_58607060_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 58607060, end =59853271))
c_59919243_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 59919243, end =61121257))

subsetByOverlaps(FCA_A1_granges,c_30932308_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_32173231_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_33490867_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_50778833_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_53466739_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_55961497_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_58607060_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_59919243_AEK14_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_13_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(13,Human))
isolated_HSA_13_OAF_1 <- dplyr::filter(HSA_13_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_13_OAF_1 <- data.frame(isolated_HSA_13_OAF_1)
colnames(isolated_HSA_13_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_54000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=54000000& isolated_HSA_13_OAF_1$human_start <=55500000,]
OAF_b_55500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=55500000& isolated_HSA_13_OAF_1$human_start <=57000000,]
OAF_b_57000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=57000000& isolated_HSA_13_OAF_1$human_start <=58500000,]
OAF_b_76500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=76500000& isolated_HSA_13_OAF_1$human_start <=78000000,]
OAF_b_79500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=79500000& isolated_HSA_13_OAF_1$human_start <=81000000,]
OAF_b_82500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=82500000& isolated_HSA_13_OAF_1$human_start <=84000000,]
OAF_b_85500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=85500000& isolated_HSA_13_OAF_1$human_start <=87000000,]
OAF_b_87000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=87000000& isolated_HSA_13_OAF_1$human_start <=88500000,]

# identifying recombination rate category in aardvark
c_123936564_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 123936564, end =126053675))
c_126156164_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 126156164, end =128707857))
c_129013450_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 129013450, end =131409886))
c_162772392_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 162772392, end =165311631))
c_167748710_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 167748710, end =169892877))
c_172952616_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 172952616, end =175488240))
c_178765249_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 178765249, end =181474203))
c_181662875_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 181662875, end =184481309))

subsetByOverlaps(OAF_1_granges,c_123936564_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_126156164_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_129013450_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_162772392_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_167748710_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_172952616_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_178765249_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_181662875_AEK14_OAF)

# gathering coordinates for low regions between human and sloth
HSA_13_CHO_12 <- dplyr::filter(HSA_CHO_coords, grepl(13,Human))
isolated_HSA_13_CHO_12 <- dplyr::filter(HSA_13_CHO_12, grepl("chr12",Sloth))
isolated_HSA_13_CHO_12 <- data.frame(isolated_HSA_13_CHO_12)
colnames(isolated_HSA_13_CHO_12) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_54000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=54000000& isolated_HSA_13_CHO_12$human_start <=55500000,]
CHO_b_55500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=55500000& isolated_HSA_13_CHO_12$human_start <=57000000,]
CHO_b_57000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=57000000& isolated_HSA_13_CHO_12$human_start <=58500000,]
CHO_b_76500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=76500000& isolated_HSA_13_CHO_12$human_start <=78000000,]
CHO_b_79500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=79500000& isolated_HSA_13_CHO_12$human_start <=81000000,]
CHO_b_82500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=82500000& isolated_HSA_13_CHO_12$human_start <=84000000,]
CHO_b_85500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=85500000& isolated_HSA_13_CHO_12$human_start <=87000000,]
CHO_b_87000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=87000000& isolated_HSA_13_CHO_12$human_start <=88500000,]

# identifying recombination rate category in sloth
c_13482797_AEK11_OAF <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 13482797, end =14784036))
c_14801622_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 14801622, end =16339080))
c_16432489_AEK11_OAF <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 16432489, end =17903404))
c_37201675_AEK11_OAF <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 37201675, end =38815108))
c_40339593_AEK11_OAF <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 40339593, end =41776209))
c_43398031_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 43398031, end =44690359))
c_46321357_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 46321357, end =47704273))
c_47815887_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 47815887, end =48969614))

subsetByOverlaps(CHO_12_granges,c_13482797_AEK11_OAF)
subsetByOverlaps(CHO_12_granges,c_14801622_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_16432489_AEK11_OAF)
subsetByOverlaps(CHO_12_granges,c_37201675_AEK11_OAF)
subsetByOverlaps(CHO_12_granges,c_40339593_AEK11_OAF)
subsetByOverlaps(CHO_12_granges,c_43398031_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_46321357_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_47815887_AEK14_CHO)

# gathering coordinates for high regions between human and cat
HSA_13_FCA_A1 <- dplyr::filter(HSA_FCA_coords, grepl(13,Human))
isolated_HSA_13_FCA_A1 <- dplyr::filter(HSA_13_FCA_A1, grepl("chrA1",Cat))
isolated_HSA_13_FCA_A1 <- data.frame(isolated_HSA_13_FCA_A1)
colnames(isolated_HSA_13_FCA_A1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK14_25500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=25500000& isolated_HSA_13_FCA_A1$human_start <=27000000,]
AEK14_27000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=27000000& isolated_HSA_13_FCA_A1$human_start <=28500000,]
AEK14_28500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=28500000& isolated_HSA_13_FCA_A1$human_start <=30000000,]
AEK14_42000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=42000000& isolated_HSA_13_FCA_A1$human_start <=43500000,]
AEK14_73500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=73500000& isolated_HSA_13_FCA_A1$human_start <=75000000,]
AEK14_94500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=94500000& isolated_HSA_13_FCA_A1$human_start <=96000000,]
AEK14_97500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=97500000& isolated_HSA_13_FCA_A1$human_start <=99000000,]
AEK14_100500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=100500000& isolated_HSA_13_FCA_A1$human_start <=102000000,]
AEK14_103500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=103500000& isolated_HSA_13_FCA_A1$human_start <=105000000,]
AEK14_105000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=105000000& isolated_HSA_13_FCA_A1$human_start <=106500000,]
AEK14_106500000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=106500000& isolated_HSA_13_FCA_A1$human_start <=108000000,]
AEK14_108000000_window <- isolated_HSA_13_FCA_A1[isolated_HSA_13_FCA_A1$human_end >=108000000& isolated_HSA_13_FCA_A1$human_start <=109500000,]

# identifying recombination rate category in cat
c_5297582_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 5297582, end =6721158))
c_6810920_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 6810920, end =8071935))
c_8099309_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 8099309, end =9244377))
c_27232086_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 27232086, end =28618807))
c_48115586_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 48115586, end =49467471))
c_66525137_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 66525137, end =67697299))
c_69031599_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 69031599, end =70267008))
c_71613236_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 71613236, end =72819682))
c_74179823_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 74179823, end =75480291))
c_75485149_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 75485149, end =76865618))
c_76881814_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 76881814, end =78133333))
c_78194634_AEK14_FCA <- GRanges(seqnames = 'FCA_chrA1', ranges = IRanges(start = 78194634, end =79348771))

subsetByOverlaps(FCA_A1_granges,c_5297582_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_6810920_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_8099309_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_27232086_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_48115586_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_66525137_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_69031599_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_71613236_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_74179823_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_75485149_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_76881814_AEK14_FCA)
subsetByOverlaps(FCA_A1_granges,c_78194634_AEK14_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_13_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(13,Human))
isolated_HSA_13_OAF_1 <- dplyr::filter(HSA_13_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_13_OAF_1 <- data.frame(isolated_HSA_13_OAF_1)
colnames(isolated_HSA_13_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_25500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=25500000& isolated_HSA_13_OAF_1$human_start <=27000000,]
OAF_b_27000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=27000000& isolated_HSA_13_OAF_1$human_start <=28500000,]
OAF_b_28500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=28500000& isolated_HSA_13_OAF_1$human_start <=30000000,]
OAF_b_42000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=42000000& isolated_HSA_13_OAF_1$human_start <=43500000,]
OAF_b_73500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=73500000& isolated_HSA_13_OAF_1$human_start <=75000000,]
OAF_b_94500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=94500000& isolated_HSA_13_OAF_1$human_start <=96000000,]
OAF_b_97500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=97500000& isolated_HSA_13_OAF_1$human_start <=99000000,]
OAF_b_100500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=100500000& isolated_HSA_13_OAF_1$human_start <=102000000,]
OAF_b_103500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=103500000& isolated_HSA_13_OAF_1$human_start <=105000000,]
OAF_b_105000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=105000000& isolated_HSA_13_OAF_1$human_start <=106500000,]
OAF_b_106500000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=106500000& isolated_HSA_13_OAF_1$human_start <=108000000,]
OAF_b_108000000_window <- isolated_HSA_13_OAF_1[isolated_HSA_13_OAF_1$human_end >=108000000& isolated_HSA_13_OAF_1$human_start <=109500000,]

# identifying recombination rate category in aardvark
c_78131614_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 78131614, end =80851350))
c_76051094_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 76051094, end =77954653))
c_74372134_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 74372134, end =75897720))
c_117033709_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 117033709, end =119739718))
c_157202312_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 157202312, end =159910301))
c_195820371_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 195820371, end =198305085))
c_200871195_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 200871195, end =203287839))
c_205874880_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 205874880, end =208190927))
c_210590376_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 210590376, end =213355224))
c_213364802_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 213364802, end =216503247))
c_216511239_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 216511239, end =218671338))
c_218853544_AEK14_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 218853544, end =222346566))

subsetByOverlaps(OAF_1_granges,c_78131614_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_76051094_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_74372134_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_117033709_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_157202312_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_195820371_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_200871195_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_205874880_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_210590376_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_213364802_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_216511239_AEK14_OAF)
subsetByOverlaps(OAF_1_granges,c_218853544_AEK14_OAF)

# gathering coordinates for high regions between human and sloth
HSA_13_CHO_12 <- dplyr::filter(HSA_CHO_coords, grepl(13,Human))
isolated_HSA_13_CHO_12 <- dplyr::filter(HSA_13_CHO_12, grepl("chr12",Sloth))
isolated_HSA_13_CHO_12 <- data.frame(isolated_HSA_13_CHO_12)
colnames(isolated_HSA_13_CHO_12) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_25500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=25500000& isolated_HSA_13_CHO_12$human_start <=27000000,]
CHO_b_27000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=27000000& isolated_HSA_13_CHO_12$human_start <=28500000,]
CHO_b_28500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=28500000& isolated_HSA_13_CHO_12$human_start <=30000000,]
CHO_b_42000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=42000000& isolated_HSA_13_CHO_12$human_start <=43500000,]
CHO_b_73500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=73500000& isolated_HSA_13_CHO_12$human_start <=75000000,]
CHO_b_94500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=94500000& isolated_HSA_13_CHO_12$human_start <=96000000,]
CHO_b_97500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=97500000& isolated_HSA_13_CHO_12$human_start <=99000000,]
CHO_b_100500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=100500000& isolated_HSA_13_CHO_12$human_start <=102000000,]
CHO_b_103500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=103500000& isolated_HSA_13_CHO_12$human_start <=105000000,]
CHO_b_105000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=105000000& isolated_HSA_13_CHO_12$human_start <=106500000,]
CHO_b_106500000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=106500000& isolated_HSA_13_CHO_12$human_start <=108000000,]
CHO_b_108000000_window <- isolated_HSA_13_CHO_12[isolated_HSA_13_CHO_12$human_end >=108000000& isolated_HSA_13_CHO_12$human_start <=109500000,]

# identifying recombination rate category in sloth
c_83089645_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 83089645, end =84669877))
c_84769793_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 84769793, end =86176971))
c_86207344_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 86207344, end =87412992))
c_9605861_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 9605861, end =11151238))
c_33852918_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 33852918, end =35544992))
c_55733939_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 55733939, end =57269703))
c_58828368_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 58828368, end =60264462))
c_62040612_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 62040612, end =63563874))
c_65131609_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 65131609, end =66839028))
c_66878792_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 66878792, end =68328353))
c_68334665_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 68334665, end =69793029))
c_70008002_AEK14_CHO <- GRanges(seqnames = 'CHO_chr12', ranges = IRanges(start = 70008002, end =71335511))

subsetByOverlaps(CHO_12_granges,c_83089645_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_84769793_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_86207344_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_9605861_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_33852918_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_55733939_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_58828368_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_62040612_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_65131609_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_66878792_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_68334665_AEK14_CHO)
subsetByOverlaps(CHO_12_granges,c_70008002_AEK14_CHO)

###### Ancestral Chromosome 15 (human 8q) ##############################################

# narrowing down to collinear chromosomes

FCA_F2_granges <- toGRanges(FCA_chrF2_ordered,start=FCA_chrF2_ordered$start,end=FCA_chrF2_ordered$end)

OAF_7_granges <- toGRanges(OAF_chr7_ordered,start=OAF_chr7_ordered$start,end=OAF_chr7_ordered$end)

CHO_13_granges <- toGRanges(CHO_chr13_ordered,start=CHO_chr13_ordered$start,end=CHO_chr13_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_8_FCA_F2 <- dplyr::filter(HSA_FCA_coords, grepl(8,Human))
isolated_HSA_8_FCA_F2 <- dplyr::filter(HSA_8_FCA_F2, grepl("chrF2",Cat))
isolated_HSA_8_FCA_F2 <- data.frame(isolated_HSA_8_FCA_F2)
colnames(isolated_HSA_8_FCA_F2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_8_FCA_F2 <- dplyr::filter(isolated_HSA_8_FCA_F2, human_chr!=18)

AEK15_99000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=99000000& isolated_HSA_8_FCA_F2$human_start <=100500000,]
AEK15_108000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=108000000& isolated_HSA_8_FCA_F2$human_start <=109500000,]
AEK15_114000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=114000000& isolated_HSA_8_FCA_F2$human_start <=115500000,]
AEK15_115500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=115500000& isolated_HSA_8_FCA_F2$human_start <=117000000,]

# identifying recombination rate category in cat
c_45122110_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 45122110, end =46495944))
c_53081092_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 53081092, end =54502905))
c_58610141_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 58610141, end =59720083))
c_59731747_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 59731747, end =61097848))

subsetByOverlaps(FCA_F2_granges,c_45122110_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_53081092_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_58610141_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_59731747_AEK15_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_8_OAF_7 <- dplyr::filter(HSA_OAF_coords, grepl(8,Human))
isolated_HSA_8_OAF_7 <- dplyr::filter(HSA_8_OAF_7, grepl("chr7",Aardvark))
isolated_HSA_8_OAF_7 <- data.frame(isolated_HSA_8_OAF_7)
colnames(isolated_HSA_8_OAF_7) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_8_OAF_7 <- dplyr::filter(isolated_HSA_8_OAF_7, human_chr!=18)

OAF_b_99000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=99000000& isolated_HSA_8_OAF_7$human_start <=100500000,]
OAF_b_108000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=108000000& isolated_HSA_8_OAF_7$human_start <=109500000,]
OAF_b_114000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=114000000& isolated_HSA_8_OAF_7$human_start <=115500000,]
OAF_b_115500000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=115500000& isolated_HSA_8_OAF_7$human_start <=117000000,]

# identifying recombination rate category in aardvark
c_38776953_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 38776953, end =40503383))
c_29403516_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 29403516, end =30993379))
c_23383069_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 23383069, end =24545714))
c_21731561_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 21731561, end =23369317))

subsetByOverlaps(OAF_7_granges,c_38776953_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_29403516_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_23383069_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_21731561_AEK15_OAF)

# gathering coordinates for low regions between human and sloth
HSA_8_CHO_13 <- dplyr::filter(HSA_CHO_coords, grepl(8,Human))
isolated_HSA_8_CHO_13 <- dplyr::filter(HSA_8_CHO_13, grepl("chr13",Sloth))
isolated_HSA_8_CHO_13 <- data.frame(isolated_HSA_8_CHO_13)
colnames(isolated_HSA_8_CHO_13) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_8_CHO_13 <- dplyr::filter(isolated_HSA_8_CHO_13, human_chr!=18)

CHO_b_99000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=99000000& isolated_HSA_8_CHO_13$human_start <=100500000,]
CHO_b_108000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=108000000& isolated_HSA_8_CHO_13$human_start <=109500000,]
CHO_b_114000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=114000000& isolated_HSA_8_CHO_13$human_start <=115500000,]
CHO_b_115500000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=115500000& isolated_HSA_8_CHO_13$human_start <=117000000,]

# identifying recombination rate category in sloth
c_42848298_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 42848298, end =44654136))
c_33561248_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 33561248, end =35270544))
c_27662001_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 27662001, end =28900102))
c_26287706_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 26287706, end =27651017))

subsetByOverlaps(CHO_13_granges,c_42848298_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_33561248_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_27662001_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_26287706_AEK15_CHO)

# gathering coordinates for high regions between human and cat
HSA_8_FCA_F2 <- dplyr::filter(HSA_FCA_coords, grepl(8,Human))
isolated_HSA_8_FCA_F2 <- dplyr::filter(HSA_8_FCA_F2, grepl("chrF2",Cat))
isolated_HSA_8_FCA_F2 <- data.frame(isolated_HSA_8_FCA_F2)
colnames(isolated_HSA_8_FCA_F2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")
isolated_HSA_8_FCA_F2 <- dplyr::filter(isolated_HSA_8_FCA_F2, human_chr!=18)

AEK15_6000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=6000000& isolated_HSA_8_FCA_F2$human_start <=7500000,]
AEK15_121500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=121500000& isolated_HSA_8_FCA_F2$human_start <=123000000,]
AEK15_126000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=126000000& isolated_HSA_8_FCA_F2$human_start <=127500000,]
AEK15_130500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=130500000& isolated_HSA_8_FCA_F2$human_start <=132000000,]
AEK15_138000000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=138000000& isolated_HSA_8_FCA_F2$human_start <=139500000,]
AEK15_139500000_window <- isolated_HSA_8_FCA_F2[isolated_HSA_8_FCA_F2$human_end >=139500000& isolated_HSA_8_FCA_F2$human_start <=141000000,]

# identifying recombination rate category in cat
c_65022370_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 65022370, end =66184616))
c_68674028_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 68674028, end =69868810))
c_72414110_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 72414110, end =73541112))
c_78328155_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 78328155, end =79302674))
c_79409308_AEK15_FCA <- GRanges(seqnames = 'FCA_chrF2', ranges = IRanges(start = 79409308, end =80537312))

subsetByOverlaps(FCA_F2_granges,c_65022370_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_68674028_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_72414110_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_78328155_AEK15_FCA)
subsetByOverlaps(FCA_F2_granges,c_79409308_AEK15_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_8_OAF_7 <- dplyr::filter(HSA_OAF_coords, grepl(8,Human))
isolated_HSA_8_OAF_7 <- dplyr::filter(HSA_8_OAF_7, grepl("chr7",Aardvark))
isolated_HSA_8_OAF_7 <- data.frame(isolated_HSA_8_OAF_7)
colnames(isolated_HSA_8_OAF_7) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")
isolated_HSA_8_OAF_7 <- dplyr::filter(isolated_HSA_8_OAF_7, human_chr!=18)

OAF_b_60000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=60000000& isolated_HSA_8_OAF_7$human_start <=61500000,]
OAF_b_121500000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=121500000& isolated_HSA_8_OAF_7$human_start <=123000000,]
OAF_b_126000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=126000000& isolated_HSA_8_OAF_7$human_start <=127500000,]
OAF_b_130500000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=130500000& isolated_HSA_8_OAF_7$human_start <=132000000,]
OAF_b_138000000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=138000000& isolated_HSA_8_OAF_7$human_start <=139500000,]
OAF_b_139500000_window <- isolated_HSA_8_OAF_7[isolated_HSA_8_OAF_7$human_end >=139500000& isolated_HSA_8_OAF_7$human_start <=141000000,]

# identifying recombination rate category in aardvark
c_89403997_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 89403997, end =91686430))
c_15779201_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 15779201, end =17075288))
c_12546533_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 12546533, end =13917195))
c_8337264_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 8337264, end =9410491))
c_2738568_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 2738568, end =3715150))
c_1749621_AEK15_OAF <- GRanges(seqnames = 'OAF_chr7', ranges = IRanges(start = 1749621, end =2719686))

subsetByOverlaps(OAF_7_granges,c_89403997_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_15779201_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_12546533_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_8337264_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_2738568_AEK15_OAF)
subsetByOverlaps(OAF_7_granges,c_1749621_AEK15_OAF)

# gathering coordinates for high regions between human and sloth
HSA_8_CHO_13 <- dplyr::filter(HSA_CHO_coords, grepl(8,Human))
isolated_HSA_8_CHO_13 <- dplyr::filter(HSA_8_CHO_13, grepl("chr13",Sloth))
isolated_HSA_8_CHO_13 <- data.frame(isolated_HSA_8_CHO_13)
colnames(isolated_HSA_8_CHO_13) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")
isolated_HSA_8_CHO_13 <- dplyr::filter(isolated_HSA_8_CHO_13, human_chr!=18)

CHO_b_6000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=6000000& isolated_HSA_8_CHO_13$human_start <=61500000,]
CHO_b_121500000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=121500000& isolated_HSA_8_CHO_13$human_start <=123000000,]
CHO_b_126000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=126000000& isolated_HSA_8_CHO_13$human_start <=127500000,]
CHO_b_130500000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=130500000& isolated_HSA_8_CHO_13$human_start <=132000000,]
CHO_b_138000000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=138000000& isolated_HSA_8_CHO_13$human_start <=139500000,]
CHO_b_139500000_window <- isolated_HSA_8_CHO_13[isolated_HSA_8_CHO_13$human_end >=139500000& isolated_HSA_8_CHO_13$human_start <=141000000,]

# identifying recombination rate category in sloth
c_80742653_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 80742653, end =82208481))
c_20349623_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 20349623, end =21672848))
c_16416807_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 16416807, end =17660293))
c_12500748_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 12500748, end =13799793))
c_5817564_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 5817564, end =6959652))
c_4287405_AEK15_CHO <- GRanges(seqnames = 'CHO_chr13', ranges = IRanges(start = 4287405, end =5591416))

subsetByOverlaps(CHO_13_granges,c_80742653_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_20349623_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_16416807_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_12500748_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_5817564_AEK15_CHO)
subsetByOverlaps(CHO_13_granges,c_4287405_AEK15_CHO)

###### Ancestral Chromosome 16 (human 17) ##############################################

# narrowing down to collinear chromosomes

FCA_E1_granges <- toGRanges(FCA_chrE1_ordered,start=FCA_chrE1_ordered$start,end=FCA_chrE1_ordered$end)

OAF_8_granges <- toGRanges(OAF_chr8_ordered,start=OAF_chr8_ordered$start,end=OAF_chr8_ordered$end)

CHO_16_granges <- toGRanges(CHO_chr16_ordered,start=CHO_chr16_ordered$start,end=CHO_chr16_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_17_FCA_E1 <- dplyr::filter(HSA_FCA_coords, grepl(17,Human))
isolated_HSA_17_FCA_E1 <- dplyr::filter(HSA_17_FCA_E1, grepl("chrE1",Cat))
isolated_HSA_17_FCA_E1 <- data.frame(isolated_HSA_17_FCA_E1)
colnames(isolated_HSA_17_FCA_E1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK16_27000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=27000000& isolated_HSA_17_FCA_E1$human_start <=28500000,]
AEK16_28500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=28500000& isolated_HSA_17_FCA_E1$human_start <=30000000,]
AEK16_52500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=52500000& isolated_HSA_17_FCA_E1$human_start <=54000000,]
AEK16_63000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=63000000& isolated_HSA_17_FCA_E1$human_start <=64500000,]

# identifying recombination rate category in cat
c_18273905_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 18273905, end =19223365))
c_16952313_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 16952313, end =18256113))
c_32183600_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 32183600, end =33254036))
c_45941228_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 45941228, end =47096732))

subsetByOverlaps(FCA_E1_granges,c_18273905_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_16952313_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_32183600_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_45941228_AEK16_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_17_OAF_8 <- dplyr::filter(HSA_OAF_coords, grepl(17,Human))
isolated_HSA_17_OAF_8 <- dplyr::filter(HSA_17_OAF_8, grepl("chr8",Aardvark))
isolated_HSA_17_OAF_8 <- data.frame(isolated_HSA_17_OAF_8)
colnames(isolated_HSA_17_OAF_8) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_27000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=27000000& isolated_HSA_17_OAF_8$human_start <=28500000,]
OAF_b_28500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=28500000& isolated_HSA_17_OAF_8$human_start <=30000000,]
OAF_b_52500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=52500000& isolated_HSA_17_OAF_8$human_start <=54000000,]
OAF_b_63000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=63000000& isolated_HSA_17_OAF_8$human_start <=64500000,]

# identifying recombination rate category in aardvark
c_148572502_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 148572502, end =149268833))
c_147621267_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 147621267, end = 148559994))
c_164043654_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 164043654, end =165339142))
c_135111237_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 135111237, end =136509369))

subsetByOverlaps(OAF_8_granges,c_148572502_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_147621267_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_164043654_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_135111237_AEK16_OAF)

# gathering coordinates for low regions between human and sloth
HSA_17_CHO_16 <- dplyr::filter(HSA_CHO_coords, grepl(17,Human))
isolated_HSA_17_CHO_16 <- dplyr::filter(HSA_17_CHO_16, grepl("chr16",Sloth))
isolated_HSA_17_CHO_16 <- data.frame(isolated_HSA_17_CHO_16)
colnames(isolated_HSA_17_CHO_16) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_27000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=27000000& isolated_HSA_17_CHO_16$human_start <=28500000,]
CHO_b_28500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=28500000& isolated_HSA_17_CHO_16$human_start <=30000000,]
CHO_b_52500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=52500000& isolated_HSA_17_CHO_16$human_start <=54000000,]
CHO_b_63000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=63000000& isolated_HSA_17_CHO_16$human_start <=64500000,]

# identifying recombination rate category in sloth
c_21164031_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 21164031, end =22211496))
c_19873860_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 19873860, end =21159487))
c_36635583_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 36635583, end =37791831))
c_48620209_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 48620209, end =50084072))

subsetByOverlaps(CHO_16_granges,c_21164031_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_19873860_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_36635583_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_48620209_AEK16_CHO)

# gathering coordinates for high regions between human and cat
HSA_17_FCA_E1 <- dplyr::filter(HSA_FCA_coords, grepl(17,Human))
isolated_HSA_17_FCA_E1 <- dplyr::filter(HSA_17_FCA_E1, grepl("chrE1",Cat))
isolated_HSA_17_FCA_E1 <- data.frame(isolated_HSA_17_FCA_E1)
colnames(isolated_HSA_17_FCA_E1) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK16_12000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=12000000& isolated_HSA_17_FCA_E1$human_start <=13500000,]
AEK16_13500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=13500000& isolated_HSA_17_FCA_E1$human_start <=15000000,]
AEK16_31500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=31500000& isolated_HSA_17_FCA_E1$human_start <=33000000,]
AEK16_33000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=33000000& isolated_HSA_17_FCA_E1$human_start <=34500000,]
AEK16_72000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=72000000& isolated_HSA_17_FCA_E1$human_start <=73500000,]
AEK16_73500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=73500000& isolated_HSA_17_FCA_E1$human_start <=75000000,]
AEK16_76500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=76500000& isolated_HSA_17_FCA_E1$human_start <=78000000,]
AEK16_78000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=78000000& isolated_HSA_17_FCA_E1$human_start <=79500000,]
AEK16_79500000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=79500000& isolated_HSA_17_FCA_E1$human_start <=81000000,]
AEK16_81000000_window <- isolated_HSA_17_FCA_E1[isolated_HSA_17_FCA_E1$human_end >=81000000& isolated_HSA_17_FCA_E1$human_start <=82500000,]

# identifying recombination rate category in cat
c_602928_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 602928, end =7432880))
c_7433002_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 7433002, end =8644045))
c_19607196_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 19607196, end =20924003))
c_20939609_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 20939609, end =22231161))
c_52956053_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 52956053, end =54158726))
c_54175099_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 54175099, end =55473410))
c_56709193_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 56709193, end =57733174))
c_57778021_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 57778021, end =58843799))
c_58883039_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 58883039, end =59923021))
c_60008755_AEK16_FCA <- GRanges(seqnames = 'FCA_chrE1', ranges = IRanges(start = 60008755, end =61012753))

subsetByOverlaps(FCA_E1_granges,c_6082058_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_7433002_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_19607196_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_20939609_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_52956053_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_54175099_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_56709193_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_57778021_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_58883039_AEK16_FCA)
subsetByOverlaps(FCA_E1_granges,c_60008755_AEK16_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_17_OAF_8 <- dplyr::filter(HSA_OAF_coords, grepl(17,Human))
isolated_HSA_17_OAF_8 <- dplyr::filter(HSA_17_OAF_8, grepl("chr8",Aardvark))
isolated_HSA_17_OAF_8 <- data.frame(isolated_HSA_17_OAF_8)
colnames(isolated_HSA_17_OAF_8) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_12000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=12000000& isolated_HSA_17_OAF_8$human_start <=13500000,]
OAF_b_13500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=13500000& isolated_HSA_17_OAF_8$human_start <=15000000,]
OAF_b_31500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=31500000& isolated_HSA_17_OAF_8$human_start <=33000000,]
OAF_b_33000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=33000000& isolated_HSA_17_OAF_8$human_start <=34500000,]
OAF_b_72000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=72000000& isolated_HSA_17_OAF_8$human_start <=73500000,]
OAF_b_73500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=73500000& isolated_HSA_17_OAF_8$human_start <=75000000,]
OAF_b_76500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=76500000& isolated_HSA_17_OAF_8$human_start <=78000000,]
OAF_b_78000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=78000000& isolated_HSA_17_OAF_8$human_start <=79500000,]
OAF_b_79500000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=79500000& isolated_HSA_17_OAF_8$human_start <=81000000,]
OAF_b_81000000_window <- isolated_HSA_17_OAF_8[isolated_HSA_17_OAF_8$human_end >=81000000& isolated_HSA_17_OAF_8$human_start <=82500000,]

# identifying recombination rate category in aardvark
c_2927349_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 2927349, end =6126752))
c_6127081_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 6127081, end =8676607))
c_149884357_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 149884357, end =151354635))
c_151387645_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 151387645, end =152886719))
c_127304299_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 127304299, end =128649688))
c_125768442_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 125768442, end =127292540))
c_123258847_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 123258847, end =124251326))
c_121882198_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 121882198, end =123167430))
c_121025894_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 121025894, end =121802953))
c_119856007_AEK16_OAF <- GRanges(seqnames = 'OAF_chr8', ranges = IRanges(start = 119856007, end =120908867))

subsetByOverlaps(OAF_8_granges,c_2927349_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_6127081_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_149884357_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_151387645_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_127304299_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_125768442_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_123258847_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_121882198_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_121025894_AEK16_OAF)
subsetByOverlaps(OAF_8_granges,c_119856007_AEK16_OAF)

# gathering coordinates for high regions between human and sloth
HSA_17_CHO_16 <- dplyr::filter(HSA_CHO_coords, grepl(17,Human))
isolated_HSA_17_CHO_16 <- dplyr::filter(HSA_17_CHO_16, grepl("chr16",Sloth))
isolated_HSA_17_CHO_16 <- data.frame(isolated_HSA_17_CHO_16)
colnames(isolated_HSA_17_CHO_16) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_12000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=12000000& isolated_HSA_17_CHO_16$human_start <=13500000,]
CHO_b_13500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=13500000& isolated_HSA_17_CHO_16$human_start <=15000000,]
CHO_b_31500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=31500000& isolated_HSA_17_CHO_16$human_start <=33000000,]
CHO_b_33000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=33000000& isolated_HSA_17_CHO_16$human_start <=34500000,]
CHO_b_72000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=72000000& isolated_HSA_17_CHO_16$human_start <=73500000,]
CHO_b_73500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=73500000& isolated_HSA_17_CHO_16$human_start <=75000000,]
CHO_b_76500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=76500000& isolated_HSA_17_CHO_16$human_start <=78000000,]
CHO_b_78000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=78000000& isolated_HSA_17_CHO_16$human_start <=79500000,]
CHO_b_79500000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=79500000& isolated_HSA_17_CHO_16$human_start <=81000000,]
CHO_b_81000000_window <- isolated_HSA_17_CHO_16[isolated_HSA_17_CHO_16$human_end >=81000000& isolated_HSA_17_CHO_16$human_start <=82500000,]

# identifying recombination rate category in sloth
c_5079463_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 5079463, end =6478872))
c_3817269_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 3817269, end =5051055))
c_22714126_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 22714126, end =24111519))
c_24123723_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 24123723, end =25267125))
c_57839205_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 57839205, end =59160944))
c_59180212_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 59180212, end =60606217))
c_62268313_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 62268313, end =63487313))
c_63550521_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 63550521, end =64827968))
c_64843922_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 64843922, end =66082707))
c_66149508_AEK16_CHO <- GRanges(seqnames = 'CHO_chr16', ranges = IRanges(start = 66149508, end =67391009))

subsetByOverlaps(CHO_16_granges,c_5079463_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_3817269_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_22714126_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_24123723_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_57839205_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_59180212_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_62268313_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_63550521_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_64843922_AEK16_CHO)
subsetByOverlaps(CHO_16_granges,c_66149508_AEK16_CHO)

###### Ancestral Chromosome 17 (human 18) ##############################################

# narrowing down to collinear chromosomes

FCA_D3_granges <- toGRanges(FCA_chrD3_ordered,start=FCA_chrD3_ordered$start,end=FCA_chrD3_ordered$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_15_granges <- toGRanges(CHO_chr15_ordered,start=CHO_chr15_ordered$start,end=CHO_chr15_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_18_FCA_D3 <- dplyr::filter(HSA_FCA_coords, grepl(18,Human))
isolated_HSA_18_FCA_D3 <- dplyr::filter(HSA_18_FCA_D3, grepl("chrD3",Cat))
isolated_HSA_18_FCA_D3 <- data.frame(isolated_HSA_18_FCA_D3)
colnames(isolated_HSA_18_FCA_D3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK17_19500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=19500000& isolated_HSA_18_FCA_D3$human_start <=21000000,]
AEK17_34500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=34500000& isolated_HSA_18_FCA_D3$human_start <=36000000,]

# identifying recombination rate category in cat
c_43500000_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 43500000, end =43831932))
c_55898131_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 55898131, end =57158554))

subsetByOverlaps(FCA_D3_granges,c_43500000_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_55898131_AEK17_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_18_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(18,Human))
isolated_HSA_18_OAF_6 <- dplyr::filter(HSA_18_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_18_OAF_6 <- data.frame(isolated_HSA_18_OAF_6)
colnames(isolated_HSA_18_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_19500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=19500000& isolated_HSA_18_OAF_6$human_start <=21000000,]
OAF_b_34500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=34500000& isolated_HSA_18_OAF_6$human_start <=36000000,]

# identifying recombination rate category in aardvark
c_72353131_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 72353131, end =72406335))
c_49641162_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 49641162, end =53510175))

subsetByOverlaps(OAF_6_granges,c_72353131_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_49641162_AEK17_OAF)

# gathering coordinates for low regions between human and sloth
HSA_18_CHO_15 <- dplyr::filter(HSA_CHO_coords, grepl(18,Human))
isolated_HSA_18_CHO_15 <- dplyr::filter(HSA_18_CHO_15, grepl("chr15",Sloth))
isolated_HSA_18_CHO_15 <- data.frame(isolated_HSA_18_CHO_15)
colnames(isolated_HSA_18_CHO_15) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_19500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=19500000& isolated_HSA_18_CHO_15$human_start <=21000000,]
CHO_b_34500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=34500000& isolated_HSA_18_CHO_15$human_start <=36000000,]

# identifying recombination rate category in sloth
c_59529866_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 59529866, end =59573197))
c_44263624_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 44263624, end =45678038))

subsetByOverlaps(CHO_15_granges,c_59529866_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_44263624_AEK17_CHO)

# gathering coordinates for high regions between human and cat
HSA_18_FCA_D3 <- dplyr::filter(HSA_FCA_coords, grepl(18,Human))
isolated_HSA_18_FCA_D3 <- dplyr::filter(HSA_18_FCA_D3, grepl("chrD3",Cat))
isolated_HSA_18_FCA_D3 <- data.frame(isolated_HSA_18_FCA_D3)
colnames(isolated_HSA_18_FCA_D3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK17_0_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=0& isolated_HSA_18_FCA_D3$human_start <=1500000,]
AEK17_1500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=1500000& isolated_HSA_18_FCA_D3$human_start <=3000000,]
AEK17_3000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=3000000& isolated_HSA_18_FCA_D3$human_start <=4500000,]
AEK17_4500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=4500000& isolated_HSA_18_FCA_D3$human_start <=6000000,]
AEK17_6000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=6000000& isolated_HSA_18_FCA_D3$human_start <=7500000,]
AEK17_7500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=7500000& isolated_HSA_18_FCA_D3$human_start <=9000000,]
AEK17_9000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=9000000& isolated_HSA_18_FCA_D3$human_start <=10500000,]
AEK17_25500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=25500000& isolated_HSA_18_FCA_D3$human_start <=27000000,]
AEK17_27000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=27000000& isolated_HSA_18_FCA_D3$human_start <=28500000,]
AEK17_31500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=31500000& isolated_HSA_18_FCA_D3$human_start <=33000000,]
AEK17_48000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=48000000& isolated_HSA_18_FCA_D3$human_start <=49500000,]
AEK17_58500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=58500000& isolated_HSA_18_FCA_D3$human_start <=60000000,]
AEK17_60000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=60000000& isolated_HSA_18_FCA_D3$human_start <=61500000,]
AEK17_67500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=67500000& isolated_HSA_18_FCA_D3$human_start <=69000000,]
AEK17_72000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=72000000& isolated_HSA_18_FCA_D3$human_start <=73500000,]
AEK17_73500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=73500000& isolated_HSA_18_FCA_D3$human_start <=75000000,]
AEK17_75000000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=75000000& isolated_HSA_18_FCA_D3$human_start <=76500000,]
AEK17_76500000_window <- isolated_HSA_18_FCA_D3[isolated_HSA_18_FCA_D3$human_end >=76500000& isolated_HSA_18_FCA_D3$human_start <=78000000,]

# identifying recombination rate category in cat
c_42562098_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 42562098, end =43500000))
c_40973037_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 40973037, end =42534179))
c_39630509_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 39630509, end =40910892))
c_38204519_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 38204519, end =39548278))
c_36777151_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 36777151, end =38169169))
c_35406315_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 35406315, end =36740377))
c_34068821_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 34068821, end =35336817))
c_47929009_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 47929009, end =49284021))
c_49293127_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 49293127, end =50592558))
c_53238204_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 53238204, end =54506814))
c_67884978_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 67884978, end =69088023))
c_77028447_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 77028447, end =78064500))
c_78207126_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 78207126, end =79422003))
c_84426888_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 84426888, end =85579875))
c_88041680_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 88041680, end =89094448))
c_89145758_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 89145758, end =90372244))
c_90379712_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 90379712, end =91618679))
c_91645349_AEK17_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 91645349, end =92593183))

subsetByOverlaps(FCA_D3_granges,c_42562098_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_40973037_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_39630509_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_38204519_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_36777151_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_35406315_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_34068821_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_47929009_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_49293127_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_53238204_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_67884978_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_77028447_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_78207126_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_84426888_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_88041680_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_89145758_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_90379712_AEK17_FCA)
subsetByOverlaps(FCA_D3_granges,c_91645349_AEK17_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_18_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(18,Human))
isolated_HSA_18_OAF_6 <- dplyr::filter(HSA_18_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_18_OAF_6 <- data.frame(isolated_HSA_18_OAF_6)
colnames(isolated_HSA_18_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_0_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=0& isolated_HSA_18_OAF_6$human_start <=1500000,]
OAF_b_1500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=1500000& isolated_HSA_18_OAF_6$human_start <=3000000,]
OAF_b_3000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=3000000& isolated_HSA_18_OAF_6$human_start <=4500000,]
OAF_b_4500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=4500000& isolated_HSA_18_OAF_6$human_start <=6000000,]
OAF_b_6000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=6000000& isolated_HSA_18_OAF_6$human_start <=7500000,]
OAF_b_7500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=7500000& isolated_HSA_18_OAF_6$human_start <=9000000,]
OAF_b_9000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=9000000& isolated_HSA_18_OAF_6$human_start <=10500000,]
OAF_b_25500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=25500000& isolated_HSA_18_OAF_6$human_start <=27000000,]
OAF_b_27000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=27000000& isolated_HSA_18_OAF_6$human_start <=28500000,]
OAF_b_31500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=31500000& isolated_HSA_18_OAF_6$human_start <=33000000,]
OAF_b_48000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=48000000& isolated_HSA_18_OAF_6$human_start <=49500000,]
OAF_b_58500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=58500000& isolated_HSA_18_OAF_6$human_start <=60000000,]
OAF_b_60000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=60000000& isolated_HSA_18_OAF_6$human_start <=61500000,]
OAF_b_67500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=67500000& isolated_HSA_18_OAF_6$human_start <=69000000,]
OAF_b_72000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=72000000& isolated_HSA_18_OAF_6$human_start <=73500000,]
OAF_b_73500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=73500000& isolated_HSA_18_OAF_6$human_start <=75000000,]
OAF_b_75000000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=75000000& isolated_HSA_18_OAF_6$human_start <=76500000,]
OAF_b_76500000_window <- isolated_HSA_18_OAF_6[isolated_HSA_18_OAF_6$human_end >=76500000& isolated_HSA_18_OAF_6$human_start <=78000000,]

# identifying recombination rate category in aardvark
c_72532966_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 72532966, end =74456430))
c_74574860_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 74574860, end =77151178))
c_77333096_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 77333096, end =79220615))
c_79595074_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 79595074, end =82046583))
c_82135841_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 82135841, end =84369820))
c_84430956_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 84430956, end =86440968))
c_87048217_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 87048217, end =89838608))
c_62899526_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 62899526, end =65089894))
c_60437355_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 60437355, end =62850768))
c_53510175_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 53510175, end =55674258))
c_32408606_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 32408606, end =33630324))
c_20967488_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 20967488, end =22027974))
c_19081536_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 19081536, end =20505633))
c_11434372_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 11434372, end =12436227))
c_6301990_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 6301990, end =7648775))
c_4655456_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 4655456, end =5961411))
c_3166079_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 3166079, end =4646110))
c_1865308_AEK17_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 1865308, end =3058983))

subsetByOverlaps(OAF_6_granges,c_72532966_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_74574860_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_77333096_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_79595074_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_82135841_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_84430956_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_87048217_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_62899526_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_60437355_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_53510175_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_32408606_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_20967488_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_19081536_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_11434372_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_6301990_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_4655456_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_3166079_AEK17_OAF)
subsetByOverlaps(OAF_6_granges,c_1865308_AEK17_OAF)

# gathering coordinates for high regions between human and sloth
HSA_18_CHO_15 <- dplyr::filter(HSA_CHO_coords, grepl(18,Human))
isolated_HSA_18_CHO_15 <- dplyr::filter(HSA_18_CHO_15, grepl("chr15",Sloth))
isolated_HSA_18_CHO_15 <- data.frame(isolated_HSA_18_CHO_15)
colnames(isolated_HSA_18_CHO_15) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_0_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=0& isolated_HSA_18_CHO_15$human_start <=1500000,]
CHO_b_1500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=1500000& isolated_HSA_18_CHO_15$human_start <=3000000,]
CHO_b_3000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=3000000& isolated_HSA_18_CHO_15$human_start <=4500000,]
CHO_b_4500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=4500000& isolated_HSA_18_CHO_15$human_start <=6000000,]
CHO_b_6000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=6000000& isolated_HSA_18_CHO_15$human_start <=7500000,]
CHO_b_7500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=7500000& isolated_HSA_18_CHO_15$human_start <=9000000,]
CHO_b_9000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=9000000& isolated_HSA_18_CHO_15$human_start <=10500000,]
CHO_b_25500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=25500000& isolated_HSA_18_CHO_15$human_start <=27000000,]
CHO_b_27000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=27000000& isolated_HSA_18_CHO_15$human_start <=28500000,]
CHO_b_31500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=31500000& isolated_HSA_18_CHO_15$human_start <=33000000,]
CHO_b_48000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=48000000& isolated_HSA_18_CHO_15$human_start <=49500000,]
CHO_b_58500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=58500000& isolated_HSA_18_CHO_15$human_start <=60000000,]
CHO_b_60000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=60000000& isolated_HSA_18_CHO_15$human_start <=61500000,]
CHO_b_67500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=67500000& isolated_HSA_18_CHO_15$human_start <=69000000,]
CHO_b_72000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=72000000& isolated_HSA_18_CHO_15$human_start <=73500000,]
CHO_b_73500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=73500000& isolated_HSA_18_CHO_15$human_start <=75000000,]
CHO_b_75000000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=75000000& isolated_HSA_18_CHO_15$human_start <=76500000,]
CHO_b_76500000_window <- isolated_HSA_18_CHO_15[isolated_HSA_18_CHO_15$human_end >=76500000& isolated_HSA_18_CHO_15$human_start <=78000000,]

# identifying recombination rate category in sloth
c_59721750_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 59721750, end =61031004))
c_61272051_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 61272051, end =62796400))
c_62830101_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 62830101, end =64235539))
c_64477344_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 64477344, end =65638901))
c_65721223_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 65721223, end =67085607))
c_67114899_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 67114899, end =68479724))
c_68626175_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 68626175, end =70106981))
c_52825166_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 52825166, end =54477236))
c_51548362_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 51548362, end =52818654))
c_47267638_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 47267638, end =48726140))
c_31035195_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 31035195, end =32483137))
c_20401614_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 20401614, end =21791999))
c_18983908_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 18983908, end =20102712))
c_11525382_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 11525382, end =12925544))
c_7205153_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 7205153, end =8451815))
c_5607116_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 5607116, end =7013169))
c_4166514_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 4166514, end =5598909))
c_2711500_AEK17_CHO <- GRanges(seqnames = 'CHO_chr15', ranges = IRanges(start = 2711500, end =4142232))

subsetByOverlaps(CHO_15_granges,c_59721750_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_61272051_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_62830101_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_64477344_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_65721223_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_67114899_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_68626175_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_52825166_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_51548362_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_47267638_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_31035195_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_20401614_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_18983908_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_11525382_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_7205153_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_5607116_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_4166514_AEK17_CHO)
subsetByOverlaps(CHO_15_granges,c_2711500_AEK17_CHO)

###### Ancestral Chromosome 18 (human 19/16) ##############################################

# narrowing down to collinear chromosomes
FCA_E2_granges <- toGRanges(FCA_chrE2_ordered,start=FCA_chrE2_ordered$start,end=FCA_chrE2_ordered$end)

OAF_1_granges <- toGRanges(OAF_chr1_ordered,start=OAF_chr1_ordered$start,end=OAF_chr1_ordered$end)

CHO_2_18 <- rbind(CHO_chr2_ordered,CHO_chr18_ordered)

CHO_2_18_granges <- toGRanges(CHO_2_18,start=CHO_2_18$start,end=CHO_2_18$end)

# gathering coordinates for low regions between human and cat

# human chr 19
HSA_19_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl(19,Human))
isolated_HSA_19_FCA_E2 <- dplyr::filter(HSA_19_FCA_E2, grepl("chrE2",Cat))
isolated_HSA_19_FCA_E2 <- data.frame(isolated_HSA_19_FCA_E2)
colnames(isolated_HSA_19_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK18_19_27000000_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=27000000& isolated_HSA_19_FCA_E2$human_start <=28500000,]
AEK18_19_42000000_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=42000000& isolated_HSA_19_FCA_E2$human_start <=43500000,]

# human chr 16
HSA_16_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl(16,Human))
isolated_HSA_16_FCA_E2 <- dplyr::filter(HSA_16_FCA_E2, grepl("chrE2",Cat))
isolated_HSA_16_FCA_E2 <- data.frame(isolated_HSA_16_FCA_E2)
colnames(isolated_HSA_16_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK18_46500000_window <- isolated_HSA_16_FCA_E2[isolated_HSA_16_FCA_E2$human_end >=46500000& isolated_HSA_16_FCA_E2$human_start <=48000000,]
AEK18_67500000_window <- isolated_HSA_16_FCA_E2[isolated_HSA_16_FCA_E2$human_end >=67500000& isolated_HSA_16_FCA_E2$human_start <=69000000,]

# identifying recombination rate category in cat
c_23522500_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 23522500, end =24222098))
c_12700769_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 12700769, end =13371441))
c_24785753_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 24785753, end =26226255))
c_43041231_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 43041231, end =44306321))

subsetByOverlaps(FCA_E2_granges,c_23522500_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_12700769_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_24785753_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_43041231_AEK18_FCA)

# gathering coordinates for low regions between human and aardvark

# human chr 19
HSA_19_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(19,Human))
isolated_HSA_19_OAF_1 <- dplyr::filter(HSA_19_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_19_OAF_1 <- data.frame(isolated_HSA_19_OAF_1)
colnames(isolated_HSA_19_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_19_b_27000000_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=27000000& isolated_HSA_19_OAF_1$human_start <=28500000,]
OAF_19_b_42000000_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=42000000& isolated_HSA_19_OAF_1$human_start <=43500000,]

# human chr 16
HSA_16_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(16,Human))
isolated_HSA_16_OAF_1 <- dplyr::filter(HSA_16_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_16_OAF_1 <- data.frame(isolated_HSA_16_OAF_1)
colnames(isolated_HSA_16_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_16_b_46500000_window <- isolated_HSA_16_OAF_1[isolated_HSA_16_OAF_1$human_end >=46500000& isolated_HSA_16_OAF_1$human_start <=48000000,]
OAF_16_b_67500000_window <- isolated_HSA_16_OAF_1[isolated_HSA_16_OAF_1$human_end >=67500000& isolated_HSA_16_OAF_1$human_start <=69000000,]

# identifying recombination rate category in aardvark
c_29488291_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 29488291, end =29908493))
c_30154038_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 30154038, end =31924509))
c_10151487_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 10151487, end =10858703))
c_50206143_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 50206143, end =50758085))

subsetByOverlaps(OAF_1_granges,c_29488291_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_30154038_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_10151487_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_50206143_AEK18_OAF)

# gathering coordinates for low regions between human and sloth

# human chr 19
HSA_19_CHO_2 <- dplyr::filter(HSA_CHO_coords, grepl(19,Human))
isolated_HSA_19_CHO_2 <- dplyr::filter(HSA_19_CHO_2, grepl("chr2",Sloth))
isolated_HSA_19_CHO_2 <- data.frame(isolated_HSA_19_CHO_2)
colnames(isolated_HSA_19_CHO_2) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_19_b_27000000_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=27000000& isolated_HSA_19_CHO_2$human_start <=28500000,]
CHO_19_b_42000000_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=42000000& isolated_HSA_19_CHO_2$human_start <=43500000,]

# human chr 16
HSA_16_CHO_18 <- dplyr::filter(HSA_CHO_coords, grepl(16,Human))
isolated_HSA_16_CHO_18 <- dplyr::filter(HSA_16_CHO_18, grepl("chr18",Sloth))
isolated_HSA_16_CHO_18 <- data.frame(isolated_HSA_16_CHO_18)
colnames(isolated_HSA_16_CHO_18) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_16_b_46500000_window <- isolated_HSA_16_CHO_18[isolated_HSA_16_CHO_18$human_end >=46500000& isolated_HSA_16_CHO_18$human_start <=48000000,]
CHO_16_b_67500000_window <- isolated_HSA_16_CHO_18[isolated_HSA_16_CHO_18$human_end >=67500000& isolated_HSA_16_CHO_18$human_start <=69000000,]

# identifying recombination rate category in sloth
c_12028882_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 12028882, end =12718361))
c_1620257_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 1620257, end =3375001))
c_21607706_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 21607706, end =23069486))

subsetByOverlaps(CHO_2_18_granges,c_12028882_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_1620257_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_21607706_AEK18_CHO)

# gathering coordinates for high regions between human and cat

# human chr 19
HSA_19_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl(19,Human))
isolated_HSA_19_FCA_E2 <- dplyr::filter(HSA_19_FCA_E2, grepl("chrE2",Cat))
isolated_HSA_19_FCA_E2 <- data.frame(isolated_HSA_19_FCA_E2)
colnames(isolated_HSA_19_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK18_19_33000000_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=33000000& isolated_HSA_19_FCA_E2$human_start <=34500000,]
AEK18_19_48000000_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=48000000& isolated_HSA_19_FCA_E2$human_start <=49500000,]
AEK18_19_51000000_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=51000000& isolated_HSA_19_FCA_E2$human_start <=52500000,]
AEK18_19_55084510_window <- isolated_HSA_19_FCA_E2[isolated_HSA_19_FCA_E2$human_end >=55084510& isolated_HSA_19_FCA_E2$human_start <=57000000,]

# human chr 16
HSA_16_FCA_E2 <- dplyr::filter(HSA_FCA_coords, grepl(16,Human))
isolated_HSA_16_FCA_E2 <- dplyr::filter(HSA_16_FCA_E2, grepl("chrE2",Cat))
isolated_HSA_16_FCA_E2 <- data.frame(isolated_HSA_16_FCA_E2)
colnames(isolated_HSA_16_FCA_E2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK18_16_55500000_window <- isolated_HSA_16_FCA_E2[isolated_HSA_16_FCA_E2$human_end >=55500000& isolated_HSA_16_FCA_E2$human_start <=57000000,]
AEK18_16_82500000_window <- isolated_HSA_16_FCA_E2[isolated_HSA_16_FCA_E2$human_end >=82500000& isolated_HSA_16_FCA_E2$human_start <=84000000,]
AEK18_16_84000000_window <- isolated_HSA_16_FCA_E2[isolated_HSA_16_FCA_E2$human_end >=84000000& isolated_HSA_16_FCA_E2$human_start <=85500000,]

# identifying recombination rate category in cat
c_18787485_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 18787485, end =19914571))
c_8352724_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 8352724, end =9402876))
c_6331773_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 6331773, end =7257810))
c_3003304_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 3003304, end =3347751))
c_32905781_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 32905781, end =33977927))
c_55788685_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 55788685, end =57097417))
c_57126565_AEK18_FCA <- GRanges(seqnames = 'FCA_chrE2', ranges = IRanges(start = 57126565, end =58190554))

subsetByOverlaps(FCA_E2_granges,c_18787485_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_8352724_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_6331773_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_3003304_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_32905781_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_55788685_AEK18_FCA)
subsetByOverlaps(FCA_E2_granges,c_57126565_AEK18_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 19
HSA_19_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(19,Human))
isolated_HSA_19_OAF_1 <- dplyr::filter(HSA_19_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_19_OAF_1 <- data.frame(isolated_HSA_19_OAF_1)
colnames(isolated_HSA_19_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_19_b_33000000_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=33000000& isolated_HSA_19_OAF_1$human_start <=34500000,]
OAF_19_b_48000000_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=48000000& isolated_HSA_19_OAF_1$human_start <=49500000,]
OAF_19_b_51000000_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=51000000& isolated_HSA_19_OAF_1$human_start <=52500000,]
OAF_19_b_55084510_window <- isolated_HSA_19_OAF_1[isolated_HSA_19_OAF_1$human_end >=55084510& isolated_HSA_19_OAF_1$human_start <=57000000,]

# human chr 16
HSA_16_OAF_1 <- dplyr::filter(HSA_OAF_coords, grepl(16,Human))
isolated_HSA_16_OAF_1 <- dplyr::filter(HSA_16_OAF_1, grepl("chr1",Aardvark))
isolated_HSA_16_OAF_1 <- data.frame(isolated_HSA_16_OAF_1)
colnames(isolated_HSA_16_OAF_1) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_16_b_55500000_window <- isolated_HSA_16_OAF_1[isolated_HSA_16_OAF_1$human_end >=55500000& isolated_HSA_16_OAF_1$human_start <=57000000,]
OAF_16_b_82500000_window <- isolated_HSA_16_OAF_1[isolated_HSA_16_OAF_1$human_end >=82500000& isolated_HSA_16_OAF_1$human_start <=84000000,]
OAF_16_b_84000000_window <- isolated_HSA_16_OAF_1[isolated_HSA_16_OAF_1$human_end >=84000000& isolated_HSA_16_OAF_1$human_start <=85500000,]

# identifying recombination rate category in aardvark
c_20734469_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 20734469, end =23051381))
c_5597398_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 5597398, end =6761372))
c_3465647_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 3465647, end =4694341))
c_1776563_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 1776563, end =2278579))
c_40024674_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 40024674, end =41281186))
c_60701236_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 60701236, end =62212811))
c_62256360_AEK18_OAF <- GRanges(seqnames = 'OAF_chr1', ranges = IRanges(start = 62256360, end =63394458))

subsetByOverlaps(OAF_1_granges,c_20734469_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_5597398_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_3465647_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_1776563_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_40024674_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_60701236_AEK18_OAF)
subsetByOverlaps(OAF_1_granges,c_62256360_AEK18_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 19
HSA_19_CHO_2 <- dplyr::filter(HSA_CHO_coords, grepl(19,Human))
isolated_HSA_19_CHO_2 <- dplyr::filter(HSA_19_CHO_2, grepl("chr2",Sloth))
isolated_HSA_19_CHO_2 <- data.frame(isolated_HSA_19_CHO_2)
colnames(isolated_HSA_19_CHO_2) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_19_b_33000000_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=33000000& isolated_HSA_19_CHO_2$human_start <=34500000,]
CHO_19_b_48000000_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=48000000& isolated_HSA_19_CHO_2$human_start <=49500000,]
CHO_19_b_51000000_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=51000000& isolated_HSA_19_CHO_2$human_start <=52500000,]
CHO_19_b_55084510_window <- isolated_HSA_19_CHO_2[isolated_HSA_19_CHO_2$human_end >=55084510& isolated_HSA_19_CHO_2$human_start <=57000000,]

# human chr 16
HSA_16_CHO_18 <- dplyr::filter(HSA_CHO_coords, grepl(16,Human))
isolated_HSA_16_CHO_18 <- dplyr::filter(HSA_16_CHO_18, grepl("chr18",Sloth))
isolated_HSA_16_CHO_18 <- data.frame(isolated_HSA_16_CHO_18)
colnames(isolated_HSA_16_CHO_18) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_16_b_55500000_window <- isolated_HSA_16_CHO_18[isolated_HSA_16_CHO_18$human_end >=55500000& isolated_HSA_16_CHO_18$human_start <=57000000,]
CHO_16_b_82500000_window <- isolated_HSA_16_CHO_18[isolated_HSA_16_CHO_18$human_end >=82500000& isolated_HSA_16_CHO_18$human_start <=84000000,]
CHO_16_b_84000000_window <- isolated_HSA_16_CHO_18[isolated_HSA_16_CHO_18$human_end >=84000000& isolated_HSA_16_CHO_18$human_start <=85500000,]

# identifying recombination rate category in sloth
c_19378457_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 19378457, end =20599831))
c_6913011_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 6913011, end =7840693))
c_4458273_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 4458273, end =6066226))
c_2579043_AEK18_CHO <- GRanges(seqnames = 'CHO_chr2', ranges = IRanges(start = 2579043, end =3851051))
c_10237968_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 10237968, end =11488540))
c_36047259_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 36047259, end =37394653))
c_37429581_AEK18_CHO <- GRanges(seqnames = 'CHO_chr18', ranges = IRanges(start = 37429581, end =38648530))

subsetByOverlaps(CHO_2_18_granges,c_19378457_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_6913011_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_4458273_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_2579043_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_10237968_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_36047259_AEK18_CHO)
subsetByOverlaps(CHO_2_18_granges,c_37429581_AEK18_CHO)

###### Ancestral Chromosome 19 (human 20) ##############################################

# narrowing down to collinear chromosomes
FCA_A3_granges <- toGRanges(FCA_chrA3_ordered,start=FCA_chrA3_ordered$start,end=FCA_chrA3_ordered$end)

OAF_2_granges <- toGRanges(OAF_chr2_ordered,start=OAF_chr2_ordered$start,end=OAF_chr2_ordered$end)

CHO_22_granges <- toGRanges(CHO_chr22_ordered,start=CHO_chr22_ordered$start,end=CHO_chr22_ordered$end)

# gathering coordinates for low regions between human and cat
HSA_20_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl(20,Human))
isolated_HSA_20_FCA_A3 <- dplyr::filter(HSA_20_FCA_A3, grepl("chrA3",Cat))
isolated_HSA_20_FCA_A3 <- data.frame(isolated_HSA_20_FCA_A3)
colnames(isolated_HSA_20_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK20_13500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=13500000& isolated_HSA_20_FCA_A3$human_start <=15000000,]
AEK20_21000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=21000000& isolated_HSA_20_FCA_A3$human_start <=22500000,]
AEK20_24000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=24000000& isolated_HSA_20_FCA_A3$human_start <=25500000,]
AEK20_30000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=30000000& isolated_HSA_20_FCA_A3$human_start <=31500000,]
AEK20_31500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=31500000& isolated_HSA_20_FCA_A3$human_start <=33000000,]
AEK20_33000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=33000000& isolated_HSA_20_FCA_A3$human_start <=34500000,]
AEK20_34500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=34500000& isolated_HSA_20_FCA_A3$human_start <=36000000,]

# identifying recombination rate category in cat
c_38993923_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 38993923, end =40464268))
c_45934583_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 45934583, end =47299039))
c_48537426_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 48537426, end =49237313))
c_27173192_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 27173192, end =27343046))
c_25977665_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 25977665, end =27160758))
c_24600950_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 24600950, end =25928947))
c_23339048_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 23339048, end =24597516))

subsetByOverlaps(FCA_A3_granges,c_38993923_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_45934583_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_48537426_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_27173192_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_25977665_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_24600950_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_23339048_AEK19_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_20_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(20,Human))
isolated_HSA_20_OAF_2 <- dplyr::filter(HSA_20_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_20_OAF_2 <- data.frame(isolated_HSA_20_OAF_2)
colnames(isolated_HSA_20_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_13500000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=13500000& isolated_HSA_20_OAF_2$human_start <=15000000,]
OAF_b_21000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=21000000& isolated_HSA_20_OAF_2$human_start <=22500000,]
OAF_b_24000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=24000000& isolated_HSA_20_OAF_2$human_start <=25500000,]
OAF_b_30000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=30000000& isolated_HSA_20_OAF_2$human_start <=31500000,]
OAF_b_31500000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=31500000& isolated_HSA_20_OAF_2$human_start <=33000000,]
OAF_b_33000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=33000000& isolated_HSA_20_OAF_2$human_start <=34500000,]
OAF_b_34500000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=34500000& isolated_HSA_20_OAF_2$human_start <=36000000,]

# identifying recombination rate category in aardvark
c_45224619_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 45224619, end =48172203))
c_61026475_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 61026475, end =64830554))
c_25627760_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 25627760, end =26648145))
c_24205990_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 24205990, end =25179943))
c_22971652_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 22971652, end =24197621))

subsetByOverlaps(OAF_2_granges,c_45224619_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_61026475_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_25627760_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_24205990_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_22971652_AEK19_OAF)

# gathering coordinates for low regions between human and sloth
HSA_20_CHO_22 <- dplyr::filter(HSA_CHO_coords, grepl(20,Human))
isolated_HSA_20_CHO_22 <- dplyr::filter(HSA_20_CHO_22, grepl("chr22",Sloth))
isolated_HSA_20_CHO_22 <- data.frame(isolated_HSA_20_CHO_22)
colnames(isolated_HSA_20_CHO_22) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_13500000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=13500000& isolated_HSA_20_CHO_22$human_start <=15000000,]
CHO_b_21000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=21000000& isolated_HSA_20_CHO_22$human_start <=22500000,]
CHO_b_24000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=24000000& isolated_HSA_20_CHO_22$human_start <=25500000,]
CHO_b_30000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=30000000& isolated_HSA_20_CHO_22$human_start <=31500000,]
CHO_b_31500000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=31500000& isolated_HSA_20_CHO_22$human_start <=33000000,]
CHO_b_33000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=33000000& isolated_HSA_20_CHO_22$human_start <=34500000,]
CHO_b_34500000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=34500000& isolated_HSA_20_CHO_22$human_start <=36000000,]

# identifying recombination rate category in sloth
c_14230079_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 14230079, end =15862348))
c_7009072_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 7009072, end =8454717))
c_4153731_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 4153731, end =5544975))
c_27846794_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 27846794, end =27943655))
c_27963917_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 27963917, end =29052102))
c_29155066_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 29155066, end =30155536))
c_30159159_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 30159159, end =31793924))

subsetByOverlaps(CHO_22_granges,c_14230079_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_7009072_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_4153731_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_27846794_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_27963917_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_29155066_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_30159159_AEK19_CHO)

# gathering coordinates for high regions between human and cat
HSA_20_FCA_A3 <- dplyr::filter(HSA_FCA_coords, grepl(20,Human))
isolated_HSA_20_FCA_A3 <- dplyr::filter(HSA_20_FCA_A3, grepl("chrA3",Cat))
isolated_HSA_20_FCA_A3 <- data.frame(isolated_HSA_20_FCA_A3)
colnames(isolated_HSA_20_FCA_A3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK20_9000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=9000000& isolated_HSA_20_FCA_A3$human_start <=10500000,]
AEK20_46500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=46500000& isolated_HSA_20_FCA_A3$human_start <=48000000,]
AEK20_54000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=54000000& isolated_HSA_20_FCA_A3$human_start <=55500000,]
AEK20_55500000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=55500000& isolated_HSA_20_FCA_A3$human_start <=57000000,]
AEK20_57000000_window <- isolated_HSA_20_FCA_A3[isolated_HSA_20_FCA_A3$human_end >=57000000& isolated_HSA_20_FCA_A3$human_start <=58500000,]

# identifying recombination rate category in cat
c_34912873_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 34912873, end =36307939))
c_13473084_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 13473084, end =14509025))
c_7216491_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 7216491, end =8453959))
c_6084353_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 6084353, end =7195143))
c_4822532_AEK19_FCA <- GRanges(seqnames = 'FCA_chrA3', ranges = IRanges(start = 4822532, end =6039884))

subsetByOverlaps(FCA_A3_granges,c_34912873_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_13473084_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_7216491_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_6084353_AEK19_FCA)
subsetByOverlaps(FCA_A3_granges,c_4822532_AEK19_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_20_OAF_2 <- dplyr::filter(HSA_OAF_coords, grepl(20,Human))
isolated_HSA_20_OAF_2 <- dplyr::filter(HSA_20_OAF_2, grepl("chr2",Aardvark))
isolated_HSA_20_OAF_2 <- data.frame(isolated_HSA_20_OAF_2)
colnames(isolated_HSA_20_OAF_2) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_9000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=9000000& isolated_HSA_20_OAF_2$human_start <=10500000,]
OAF_b_46500000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=46500000& isolated_HSA_20_OAF_2$human_start <=48000000,]
OAF_b_54000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=54000000& isolated_HSA_20_OAF_2$human_start <=55500000,]
OAF_b_55500000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=55500000& isolated_HSA_20_OAF_2$human_start <=57000000,]
OAF_b_57000000_window <- isolated_HSA_20_OAF_2[isolated_HSA_20_OAF_2$human_end >=57000000& isolated_HSA_20_OAF_2$human_start <=58500000,]

# identifying recombination rate category in aardvark
c_37028170_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 37028170, end =39379810))
c_12244449_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 12244449, end =13169875))
c_5772680_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 5772680, end =7362447))
c_4619664_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 4619664, end =5683584))
c_3284380_AEK19_OAF <- GRanges(seqnames = 'OAF_chr2', ranges = IRanges(start = 3284380, end =4562642))

subsetByOverlaps(OAF_2_granges,c_37028170_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_12244449_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_5772680_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_4619664_AEK19_OAF)
subsetByOverlaps(OAF_2_granges,c_3284380_AEK19_OAF)

# gathering coordinates for high regions between human and sloth
HSA_20_CHO_22 <- dplyr::filter(HSA_CHO_coords, grepl(20,Human))
isolated_HSA_20_CHO_22 <- dplyr::filter(HSA_20_CHO_22, grepl("chr22",Sloth))
isolated_HSA_20_CHO_22 <- data.frame(isolated_HSA_20_CHO_22)
colnames(isolated_HSA_20_CHO_22) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_9000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=9000000& isolated_HSA_20_CHO_22$human_start <=10500000,]
CHO_b_46500000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=46500000& isolated_HSA_20_CHO_22$human_start <=48000000,]
CHO_b_54000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=54000000& isolated_HSA_20_CHO_22$human_start <=55500000,]
CHO_b_55500000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=55500000& isolated_HSA_20_CHO_22$human_start <=57000000,]
CHO_b_57000000_window <- isolated_HSA_20_CHO_22[isolated_HSA_20_CHO_22$human_end >=57000000& isolated_HSA_20_CHO_22$human_start <=58500000,]

# identifying recombination rate category in sloth
c_18741660_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 18741660, end =20164281))
c_40714566_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 40714566, end =41705959))
c_46579420_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 46579420, end =47917178))
c_47924009_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 47924009, end =49211424))
c_49265226_AEK19_CHO <- GRanges(seqnames = 'CHO_chr22', ranges = IRanges(start = 49265226, end =50697326))

subsetByOverlaps(CHO_22_granges,c_18741660_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_40714566_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_46579420_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_47924009_AEK19_CHO)
subsetByOverlaps(CHO_22_granges,c_49265226_AEK19_CHO)

###### Ancestral Chromosome 20 (human 16/7) ##############################################

# narrowing down to collinear chromosomes
FCA_E3_granges <- toGRanges(FCA_chrE3_ordered,start=FCA_chrE3_ordered$start,end=FCA_chrE3_ordered$end)

OAF_6_granges <- toGRanges(OAF_chr6_ordered,start=OAF_chr6_ordered$start,end=OAF_chr6_ordered$end)

CHO_21_granges <- toGRanges(CHO_chr21_ordered,start=CHO_chr21_ordered$start,end=CHO_chr21_ordered$end)

# gathering coordinates for low regions between human and cat

# human chr 16
HSA_16_FCA_E3 <- dplyr::filter(HSA_FCA_coords, grepl(16,Human))
isolated_HSA_16_FCA_E3 <- dplyr::filter(HSA_16_FCA_E3, grepl("chrE3",Cat))
isolated_HSA_16_FCA_E3 <- data.frame(isolated_HSA_16_FCA_E3)
colnames(isolated_HSA_16_FCA_E3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK20_16_30000000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=30000000& isolated_HSA_16_FCA_E3$human_start <=31500000,]

# identifying recombination rate category in cat
c_16917505_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 16917505, end =18450903))

subsetByOverlaps(FCA_E3_granges,c_16917505_AEK20_FCA)

# gathering coordinates for low regions between human and sloth
HSA_16_CHO_21 <- dplyr::filter(HSA_CHO_coords, grepl(16,Human))
isolated_HSA_16_CHO_21 <- dplyr::filter(HSA_16_CHO_21, grepl("chr21",Sloth))
isolated_HSA_16_CHO_21 <- data.frame(isolated_HSA_16_CHO_21)
colnames(isolated_HSA_16_CHO_21) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_16_30000000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=30000000& isolated_HSA_16_CHO_21$human_start <=31500000,]

# identifying recombination rate category in sloth
c_47035571_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 47035571, end =47972533))

subsetByOverlaps(CHO_21_granges,c_47035571_AEK20_CHO)

# gathering coordinates for high regions between human and cat

# human chr 16
HSA_16_FCA_E3 <- dplyr::filter(HSA_FCA_coords, grepl(16,Human))
isolated_HSA_16_FCA_E3 <- dplyr::filter(HSA_16_FCA_E3, grepl("chrE3",Cat))
isolated_HSA_16_FCA_E3 <- data.frame(isolated_HSA_16_FCA_E3)
colnames(isolated_HSA_16_FCA_E3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK20_16_3000000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=3000000& isolated_HSA_16_FCA_E3$human_start <=4500000,]
AEK20_16_4500000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=4500000& isolated_HSA_16_FCA_E3$human_start <=6000000,]
AEK20_16_6000000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=6000000& isolated_HSA_16_FCA_E3$human_start <=7500000,]
AEK20_16_7500000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=7500000& isolated_HSA_16_FCA_E3$human_start <=9000000,]
AEK20_16_9000000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=9000000& isolated_HSA_16_FCA_E3$human_start <=10500000,]
AEK20_16_10500000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=10500000& isolated_HSA_16_FCA_E3$human_start <=12000000,]
AEK20_16_22500000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=22500000& isolated_HSA_16_FCA_E3$human_start <=24000000,]
AEK20_16_24000000_window <- isolated_HSA_16_FCA_E3[isolated_HSA_16_FCA_E3$human_end >=24000000& isolated_HSA_16_FCA_E3$human_start <=25500000,]

# human chr 7
HSA_7_FCA_E3 <- dplyr::filter(HSA_FCA_coords, grepl(7,Human))
isolated_HSA_7_FCA_E3 <- dplyr::filter(HSA_7_FCA_E3, grepl("chrE3",Cat))
isolated_HSA_7_FCA_E3 <- data.frame(isolated_HSA_7_FCA_E3)
colnames(isolated_HSA_7_FCA_E3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK20_7_70500000_window <- isolated_HSA_7_FCA_E3[isolated_HSA_7_FCA_E3$human_end >=70500000& isolated_HSA_7_FCA_E3$human_start <=72000000,]

# identifying recombination rate category in cat
c_37624288_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 37624288, end =38709361))
c_36249567_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 36249567, end =37334594))
c_34962956_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 34962956, end =36240282))
c_33750052_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 33750052, end =34959002))
c_32502900_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 32502900, end =33693848))
c_31373322_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 31373322, end =32476980))
c_22324465_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 22324465, end =23350799))
c_21146414_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 21146414, end =22273728))
c_13661781_AEK20_FCA <- GRanges(seqnames = 'FCA_chrE3', ranges = IRanges(start = 13661781, end =14731122))

subsetByOverlaps(FCA_E3_granges,c_37624288_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_36249567_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_34962956_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_33750052_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_32502900_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_31373322_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_22324465_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_21146414_AEK20_FCA)
subsetByOverlaps(FCA_E3_granges,c_13661781_AEK20_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 16
HSA_16_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(16,Human))
isolated_HSA_16_OAF_6 <- dplyr::filter(HSA_16_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_16_OAF_6 <- data.frame(isolated_HSA_16_OAF_6)
colnames(isolated_HSA_16_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_16_3000000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=3000000& isolated_HSA_16_OAF_6$human_start <=4500000,]
OAF_16_4500000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=4500000& isolated_HSA_16_OAF_6$human_start <=6000000,]
OAF_16_6000000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=6000000& isolated_HSA_16_OAF_6$human_start <=7500000,]
OAF_16_7500000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=7500000& isolated_HSA_16_OAF_6$human_start <=9000000,]
OAF_16_9000000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=9000000& isolated_HSA_16_OAF_6$human_start <=10500000,]
OAF_16_10500000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=10500000& isolated_HSA_16_OAF_6$human_start <=12000000,]
OAF_16_22500000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=22500000& isolated_HSA_16_OAF_6$human_start <=24000000,]
OAF_16_24000000_window <- isolated_HSA_16_OAF_6[isolated_HSA_16_OAF_6$human_end >=24000000& isolated_HSA_16_OAF_6$human_start <=25500000,]

# human chr 7
HSA_7_OAF_6 <- dplyr::filter(HSA_OAF_coords, grepl(7,Human))
isolated_HSA_7_OAF_6 <- dplyr::filter(HSA_7_OAF_6, grepl("chr6",Aardvark))
isolated_HSA_7_OAF_6 <- data.frame(isolated_HSA_7_OAF_6)
colnames(isolated_HSA_7_OAF_6) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_7_70500000_window <- isolated_HSA_7_OAF_6[isolated_HSA_7_OAF_6$human_end >=70500000& isolated_HSA_7_OAF_6$human_start <=72000000,]

# identifying recombination rate category in aardvark
c_293462397_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 293462397, end =294361861))
c_292131369_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 292131369, end =293345161))
c_290510406_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 290510406, end =292112773))
c_289262082_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 289262082, end =290488329))
c_287979916_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 287979916, end =289005307))
c_287385735_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 287385735, end =287862663))
c_281673303_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 281673303, end =283016064))
c_269942507_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 269942507, end =270196780))
c_283331046_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 283331046, end =284160008))
c_262011234_AEK20_OAF <- GRanges(seqnames = 'OAF_chr6', ranges = IRanges(start = 262011234, end =264565174))

subsetByOverlaps(OAF_6_granges,c_293462397_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_292131369_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_290510406_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_289262082_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_287979916_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_287385735_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_281673303_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_269942507_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_283331046_AEK20_OAF)
subsetByOverlaps(OAF_6_granges,c_262011234_AEK20_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 16
HSA_16_CHO_21 <- dplyr::filter(HSA_CHO_coords, grepl(16,Human))
isolated_HSA_16_CHO_21 <- dplyr::filter(HSA_16_CHO_21, grepl("chr21",Sloth))
isolated_HSA_16_CHO_21 <- data.frame(isolated_HSA_16_CHO_21)
colnames(isolated_HSA_16_CHO_21) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_16_3000000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=3000000& isolated_HSA_16_CHO_21$human_start <=4500000,]
CHO_16_4500000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=4500000& isolated_HSA_16_CHO_21$human_start <=6000000,]
CHO_16_6000000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=6000000& isolated_HSA_16_CHO_21$human_start <=7500000,]
CHO_16_7500000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=7500000& isolated_HSA_16_CHO_21$human_start <=9000000,]
CHO_16_9000000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=9000000& isolated_HSA_16_CHO_21$human_start <=10500000,]
CHO_16_10500000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=10500000& isolated_HSA_16_CHO_21$human_start <=12000000,]
CHO_16_22500000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=22500000& isolated_HSA_16_CHO_21$human_start <=24000000,]
CHO_16_24000000_window <- isolated_HSA_16_CHO_21[isolated_HSA_16_CHO_21$human_end >=24000000& isolated_HSA_16_CHO_21$human_start <=25500000,]

# human chr 7
HSA_7_CHO_21 <- dplyr::filter(HSA_CHO_coords, grepl(7,Human))
isolated_HSA_7_CHO_21 <- dplyr::filter(HSA_7_CHO_21, grepl("chr21",Sloth))
isolated_HSA_7_CHO_21 <- data.frame(isolated_HSA_7_CHO_21)
colnames(isolated_HSA_7_CHO_21) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_7_70500000_window <- isolated_HSA_7_CHO_21[isolated_HSA_7_CHO_21$human_end >=70500000& isolated_HSA_7_CHO_21$human_start <=72000000,]

# identifying recombination rate category in sloth
c_26108139_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 26108139, end =27153367))
c_27470907_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 27470907, end =28656687))
c_28664707_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 28664707, end =29941254))
c_29951079_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 29951079, end =31154740))
c_31252856_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 31252856, end =32597988))
c_32691067_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 32691067, end =33815687))
c_1540681_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 1540681, end =2955199))
c_795764_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 795764, end =1506227))
c_43921693_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 43921693, end =44231730))
c_10172120_AEK20_CHO <- GRanges(seqnames = 'CHO_chr21', ranges = IRanges(start = 10172120, end =11078907))

subsetByOverlaps(CHO_21_granges,c_26108139_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_27470907_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_28664707_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_29951079_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_31252856_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_32691067_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_1540681_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_795764_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_43921693_AEK20_CHO)
subsetByOverlaps(CHO_21_granges,c_10172120_AEK20_CHO)

###### Ancestral Chromosome 21 (human 12/22) ##############################################

# narrowing down to collinear chromosomes
FCA_D3_granges <- toGRanges(FCA_chrD3_ordered,start=FCA_chrD3_ordered$start,end=FCA_chrD3_ordered$end)

OAF_9_granges <- toGRanges(OAF_chr9_ordered,start=OAF_chr9_ordered$start,end=OAF_chr9_ordered$end)

CHO_23_granges <- toGRanges(CHO_chr23_ordered,start=CHO_chr23_ordered$start,end=CHO_chr23_ordered$end)

# gathering coordinates for low regions between human and cat

# human chr 12
HSA_12_FCA_D3 <- dplyr::filter(HSA_FCA_coords, grepl(12,Human))
isolated_HSA_12_FCA_D3 <- dplyr::filter(HSA_12_FCA_D3, grepl("chrD3",Cat))
isolated_HSA_12_FCA_D3 <- data.frame(isolated_HSA_12_FCA_D3)
colnames(isolated_HSA_12_FCA_D3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK21_111000000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=111000000& isolated_HSA_12_FCA_D3$human_start <=112500000,]

# identifying recombination rate category in cat
c_8939496_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 8939496, end =10213157))

subsetByOverlaps(FCA_D3_granges,c_8939496_AEK21_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_12_OAF_9 <- dplyr::filter(HSA_OAF_coords, grepl(12,Human))
isolated_HSA_12_OAF_9 <- dplyr::filter(HSA_12_OAF_9, grepl("chr9",Aardvark))
isolated_HSA_12_OAF_9 <- data.frame(isolated_HSA_12_OAF_9)
colnames(isolated_HSA_12_OAF_9) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_111000000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=111000000& isolated_HSA_12_OAF_9$human_start <=112500000,]

# identifying recombination rate category in aardvark
c_6228966_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 6228966, end =7454237))

subsetByOverlaps(OAF_9_granges,c_6228966_AEK21_OAF)

# gathering coordinates for low regions between human and sloth
HSA_12_CHO_23 <- dplyr::filter(HSA_CHO_coords, grepl(12,Human))
isolated_HSA_12_CHO_23 <- dplyr::filter(HSA_12_CHO_23, grepl("chr23",Sloth))
isolated_HSA_12_CHO_23 <- data.frame(isolated_HSA_12_CHO_23)
colnames(isolated_HSA_12_CHO_23) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_111000000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=111000000& isolated_HSA_12_CHO_23$human_start <=112500000,]

# identifying recombination rate category in sloth
c_9780717_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 9780717, end =11106221))

subsetByOverlaps(CHO_23_granges,c_9780717_AEK21_CHO)

# gathering coordinates for high regions between human and cat

# human chr 12
HSA_12_FCA_D3 <- dplyr::filter(HSA_FCA_coords, grepl(12,Human))
isolated_HSA_12_FCA_D3 <- dplyr::filter(HSA_12_FCA_D3, grepl("chrD3",Cat))
isolated_HSA_12_FCA_D3 <- data.frame(isolated_HSA_12_FCA_D3)
colnames(isolated_HSA_12_FCA_D3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK22_12_112500000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=112500000& isolated_HSA_12_FCA_D3$human_start <=114000000,]
AEK22_12_117000000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=117000000& isolated_HSA_12_FCA_D3$human_start <=118500000,]
AEK22_12_124500000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=124500000& isolated_HSA_12_FCA_D3$human_start <=126000000,]
AEK22_12_126000000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=126000000& isolated_HSA_12_FCA_D3$human_start <=127500000,]
AEK22_12_127500000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=127500000& isolated_HSA_12_FCA_D3$human_start <=129000000,]
AEK22_12_129000000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=129000000& isolated_HSA_12_FCA_D3$human_start <=130500000,]
AEK22_12_130500000_window <- isolated_HSA_12_FCA_D3[isolated_HSA_12_FCA_D3$human_end >=130500000& isolated_HSA_12_FCA_D3$human_start <=132000000,]

# human chr 22
HSA_22_FCA_D3 <- dplyr::filter(HSA_FCA_coords, grepl(22,Human))
isolated_HSA_22_FCA_D3 <- dplyr::filter(HSA_22_FCA_D3, grepl("chrD3",Cat))
isolated_HSA_22_FCA_D3 <- data.frame(isolated_HSA_22_FCA_D3)
colnames(isolated_HSA_22_FCA_D3) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK22_22_25500000_window <- isolated_HSA_22_FCA_D3[isolated_HSA_22_FCA_D3$human_end >=25500000& isolated_HSA_22_FCA_D3$human_start <=27000000,]
AEK22_22_27000000_window <- isolated_HSA_22_FCA_D3[isolated_HSA_22_FCA_D3$human_end >=27000000& isolated_HSA_22_FCA_D3$human_start <=28500000,]
AEK22_22_28500000_window <- isolated_HSA_22_FCA_D3[isolated_HSA_22_FCA_D3$human_end >=28500000& isolated_HSA_22_FCA_D3$human_start <=30000000,]
AEK22_22_30000000_window <- isolated_HSA_22_FCA_D3[isolated_HSA_22_FCA_D3$human_end >=30000000& isolated_HSA_22_FCA_D3$human_start <=31500000,]
AEK22_22_31500000_window <- isolated_HSA_22_FCA_D3[isolated_HSA_22_FCA_D3$human_end >=31500000& isolated_HSA_22_FCA_D3$human_start <=31957588,]

# identifying recombination rate category in cat
c_10222782_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 10222782, end =11334862))
c_13814450_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 13814450, end =15061607))
c_4657900_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 4657900, end =5614441))
c_4057004_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 4057004, end =4584496))
c_3127782_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 3127782, end =3875563))
c_2075566_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 2075566, end =2990502))
c_1110640_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 1110640, end =1949880))
c_25477321_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 25477321, end =26673688))
c_24125775_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 24125775, end =25469273))
c_22864116_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 22864116, end =24106591))
c_21583527_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 21583527, end =22849036))
c_21178329_AEK21_FCA <- GRanges(seqnames = 'FCA_chrD3', ranges = IRanges(start = 21178329, end =21553724))

subsetByOverlaps(FCA_D3_granges,c_10222782_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_13814450_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_4657900_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_4057004_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_3127782_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_2075566_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_1110640_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_25477321_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_24125775_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_22864116_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_21583527_AEK21_FCA)
subsetByOverlaps(FCA_D3_granges,c_21178329_AEK21_FCA)

# gathering coordinates for high regions between human and aardvark

# human chr 12
HSA_12_OAF_9 <- dplyr::filter(HSA_OAF_coords, grepl(12,Human))
isolated_HSA_12_OAF_9 <- dplyr::filter(HSA_12_OAF_9, grepl("chr9",Aardvark))
isolated_HSA_12_OAF_9 <- data.frame(isolated_HSA_12_OAF_9)
colnames(isolated_HSA_12_OAF_9) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_12_112500000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=112500000& isolated_HSA_12_OAF_9$human_start <=114000000,]
OAF_12_117000000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=117000000& isolated_HSA_12_OAF_9$human_start <=118500000,]
OAF_12_124500000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=124500000& isolated_HSA_12_OAF_9$human_start <=126000000,]
OAF_12_126000000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=126000000& isolated_HSA_12_OAF_9$human_start <=127500000,]
OAF_12_127500000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=127500000& isolated_HSA_12_OAF_9$human_start <=129000000,]
OAF_12_129000000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=129000000& isolated_HSA_12_OAF_9$human_start <=130500000,]
OAF_12_130500000_window <- isolated_HSA_12_OAF_9[isolated_HSA_12_OAF_9$human_end >=130500000& isolated_HSA_12_OAF_9$human_start <=132000000,]

# human chr 22
HSA_22_OAF_9 <- dplyr::filter(HSA_OAF_coords, grepl(22,Human))
isolated_HSA_22_OAF_9 <- dplyr::filter(HSA_22_OAF_9, grepl("chr9",Aardvark))
isolated_HSA_22_OAF_9 <- data.frame(isolated_HSA_22_OAF_9)
colnames(isolated_HSA_22_OAF_9) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_22_25500000_window <- isolated_HSA_22_OAF_9[isolated_HSA_22_OAF_9$human_end >=25500000& isolated_HSA_22_OAF_9$human_start <=27000000,]
OAF_22_27000000_window <- isolated_HSA_22_OAF_9[isolated_HSA_22_OAF_9$human_end >=27000000& isolated_HSA_22_OAF_9$human_start <=28500000,]
OAF_22_28500000_window <- isolated_HSA_22_OAF_9[isolated_HSA_22_OAF_9$human_end >=28500000& isolated_HSA_22_OAF_9$human_start <=30000000,]
OAF_22_30000000_window <- isolated_HSA_22_OAF_9[isolated_HSA_22_OAF_9$human_end >=30000000& isolated_HSA_22_OAF_9$human_start <=31500000,]
OAF_22_31500000_window <- isolated_HSA_22_OAF_9[isolated_HSA_22_OAF_9$human_end >=31500000& isolated_HSA_22_OAF_9$human_start <=31957588,]

# identifying recombination rate category in aardvark
c_5544130_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 5544130, end =6208567))
c_1767400_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 1767400, end =3089439))
c_10419961_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 10419961, end =11401730))
c_11891683_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 11891683, end =11891952))
c_12201251_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 12201251, end =12759365))
c_13074393_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 13074393, end =13617308))
c_13829975_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 13829975, end =14409712))
c_23322119_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 23322119, end =23995155))
c_21375754_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 21375754, end =23309413))
c_20195526_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 20195526, end =21329974))
c_19068210_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 19068210, end =20104632))
c_18657377_AEK21_OAF <- GRanges(seqnames = 'OAF_chr9', ranges = IRanges(start = 18657377, end =19007071))

subsetByOverlaps(OAF_9_granges,c_5544130_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_1767400_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_10419961_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_11891683_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_12201251_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_13074393_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_13829975_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_23322119_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_21375754_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_20195526_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_19068210_AEK21_OAF)
subsetByOverlaps(OAF_9_granges,c_18657377_AEK21_OAF)

# gathering coordinates for high regions between human and sloth

# human chr 12
HSA_12_CHO_23 <- dplyr::filter(HSA_CHO_coords, grepl(12,Human))
isolated_HSA_12_CHO_23 <- dplyr::filter(HSA_12_CHO_23, grepl("chr23",Sloth))
isolated_HSA_12_CHO_23 <- data.frame(isolated_HSA_12_CHO_23)
colnames(isolated_HSA_12_CHO_23) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_12_112500000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=112500000& isolated_HSA_12_CHO_23$human_start <=114000000,]
CHO_12_117000000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=117000000& isolated_HSA_12_CHO_23$human_start <=118500000,]
CHO_12_124500000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=124500000& isolated_HSA_12_CHO_23$human_start <=126000000,]
CHO_12_126000000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=126000000& isolated_HSA_12_CHO_23$human_start <=127500000,]
CHO_12_127500000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=127500000& isolated_HSA_12_CHO_23$human_start <=129000000,]
CHO_12_129000000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=129000000& isolated_HSA_12_CHO_23$human_start <=130500000,]
CHO_12_130500000_window <- isolated_HSA_12_CHO_23[isolated_HSA_12_CHO_23$human_end >=130500000& isolated_HSA_12_CHO_23$human_start <=132000000,]

# human chr 22
HSA_22_CHO_23 <- dplyr::filter(HSA_CHO_coords, grepl(22,Human))
isolated_HSA_22_CHO_23 <- dplyr::filter(HSA_22_CHO_23, grepl("chr23",Sloth))
isolated_HSA_22_CHO_23 <- data.frame(isolated_HSA_22_CHO_23)
colnames(isolated_HSA_22_CHO_23) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_22_25500000_window <- isolated_HSA_22_CHO_23[isolated_HSA_22_CHO_23$human_end >=25500000& isolated_HSA_22_CHO_23$human_start <=27000000,]
CHO_22_27000000_window <- isolated_HSA_22_CHO_23[isolated_HSA_22_CHO_23$human_end >=27000000& isolated_HSA_22_CHO_23$human_start <=28500000,]
CHO_22_28500000_window <- isolated_HSA_22_CHO_23[isolated_HSA_22_CHO_23$human_end >=28500000& isolated_HSA_22_CHO_23$human_start <=30000000,]
CHO_22_30000000_window <- isolated_HSA_22_CHO_23[isolated_HSA_22_CHO_23$human_end >=30000000& isolated_HSA_22_CHO_23$human_start <=31500000,]
CHO_22_31500000_window <- isolated_HSA_22_CHO_23[isolated_HSA_22_CHO_23$human_end >=31500000& isolated_HSA_22_CHO_23$human_start <=31957588,]

# identifying recombination rate category in sloth
c_11119540_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 11119540, end =12394066))
c_14761744_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 14761744, end =15717932))
c_4307018_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 4307018, end =6335330))
c_3301282_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 3301282, end =4138676))
c_2182721_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 2182721, end =3237877))
c_1216824_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 1216824, end =1855761))
c_21856175_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 21856175, end =23480821))
c_23503727_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 23503727, end =24756618))
c_24764279_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 24764279, end =26190433))
c_26255902_AEK21_CHO <- GRanges(seqnames = 'CHO_chr23', ranges = IRanges(start = 26255902, end =26740964))

subsetByOverlaps(CHO_23_granges,c_11119540_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_14761744_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_4307018_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_3301282_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_2182721_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_1216824_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_21856175_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_23503727_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_24764279_AEK21_CHO)
subsetByOverlaps(CHO_23_granges,c_26255902_AEK21_CHO)

###### Ancestral Chromosome 22 (human 19p) ##############################################

# narrowing down to collinear chromosomes
FCA_A2_granges <- toGRanges(FCA_chrA2_ordered,start=FCA_chrA2_ordered$start,end=FCA_chrA2_ordered$end)

OAF_3_granges <- toGRanges(OAF_chr3_ordered,start=OAF_chr3_ordered$start,end=OAF_chr3_ordered$end)

CHO_24_granges <- toGRanges(CHO_chr24_ordered,start=CHO_chr24_ordered$start,end=CHO_chr24_ordered$end)

# gathering coordinates for high regions between human and cat
HSA_19_FCA_A2 <- dplyr::filter(HSA_FCA_coords, grepl(19,Human))
isolated_HSA_19_FCA_A2 <- dplyr::filter(HSA_19_FCA_A2, grepl("chrA2",Cat))
isolated_HSA_19_FCA_A2 <- data.frame(isolated_HSA_19_FCA_A2)
colnames(isolated_HSA_19_FCA_A2) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEK22_3000000_window <- isolated_HSA_19_FCA_A2[isolated_HSA_19_FCA_A2$human_end >=3000000& isolated_HSA_19_FCA_A2$human_start <=4500000,]
AEK22_10500000_window <- isolated_HSA_19_FCA_A2[isolated_HSA_19_FCA_A2$human_end >=10500000& isolated_HSA_19_FCA_A2$human_start <=12000000,]

# identifying recombination rate category in cat
c_2327330_AEK22_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 2327330, end =3345031))
c_7912178_AEK22_FCA <- GRanges(seqnames = 'FCA_chrA2', ranges = IRanges(start = 7912178, end =8702001))

subsetByOverlaps(FCA_A2_granges,c_2327330_AEK22_FCA)
subsetByOverlaps(FCA_A2_granges,c_7912178_AEK22_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_19_OAF_3 <- dplyr::filter(HSA_OAF_coords, grepl(19,Human))
isolated_HSA_19_OAF_3 <- dplyr::filter(HSA_19_OAF_3, grepl("chr3",Aardvark))
isolated_HSA_19_OAF_3 <- data.frame(isolated_HSA_19_OAF_3)
colnames(isolated_HSA_19_OAF_3) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_3000000_window <- isolated_HSA_19_OAF_3[isolated_HSA_19_OAF_3$human_end >=3000000& isolated_HSA_19_OAF_3$human_start <=4500000,]
OAF_b_10500000_window <- isolated_HSA_19_OAF_3[isolated_HSA_19_OAF_3$human_end >=10500000& isolated_HSA_19_OAF_3$human_start <=12000000,]

# identifying recombination rate category in aardvark
c_536742743_AEK22_OAF <- GRanges(seqnames = 'OAF_chr3', ranges = IRanges(start = 536742743, end =537323012))

subsetByOverlaps(OAF_3_granges,c_536742743_AEK22_OAF)

# gathering coordinates for high regions between human and sloth
HSA_19_CHO_24 <- dplyr::filter(HSA_CHO_coords, grepl(19,Human))
isolated_HSA_19_CHO_24 <- dplyr::filter(HSA_19_CHO_24, grepl("chr24",Sloth))
isolated_HSA_19_CHO_24 <- data.frame(isolated_HSA_19_CHO_24)
colnames(isolated_HSA_19_CHO_24) <- c("human_start","human_end","sloth_start","sloth_end","length_1","length_2","percent_identity","human_chr","sloth_chr")

CHO_b_3000000_window <- isolated_HSA_19_CHO_24[isolated_HSA_19_CHO_24$human_end >=3000000& isolated_HSA_19_CHO_24$human_start <=4500000,]
CHO_b_10500000_window <- isolated_HSA_19_CHO_24[isolated_HSA_19_CHO_24$human_end >=10500000& isolated_HSA_19_CHO_24$human_start <=12000000,]

# identifying recombination rate category in sloth
c_12678375_AEK22_CHO <- GRanges(seqnames = 'CHO_chr24', ranges = IRanges(start = 12678375, end =13436195))
c_20738185_AEK22_CHO <- GRanges(seqnames = 'CHO_chr24', ranges = IRanges(start = 20738185, end =21576906))

###### Ancestral Chromosome 23 (human X) ##############################################

# narrowing down to collinear chromosomes
FCA_X_granges <- toGRanges(FCA_chrX_ordered,start=FCA_chrX_ordered$start,end=FCA_chrX_ordered$end)

OAF_X_granges <- toGRanges(OAF_chrX_ordered,start=OAF_chrX_ordered$start,end=OAF_chrX_ordered$end)

CHO_X_granges <- toGRanges(CHO_chrX_ordered,start=CHO_chrX_ordered$start,end=CHO_chrX_ordered$end)


# gathering coordinates for low regions between human and cat
HSA_X_FCA_X <- dplyr::filter(HSA_FCA_coords, grepl("X",Human))
isolated_HSA_X_FCA_X <- dplyr::filter(HSA_X_FCA_X, grepl("chrX",Cat))
isolated_HSA_X_FCA_X <- data.frame(isolated_HSA_X_FCA_X)
colnames(isolated_HSA_X_FCA_X) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEKX_48000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=48000000& isolated_HSA_X_FCA_X$human_start <=49500000,]
AEKX_51000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=51000000& isolated_HSA_X_FCA_X$human_start <=52500000,]
AEKX_54000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=54000000& isolated_HSA_X_FCA_X$human_start <=55500000,]
AEKX_55500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=55500000& isolated_HSA_X_FCA_X$human_start <=57000000,]
AEKX_66000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=66000000& isolated_HSA_X_FCA_X$human_start <=67500000,]
AEKX_73500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=73500000& isolated_HSA_X_FCA_X$human_start <=75000000,]
AEKX_75000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=75000000& isolated_HSA_X_FCA_X$human_start <=76500000,]
AEKX_76500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=76500000& isolated_HSA_X_FCA_X$human_start <=78000000,]
AEKX_108000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=108000000& isolated_HSA_X_FCA_X$human_start <=109500000,]
AEKX_126000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=126000000& isolated_HSA_X_FCA_X$human_start <=127500000,]
AEKX_127500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=127500000& isolated_HSA_X_FCA_X$human_start <=129000000,]
AEKX_130500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=130500000& isolated_HSA_X_FCA_X$human_start <=132000000,]

# identifying recombination rate category in cat
c_42147299_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 42147299, end =42936071))
c_44436226_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 44436226, end =45340686))
c_46795164_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 46795164, end =48263936))
c_48385976_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 48385976, end =49201417))
c_53315491_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 53315491, end =54273221))
c_59865224_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 59865224, end =60950811))
c_61025631_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 61025631, end =61852528))
c_62292419_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 62292419, end =63281850))
c_87799512_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 87799512, end =89032111))
c_103035562_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 103035562, end =104347114))
c_104471835_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 104471835, end =105904124))
c_107232304_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 107232304, end =108403037))

subsetByOverlaps(FCA_X_granges,c_42147299_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_44436226_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_46795164_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_48385976_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_53315491_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_59865224_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_61025631_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_62292419_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_87799512_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_103035562_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_104471835_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_107232304_AEKX_FCA)

# gathering coordinates for low regions between human and aardvark
HSA_X_OAF_X <- dplyr::filter(HSA_OAF_coords, grepl("X",Human))
isolated_HSA_X_OAF_X <- dplyr::filter(HSA_X_OAF_X, grepl("chrX",Aardvark))
isolated_HSA_X_OAF_X <- data.frame(isolated_HSA_X_OAF_X)
colnames(isolated_HSA_X_OAF_X) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

## NOTE: initial X chromosome of aardvark was flipped which is reflected in the original recombination map. Therefore, the following code and coordinates below reflects the initial OAF's X 
# End of script shows code to denote the coordinates of the syntenic regions in the inverted aardvark's X chromosome 

OAF_b_48000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=48000000& isolated_HSA_X_OAF_X$human_start <=49500000,]
OAF_b_51000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=51000000& isolated_HSA_X_OAF_X$human_start <=52500000,]
OAF_b_54000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=54000000& isolated_HSA_X_OAF_X$human_start <=55500000,]
OAF_b_55500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=55500000& isolated_HSA_X_OAF_X$human_start <=57000000,]
OAF_b_66000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=66000000& isolated_HSA_X_OAF_X$human_start <=67500000,]
OAF_b_73500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=73500000& isolated_HSA_X_OAF_X$human_start <=75000000,]
OAF_b_75000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=75000000& isolated_HSA_X_OAF_X$human_start <=76500000,]
OAF_b_76500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=76500000& isolated_HSA_X_OAF_X$human_start <=78000000,]
OAF_b_108000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=108000000& isolated_HSA_X_OAF_X$human_start <=109500000,]
OAF_b_126000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=126000000& isolated_HSA_X_OAF_X$human_start <=127500000,]
OAF_b_127500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=127500000& isolated_HSA_X_OAF_X$human_start <=129000000,]
OAF_b_130500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=130500000& isolated_HSA_X_OAF_X$human_start <=132000000,]

# identifying recombination rate category in aardvark
c_98643027_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 98643027, end =99539194))
c_96007357_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 96007357, end =96664556))
c_92744182_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 92744182, end =94260144))
c_92108858_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 92108858, end =92118924))
c_87907780_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 87907780, end =88321081))
c_77549575_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 77549575, end =78194539))
c_76645169_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 76645169, end =77265152))
c_75185087_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 75185087, end =76264459))
c_38293164_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 38293164, end =39744418))
c_22410845_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 22410845, end =23257530))
c_21052597_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 21052597, end =22330354))
c_17961402_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 17961402, end =19486962))

subsetByOverlaps(OAF_X_granges,c_98643027_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_96007357_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_92744182_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_92108858_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_87907780_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_77549575_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_76645169_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_75185087_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_38293164_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_22410845_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_21052597_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_17961402_AEKX_OAF)

# gathering coordinates for high regions between human and cat
HSA_X_FCA_X <- dplyr::filter(HSA_FCA_coords, grepl("X",Human))
isolated_HSA_X_FCA_X <- dplyr::filter(HSA_X_FCA_X, grepl("chrX",Cat))
isolated_HSA_X_FCA_X <- data.frame(isolated_HSA_X_FCA_X)
colnames(isolated_HSA_X_FCA_X) <- c("human_start","human_end","cat_start","cat_end","length_1","length_2","percent_identity","human_chr","cat_chr")

AEKX_10500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=10500000& isolated_HSA_X_FCA_X$human_start <=12000000,]
AEKX_12000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=12000000& isolated_HSA_X_FCA_X$human_start <=13500000,]
AEKX_13500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=13500000& isolated_HSA_X_FCA_X$human_start <=15000000,]
AEKX_115500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=115500000& isolated_HSA_X_FCA_X$human_start <=117000000,]
AEKX_139500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=139500000& isolated_HSA_X_FCA_X$human_start <=141000000,]
AEKX_141000000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=141000000& isolated_HSA_X_FCA_X$human_start <=142500000,]
AEKX_145500000_window <- isolated_HSA_X_FCA_X[isolated_HSA_X_FCA_X$human_end >=145500000& isolated_HSA_X_FCA_X$human_start <=147000000,]

# identifying recombination rate category in cat
c_7565523_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 7565523, end =8887764))
c_8911798_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 8911798, end =10271733))
c_10379448_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 10379448, end =11647227))
c_94273281_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 94273281, end =95607733))
c_114342834_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 114342834, end =115613615))
c_115620748_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 115620748, end =116578981))
c_118966539_AEKX_FCA <- GRanges(seqnames = 'FCA_chrX', ranges = IRanges(start = 118966539, end =119947925))

subsetByOverlaps(FCA_X_granges,c_7565523_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_8911798_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_10379448_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_94273281_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_114342834_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_115620748_AEKX_FCA)
subsetByOverlaps(FCA_X_granges,c_118966539_AEKX_FCA)

# gathering coordinates for high regions between human and aardvark
HSA_X_OAF_X <- dplyr::filter(HSA_OAF_coords, grepl("X",Human))
isolated_HSA_X_OAF_X <- dplyr::filter(HSA_X_OAF_X, grepl("chrX",Aardvark))
isolated_HSA_X_OAF_X <- data.frame(isolated_HSA_X_OAF_X)
colnames(isolated_HSA_X_OAF_X) <- c("human_start","human_end","aardvark_start","aardvark_end","length_1","length_2","percent_identity","human_chr","aardvark_chr")

OAF_b_10500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=10500000& isolated_HSA_X_OAF_X$human_start <=12000000,]
OAF_b_12000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=12000000& isolated_HSA_X_OAF_X$human_start <=13500000,]
OAF_b_13500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=13500000& isolated_HSA_X_OAF_X$human_start <=15000000,]
OAF_b_115500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=115500000& isolated_HSA_X_OAF_X$human_start <=117000000,]
OAF_b_139500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=139500000& isolated_HSA_X_OAF_X$human_start <=141000000,]
OAF_b_141000000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=141000000& isolated_HSA_X_OAF_X$human_start <=142500000,]
OAF_b_145500000_window <- isolated_HSA_X_OAF_X[isolated_HSA_X_OAF_X$human_end >=145500000& isolated_HSA_X_OAF_X$human_start <=147000000,]

c_141291921_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 141291921, end =142958752))
c_139692343_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 139692343, end =141215221))
c_138210995_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 138210995, end =139640998))
c_30942121_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 30942121, end =31873670))
c_10201586_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 10201586, end =11287917))
c_9309598_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 9309598, end =10192227))
c_5478634_AEKX_OAF <- GRanges(seqnames = 'OAF_chrX', ranges = IRanges(start = 5478634, end =6419861))

subsetByOverlaps(OAF_X_granges,c_141291921_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_139692343_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_138210995_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_30942121_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_10201586_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_9309598_AEKX_OAF)
subsetByOverlaps(OAF_X_granges,c_5478634_AEKX_OAF)

#######################################################################################

#### Script to decipher the coordinates of the collinear regions in the inverted aardvark X chromosome

# aardvark self
self_X_OAF_coords <- read_tsv("self_X_OAF_output.coords")
self_X_OAF_coords <- self_X_OAF_coords %>% separate("[TAGS]",c("right_X","wrong_X"))
colnames(self_X_OAF_coords) <- c("OAF_invert_start","OAF_invert_end","OAF_noninvert_start","OAF_noninvert_end","length_1","length_2","percent_identity","right_X","wrong_X")

# aardvark with human
HSA_X_OAF_coords <- read_tsv("HSA_X_OAF_output.coords")
HSA_X_OAF_coords <- HSA_X_OAF_coords %>% separate("[TAGS]",c("OAF_X","HSA_X"))
colnames(HSA_X_OAF_coords) <- c("OAF_invert_start","OAF_invert_end","Human_start","Human_end","length_1","length_2","percent_identity","OAF_X","HSA_X")

# investigating coordinates of from human low recomb windows

# 48 Mb window
HSA_48_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=98643027& self_X_OAF_coords$OAF_noninvert_start <=99539194,]
HSA_48_Mb <- HSA_48_Mb[HSA_48_Mb$length_1 >=8000,]
HSA_48_Mb <- HSA_48_Mb[HSA_48_Mb$percent_identity ==100,]

# 51 Mb window
HSA_51_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=96007357& self_X_OAF_coords$OAF_noninvert_start <=96664556,]
HSA_51_Mb <- HSA_51_Mb[HSA_51_Mb$length_1 >=8000,]
HSA_51_Mb <- HSA_51_Mb[HSA_51_Mb$percent_identity ==100,]

# 54 Mb window
HSA_54_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=92744182& self_X_OAF_coords$OAF_noninvert_start <=94260144,]
HSA_54_Mb <- HSA_54_Mb[HSA_54_Mb$length_1 >=8000,]
HSA_54_Mb <- HSA_54_Mb[HSA_54_Mb$percent_identity ==100,]

# 55.5 Mb window
HSA_55.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=92108858& self_X_OAF_coords$OAF_noninvert_start <=92118924,]

# 66 Mb window
HSA_66_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=87907780& self_X_OAF_coords$OAF_noninvert_start <=88321081,]
HSA_66_Mb <- HSA_66_Mb[HSA_66_Mb$length_1 >=8000,]
HSA_66_Mb <- HSA_66_Mb[HSA_66_Mb$percent_identity ==100,]

# 73.5 Mb window
HSA_73.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=77549575& self_X_OAF_coords$OAF_noninvert_start <=78194539,]
HSA_73.5_Mb <- HSA_73.5_Mb[HSA_73.5_Mb$length_1 >=8000,]
HSA_73.5_Mb <- HSA_73.5_Mb[HSA_73.5_Mb$percent_identity ==100,]

# 75 Mb window
HSA_75_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=76645169& self_X_OAF_coords$OAF_noninvert_start <=77265152,]
HSA_75_Mb <- HSA_75_Mb[HSA_75_Mb$length_1 >=8000,]
HSA_75_Mb <- HSA_75_Mb[HSA_75_Mb$percent_identity ==100,]

# 76.5 Mb window
HSA_76.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=75185087& self_X_OAF_coords$OAF_noninvert_start <=76264459,]
HSA_76.5_Mb <- HSA_76.5_Mb[HSA_76.5_Mb$length_1 >=8000,]
HSA_76.5_Mb <- HSA_76.5_Mb[HSA_76.5_Mb$percent_identity ==100,]

# 108 Mb window
HSA_108_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=38293164& self_X_OAF_coords$OAF_noninvert_start <=39744418,]
HSA_108_Mb <- HSA_108_Mb[HSA_108_Mb$length_1 >=8000,]
HSA_108_Mb <- HSA_108_Mb[HSA_108_Mb$percent_identity ==100,]

# 126 Mb window
HSA_126_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=22410845& self_X_OAF_coords$OAF_noninvert_start <=23257530,]
HSA_126_Mb <- HSA_126_Mb[HSA_126_Mb$length_1 >=8000,]
HSA_126_Mb <- HSA_126_Mb[HSA_126_Mb$percent_identity ==100,]

# 127.5 Mb window
HSA_127.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=21052597& self_X_OAF_coords$OAF_noninvert_start <=22330354,]
HSA_127.5_Mb <- HSA_127.5_Mb[HSA_127.5_Mb$length_1 >=8000,]
HSA_127.5_Mb <- HSA_127.5_Mb[HSA_127.5_Mb$percent_identity ==100,]

# 130.5 Mb window
HSA_130.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=17961402& self_X_OAF_coords$OAF_noninvert_start <=19486962,]
HSA_130.5_Mb <- HSA_130.5_Mb[HSA_130.5_Mb$length_1 >=8000,]
HSA_130.5_Mb <- HSA_130.5_Mb[HSA_130.5_Mb$percent_identity ==100,]

# investigating coordinates of from human high recomb windows

# 10.5 Mb window
HSA_10.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=141291921& self_X_OAF_coords$OAF_noninvert_start <=142958752,]
HSA_10.5_Mb <- HSA_10.5_Mb[HSA_10.5_Mb$length_1 >=8000,]
HSA_10.5_Mb <- HSA_10.5_Mb[HSA_10.5_Mb$percent_identity ==100,]

# 12 Mb window
HSA_12_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=139692343& self_X_OAF_coords$OAF_noninvert_start <=141215221,]
HSA_12_Mb <- HSA_12_Mb[HSA_12_Mb$length_1 >=8000,]
HSA_12_Mb <- HSA_12_Mb[HSA_12_Mb$percent_identity ==100,]

# 13.5 Mb window
HSA_13.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=138210995& self_X_OAF_coords$OAF_noninvert_start <=139640998,]
HSA_13.5_Mb <- HSA_13.5_Mb[HSA_13.5_Mb$length_1 >=8000,]
HSA_13.5_Mb <- HSA_13.5_Mb[HSA_13.5_Mb$percent_identity ==100,]

# 115.5 Mb window
HSA_115.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=30942121& self_X_OAF_coords$OAF_noninvert_start <=31873670,]
HSA_115.5_Mb <- HSA_115.5_Mb[HSA_115.5_Mb$length_1 >=8000,]
HSA_115.5_Mb <- HSA_115.5_Mb[HSA_115.5_Mb$percent_identity ==100,]

# 139.5 Mb window
HSA_139.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=10201586& self_X_OAF_coords$OAF_noninvert_start <=11287917,]
HSA_139.5_Mb <- HSA_139.5_Mb[HSA_139.5_Mb$length_1 >=8000,]
HSA_139.5_Mb <- HSA_139.5_Mb[HSA_139.5_Mb$percent_identity ==100,]

# 141 Mb window
HSA_141_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=9309598& self_X_OAF_coords$OAF_noninvert_start <=10192227,]
HSA_141_Mb <- HSA_141_Mb[HSA_141_Mb$length_1 >=8000,]
HSA_141_Mb <- HSA_141_Mb[HSA_141_Mb$percent_identity ==100,]

# 145.5 Mb window
HSA_145.5_Mb <- self_X_OAF_coords[self_X_OAF_coords$OAF_noninvert_end >=5478634& self_X_OAF_coords$OAF_noninvert_start <=6419861,]
HSA_145.5_Mb <- HSA_145.5_Mb[HSA_145.5_Mb$length_1 >=8000,]
HSA_145.5_Mb <- HSA_145.5_Mb[HSA_145.5_Mb$percent_identity ==100,]
