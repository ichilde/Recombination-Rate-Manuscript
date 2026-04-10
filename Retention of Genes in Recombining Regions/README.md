# Calculating Retention of Genes in Recombining Regions of Other Divergent Mammals

This directory contains all of the files necessary for the R scripts that calculate the number of genes that remain in ALR and AHR in other divergent mammals.

File Sources:

* Averaged Recombination Maps:

    * Aardvark (OAF) and Hoffmann's two-toed sloth (CHO) were generated in this study.
    * Human (HSA) was taken from Halldorsson et al. (2019) Characterizing mutagenic effects of recombination through a sequence-level genetic map.
    * Domestic cat (FCA), Nine-banded armadillo (DNO), Asian Elephant (EMA), cow (BTA), dog (CLU), mouse (MMU), pig (SSC), white rhino (CSI), and blue whale (BMU) was taken from Foley et al. (2026) An ancient recombination desert is a speciation supergene in placental mammals.
    * Greater mouse-eared bat (MYO) was taken from Foley et al. (2024) Karyotypic stasis and swarming influenced the evolution of viral tolerance in a species-rich bat radiation.

* Assemblies where gene annotation (gff) files were used to evaluate LOCs and to be used in gene/recombination rate databases:

    * Human: GRCh38.p14 (GCF_000001405.40)
    * Domestic cat: F.catus_Fca126_mat1.0 (GCF_018350175.1)
    * Aardvark: Gene annotations were lifted from another aardvark assembly (OryAfe1.0; GCF_000298275.1)
    * Hoffmann's two-toed sloth: Gene annotations were lifted from its close relative, Linnaeus's two-toed sloth (mChoDid1.pri; GCF_015220235.1)
    * Blue whale: mBalMus1.pri.v3 (GCF_009873245.2)
    * Cow: ARS-UCD2.0 (GCF_002263795.3)
    * Nine-banded armadillo: Gene annotations were lifted from haplotype 2 of the same sample (mDasNov1.hap2; GCF_030445035.1)
    * Greater mouse-eared bat: mMyoMyo1.p (GCF_014108235.1)
    * Pig: Sscrofa11.1 (GCF_000003025.6)
    * Asian Elephant: mEleMax1 (GCF_024166365.1)
    * Dog: Dog10K_Boxer_Tasha (GCF_000002285.5)
    * Mouse: GRCm39 (GCF_000001635.27)
    * White rhino: Gene annotations were lifted from another white rhino assembly (CerSimSim1.0; GCF_000283155.1)