#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("DESeq2")

library(dplyr)
library(tidyverse)
library("DESeq2")

print("Running collect a tissue script")

args <- commandArgs(trailingOnly = TRUE)

# Ensure there are exactly two arguments
if(length(args) != 4) {
  stop("Please provide exactly four arguments.")
}

# Assign the arguments to variables
tissueprefix <- args[1]
tpmorreads <- args[2]
indir=args[3]
outdir=args[4]

#tissueprefix<- "Whole_Blood"
#tpmorreads <- "tpm"
print("R thinks the varriables are:")
print(tpmorreads)
print(tissueprefix)
print(indir)
print(outdir)
#metadata
#SampleAttributes_metadatafilename = "GTEx_Analysis_v10_Annotations_SampleAttributesDD.xlsx"
SampleAttributes_datafilename = paste(indir,"GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", sep="")
#SubjectPhenotypes_metadatafilename = "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDD.xlsx"
SubjectPhenotypes_datafilename = paste(indir,"GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", sep="")
metatdataPhenotypes <- read.csv(SubjectPhenotypes_datafilename, sep="\t") # more in the protected data
metatdataAttributes <- read.csv(SampleAttributes_datafilename, sep="\t")


# expand metatdata 
metatdataAttributes$tpmcolnames <- gsub("-", ".", metatdataAttributes$SAMPID)


metatdataAttributes <- metatdataAttributes %>%
  mutate(
    consortium_donor = sub("^(.*?)-(.*?)-.*", "\\1-\\2", SAMPID)
  )

metatdataAttributes <- metatdataAttributes %>%
  mutate(
    aliquot_id = sub("^.*?-SM-(.*)$", "\\1", SAMPID)  # Capture everything after 'SM-'
  )

metatdataAttributes <- metatdataAttributes %>%
  mutate(
    tissue_replicate = ifelse(grepl("-SM-", SAMPID),
                              sub("^.*?-(.*?)-SM-.*$", "\\1", SAMPID),
                              NA)
  )

metatdataAttributes <- metatdataAttributes %>%
  mutate(consortium_donor_tissue = str_remove(SAMPID, "-SM-.*"))

metatdataAttributes <- metatdataAttributes %>%
  mutate(tissue = str_remove(consortium_donor_tissue, paste(consortium_donor,"*")))

metatdataAttributes$tissue <- gsub("-", "", metatdataAttributes$tissue)

filtered_metatdataAttributes <- metatdataAttributes %>%
  filter(str_detect(SAMPID, "GTEX"))

colnames_donor <- filtered_metatdataAttributes %>% select(tpmcolnames, consortium_donor)

unique(filtered_metatdataAttributes$ANALYTE_TYPE)

filtered_metatdataAttributes <- filtered_metatdataAttributes %>% filter(ANALYTE_TYPE=="RNA:Total RNA")
dim(filtered_metatdataAttributes)
filtered_metatdataAttributes <- filtered_metatdataAttributes %>% filter(SMAFRZE=="RNASEQ")
dim(filtered_metatdataAttributes)



tissuetoruntable <- "/Shares/down/public/omics_databases/GTEX_hg38_RNA/metadata/tissuesdf_mingreaterthan9samples.csv"
tissuedf <- read.csv(tissuetoruntable)

thistissuedf <- tissuedf %>% filter(prefixfilename==tissueprefix)
atissue = thistissuedf$tissues

if (tpmorreads=="reads"){
  countsfile <- paste(indir, "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_reads.gct.gz", sep="")
} else {
  countsfile <- paste(indir, "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz", sep="")
}

readsdf = read.csv(gzfile(countsfile), sep="\t", skip = 2)

non_GTEX_columns <- grep("^GTEX", names(readsdf), value = TRUE, invert = TRUE)




#filter to a single tissues samples
#atissue = "Whole Blood"
atissue_filtered_metatdataAttributes <- filtered_metatdataAttributes %>% filter(SMTSD==atissue)
genenamesdf <- readsdf %>% select(Name, Description)
readsdf_tissue <- readsdf %>% select(atissue_filtered_metatdataAttributes$tpmcolnames)
rownames(readsdf_tissue) <- readsdf$Name
dim(readsdf_tissue)

#if raw counts normalize via deseq

if (tpmorreads=="reads"){
  minimeta <- atissue_filtered_metatdataAttributes %>% select(SAMPID, tpmcolnames, consortium_donor)
  minimeta$SUBJID <- minimeta$consortium_donor
  minipheno <- metatdataPhenotypes %>% select(SUBJID,SEX,AGE,DTHHRDY)
  coldata <- merge(minimeta,minipheno, on="SUBJID", how="inner")
  coldata$SEX <- as.factor(coldata$SEX)
  coldata$AGE <- as.factor(coldata$AGE)
  coldata$DTHHRDY <- as.factor(coldata$DTHHRDY)
  #put count data in same order as minimeta
  cts <- readsdf_tissue %>% select(coldata$tpmcolnames)
  dds <- DESeqDataSetFromMatrix(countData = cts,
                                colData = coldata,
                                design= ~ AGE)
  dds <- estimateSizeFactors(dds)
  rawcounts <- as.data.frame(counts(dds, normalize=FALSE))
  normcounts <- as.data.frame(counts(dds, normalize=TRUE))
}else {normcounts <- readsdf_tissue}

row_stats <- t(apply(normcounts, 1, function(x) {
  # Calculate the min, max, 10th and 90th percentiles, 25th, 50th, and 75th percentiles,
  # count of 0s, and the standard deviation
  c(
    min = min(x),
    max = max(x),
    mean = mean(x),
    median = median(x),
    `10th_percentile` = quantile(x, probs = 0.1),
    `90th_percentile` = quantile(x, probs = 0.9),
    `25th_percentile` = quantile(x, probs = 0.25),
    `50th_percentile` = quantile(x, probs = 0.50),
    `75th_percentile` = quantile(x, probs = 0.75),
    count_zeros = sum(x == 0),
    std_dev = sd(x)  # Add standard deviation
  )
}))

row_stats <- as.data.frame(row_stats)
row_stats$percent_sample_0 <- row_stats$count_zeros/ncol(normcounts)

outfilename <- paste(outdir,tissueprefix , "_", tpmorreads, "_summary.csv", sep="")

write.csv(row_stats, file=outfilename)

outfilename <- paste(outdir,tissueprefix , "_", tpmorreads, "_countstable.csv", sep="")

write.csv(normcounts, file=outfilename)

if (tpmorreads=="reads"){
    outfilename <- paste(outdir,tissueprefix , "_rawcounts","_countstable.csv", sep="")
    write.csv(rawcounts, file=outfilename)}



#create a data frame that has
#per gene
#min, max, q10, q25,  q50, q75, median, n_0

#I thought about marking each person as low mediam or high for the gene but
#what doI do with the 0
#then when I compare low medium and high across tissues there will not be the same number because each tissue has a different number of people
#so really I need to create the low medium and high once I start comparing tissues
#and do it only on the set of people that exist in both tissues
#this is a per tissue dataset


