library(tidyverse)
library(ggplot2)
library(ComplexHeatmap)
library(dplyr)
library(matrixStats)
library(ggrepel)  # for better label placement
library(readr)
library(stringr)
#install.packages("bayestestR")   # only once
library(bayestestR)
library(purrr)
library(scales)


#-----------------------------------------
# Step 0: Set variables
#-----------------------------------------

howmanystd=2
numberofbootstraps=100


#-----------------------------------------
# Step 1: Read in files
#-----------------------------------------

cfg <- read.csv("/Users/allenma/AREA_publication_scripts/figure_scripts/file_locations.csv",
                header = FALSE,
                stringsAsFactors = FALSE)
colnames(cfg) <- c("var", "path")  # first = variable name, second = file path


for (i in seq_len(nrow(cfg))) {
  nm  <- cfg$var[i]
  pth <- cfg$path[i]
  
  # skip rows with no name
  if (is.na(nm) || nm == "") next
  
  # allow missing path entries (e.g., Kalisto_tpm_df) to become NA
  assign(nm, if (is.na(pth) || pth == "") NA_character_ else pth, envir = .GlobalEnv)
}


#step 2 read in the comorbidity file, simplewhich, whichT21 and genes file

outdir="/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/normcountzcoreD21/"
simplewhichdf <- read.csv(simplewhich, row.names = 1)
comorbiddf = read.csv(HTP_Hakonarson_Disease_MONDO_df, row.names = 1) #n=996
whichT21df <- read.csv(whichT21_participant) #n=996
gtf <- read_tsv(gtf_first_400,
                comment = "#",
                col_names = c("seqname","source","feature","start","end",
                              "score","strand","frame","attributes"),
                col_types = "ccccicccc"
)

gtf <- gtf %>%
  mutate(
    gene_id   = str_match(attributes, "gene_id \"([^\"]+)\"")[, 2],
    gene_name = str_match(attributes, "gene_name \"([^\"]+)\"")[, 2],
    gene_type = str_match(attributes, "gene_type \"([^\"]+)\"")[, 2]
  ) %>% filter(gene_type=="protein_coding")



switch_names <- gtf %>% select(gene_id, gene_name) %>% unique()

chroms <- unique(gtf$seqname)[1:25]

gtf_chr21 <- gtf %>% filter(seqname=="chr21")
gtf_main_chroms <- gtf %>% filter(seqname %in% chroms)

length(unique(gtf$gene_id))
length(unique(gtf_main_chroms$gene_id))

#step 3 read in the normalized counts

normcountsdf <- read.csv(
  HTP_normcounts_patientid,
  row.names = 1,        # use first column as rownames
) #rows are people columns are genenames, need to flip
rownames(normcountsdf) <- normcountsdf$Participant
normcountsdf <- normcountsdf %>% select(-Participant)



#-----------------------------------------
# Step 2: clean up the data
#-----------------------------------------


#normcountsdf <- normcountsdf[ , colMeans(normcountsdf) > min_mean_expression ]


m  <- as.matrix(normcountsdf)
ncdf <- t(m)
rownames(ncdf) == colnames(normcountsdf)
colnames(ncdf) == rownames(normcountsdf)

ncdf <- as.data.frame(ncdf)

#filter so dataframes have only people with RNA
rownames(comorbiddf)<- comorbiddf$Participant
comorbiddf <- comorbiddf %>% select(-Participant) %>% filter(rownames(comorbiddf) %in% colnames(ncdf))
comorbiddf[] <- lapply(comorbiddf, as.logical)
comorbiddf[] <- as.data.frame(lapply(comorbiddf, as.integer))
DisomicParticipantsdf <- simplewhichdf %>% filter(genotype=="D21")
DisomicParticipantsdf_withRNA <- DisomicParticipantsdf %>% filter(Participant %in% colnames(ncdf))
CompleteT21Participantsdf <- simplewhichdf %>% filter(genotype=="T21")
CompleteT21Participantsdf_withRNA <- CompleteT21Participantsdf %>% filter(Participant %in% colnames(ncdf))
OtherParticipantsdf <- simplewhichdf %>% filter(genotype!="D21") %>% filter(genotype!="T21")
OtherParticipantsdf_withRNA <- OtherParticipantsdf %>% filter(Participant %in% colnames(ncdf))


#split to D21, complete T21, and other
ncdf_D21 <- ncdf %>% select(DisomicParticipantsdf_withRNA$Participant)
ncdf_T21 <- ncdf %>% select(CompleteT21Participantsdf_withRNA$Participant)
ncdf_other <- ncdf %>% select(OtherParticipantsdf_withRNA$Participant)

#create the simulated data
ncdf_T21sim_not21 <- ncdf_D21 %>%
  filter(!rownames(ncdf_D21) %in% gtf_chr21$gene_id)
ncdf_T21sim_21 <- ncdf_D21 %>%
  filter(rownames(ncdf_D21) %in% gtf_chr21$gene_id)
ncdf_T21sim_21 <- ncdf_T21sim_21 * 1.5

ncdf_T21sim <- rbind(ncdf_T21sim_not21, ncdf_T21sim_21)
colnames(ncdf_T21sim)<-paste0("sim",colnames(ncdf_T21sim))



#-----------------------------------------
# step 3: expectations from disomic (mean/SD AND median/MAD)
#-----------------------------------------
D21mean   <- rowMeans(ncdf_D21)
D21st     <- rowSds(as.matrix(ncdf_D21))
D21median <- rowMedians(as.matrix(ncdf_D21))
D21mad    <- rowMads(as.matrix(ncdf_D21), constant = 1)

## row‑wise 10th and 90th percentiles
D21q10 <- rowQuantiles(as.matrix(ncdf_D21), probs = 0.10)
D21q90 <- rowQuantiles(as.matrix(ncdf_D21), probs = 0.90)

D21expectation <- data.frame(
  ENSEMBL   = rownames(ncdf_D21),
  D21mean   = D21mean,
  D21st     = D21st,
  D21median = D21median,
  D21mad    = D21mad,
  D21q10    = D21q10,
  D21q90    = D21q90
)

D21expectation$D21CV     <- D21expectation$D21st / D21expectation$D21mean
D21expectation$D21trimmedmaxfc <- D21expectation$D21q90/D21expectation$D21q10

#-----------------------------------------
# step 6: values from trisomic (mean/SD AND median/MAD)
#-----------------------------------------

T21mean   <- rowMeans(ncdf_T21)
T21st     <- rowSds(as.matrix(ncdf_T21))
T21median <- rowMedians(as.matrix(ncdf_T21))
T21mad    <- rowMads(as.matrix(ncdf_T21), constant = 1)

## row‑wise 10th and 90th percentiles
T21q10 <- rowQuantiles(as.matrix(ncdf_T21), probs = 0.10)
T21q90 <- rowQuantiles(as.matrix(ncdf_T21), probs = 0.90)

T21actual <- data.frame(
  ENSEMBL   = rownames(ncdf_T21),
  T21mean   = T21mean,
  T21st     = T21st,
  T21median = T21median,
  T21mad    = T21mad,
  T21q10    = T21q10,
  T21q90    = T21q90
)


T21actual$T21CV     <- T21actual$T21st / T21actual$T21mean
T21actual$T21trimmedmaxfc <- T21actual$T21q90/T21actual$T21q10


#-----------------------------------------
# step 7: combine values between D21, T21 for chromosome 21 genes
#-----------------------------------------


rowstats <- merge(D21expectation, T21actual, by="ENSEMBL")


#-----------------------------------------
# step 8: build combined count matrix
#-----------------------------------------
ncdf_all <- ncdf_D21  |> rownames_to_column("id") |>
  full_join(ncdf_T21    |> rownames_to_column("id"), by = "id") |>
  full_join(ncdf_T21sim |> rownames_to_column("id"), by = "id") |>
  full_join(ncdf_other  |> rownames_to_column("id"), by = "id") |>
  column_to_rownames("id")

#-----------------------------------------
# step 9: standard z-score (mean/SD) 
#-----------------------------------------
zscoreallfromdisomic <- ncdf_all
zscoreallfromdisomic$ENSEMBL <- rownames(zscoreallfromdisomic)

zscoreallfromdisomic <- merge(
  zscoreallfromdisomic,
  D21expectation[, c("ENSEMBL","D21mean","D21st","D21CV")],
  by = "ENSEMBL"
)

zscoreallfromdisomic <- zscoreallfromdisomic %>%
  mutate(across(
    -c(D21mean, D21st, D21CV, ENSEMBL),
    ~ (as.numeric(.) - D21mean) / D21st
  ))

rownames(zscoreallfromdisomic) <- zscoreallfromdisomic$ENSEMBL
zscoreallfromdisomic <- zscoreallfromdisomic %>%
  dplyr::select(-D21mean, -D21st, -D21CV, -ENSEMBL)

zscoreallfromdisomic <- as.data.frame(t(zscoreallfromdisomic))

#-----------------------------------------
# step 10: modified z-score (median/MAD)
# modified z = 0.6745 * (x - median) / MAD
#-----------------------------------------
modz_all <- ncdf_all
modz_all$ENSEMBL <- rownames(modz_all)

modz_all <- merge(
  modz_all,
  D21expectation[, c("ENSEMBL","D21median","D21mad")],
  by = "ENSEMBL"
)

modz_all <- modz_all %>%
  mutate(across(
    -c(D21median, D21mad, ENSEMBL),
    ~ {
      x  <- as.numeric(.)
      mz <- ifelse(D21mad == 0, NA_real_, 0.6745 * (x - D21median) / D21mad)
      mz
    }
  ))

rownames(modz_all) <- modz_all$ENSEMBL
modz_all <- modz_all %>%
  dplyr::select(-D21median, -D21mad, -ENSEMBL)

modifiedzscoreallfromdisomic <- as.data.frame(t(modz_all))

#-----------------------------------------
# step 11: write outputs of z scores 
#-----------------------------------------
write.csv(
  zscoreallfromdisomic,
  paste0(outdir, "zscorepergene_rowparticipants.csv")
)

write.csv(
  modifiedzscoreallfromdisomic,
  paste0(outdir, "modifiedzscore_medianmad_rowparticipants.csv")
)


#-----------------------------------------
# step 12: overlap coefficent between Disomics and Trisomic distributions for each gene
#-----------------------------------------
ncdf_D21_long <- ncdf_D21 %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "gene") %>%
  pivot_longer(
    cols      = -gene,
    names_to  = "patient",
    values_to = "value"
  )

ncdf_T21_long <- ncdf_T21 %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "gene") %>%
  pivot_longer(
    cols      = -gene,
    names_to  = "patient",
    values_to = "value"
  )

ncdf_D21_long$genotype = "D21"
ncdf_T21_long$genotype = "T21"

ncdf_long <- rbind(ncdf_D21_long, ncdf_T21_long)

safe_overlap <- function(x, y) {
  tryCatch(
    {
      ov <- overlap(x, y)
      as.numeric(ov)  # your str() showed overlap is a numeric of length 1
    },
    error = function(e) NA_real_
  )
}



overlap_by_gene <- ncdf_long %>%
  group_by(gene) %>%
  summarize(
    overlap = {
      vals_D21 <- value[genotype == "D21"]
      vals_T21 <- value[genotype == "T21"]
      
      if (length(vals_D21) > 1 && length(vals_T21) > 1) {
        safe_overlap(vals_D21, vals_T21)
      } else {
        NA_real_
      }
    },
    n_D21 = sum(genotype == "D21"),
    n_T21 = sum(genotype == "T21"),
    .groups = "drop"
  )



#-----------------------------------------
# step 13: percent people to high per gene
#-----------------------------------------


peoplegenestohighdf <- as.data.frame((zscoreallfromdisomic > howmanystd) * 1L)
peoplegenestolowdf <- as.data.frame((zscoreallfromdisomic < (-howmanystd))* 1L)


chroms <- unique(gtf$seqname)[1:25]

peopletohigh_all <- lapply(chroms, function(chrnumber) {
  gtf_thischr <- gtf %>% filter(seqname == chrnumber)
  gene_ids_thischr <- unique(gtf_thischr$gene_id)
  pgreterthan_thischr <- peoplegenestohighdf %>%
    select(any_of(gene_ids_thischr))
  pgreterthan_thischr_D21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_D21))
  pgreterthan_thischr_T21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21))
  pgreterthan_thischr_simT21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21sim))
  
  pgreterthan <- cbind(
    chrom = chrnumber,
    D21   = colSums(pgreterthan_thischr_D21)    / nrow(pgreterthan_thischr_D21),
    T21   = colSums(pgreterthan_thischr_T21)    / nrow(pgreterthan_thischr_T21),
    simT21= colSums(pgreterthan_thischr_simT21) / nrow(pgreterthan_thischr_simT21)
  ) %>% as.data.frame()
  rownames(pgreterthan) <- colnames(pgreterthan_thischr)
  pgreterthan
})

peopletohigh_all <- bind_rows(peopletohigh_all)

peopletohigh_long <- peopletohigh_all %>%
  tibble::rownames_to_column("gene_id") %>%
  pivot_longer(
    cols = c(D21, T21, simT21),
    names_to = "genotype",
    values_to = "percenttohigh"
  )

head(peopletohigh_long)


peopletohigh_long <- peopletohigh_long %>%
  mutate(percenttohigh = as.numeric(percenttohigh))
peopletohigh_long$chrom <- factor(peopletohigh_long$chrom, levels = chroms)



peopletolow_all <- lapply(chroms, function(chrnumber) {
  gtf_thischr <- gtf %>% filter(seqname == chrnumber)
  gene_ids_thischr <- unique(gtf_thischr$gene_id)
  pgreterthan_thischr <- peoplegenestolowdf %>%
    select(any_of(gene_ids_thischr))
  pgreterthan_thischr_D21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_D21))
  pgreterthan_thischr_T21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21))
  pgreterthan_thischr_simT21 <- pgreterthan_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21sim))
  
  pgreterthan <- cbind(
    chrom = chrnumber,
    D21   = colSums(pgreterthan_thischr_D21)    / nrow(pgreterthan_thischr_D21),
    T21   = colSums(pgreterthan_thischr_T21)    / nrow(pgreterthan_thischr_T21),
    simT21= colSums(pgreterthan_thischr_simT21) / nrow(pgreterthan_thischr_simT21)
  ) %>% as.data.frame()
  rownames(pgreterthan) <- colnames(pgreterthan_thischr)
  pgreterthan
})



peopletolow_all <- bind_rows(peopletolow_all)

peopletolow_long <- peopletolow_all %>%
  tibble::rownames_to_column("gene_id") %>%
  pivot_longer(
    cols = c(D21, T21, simT21),
    names_to = "genotype",
    values_to = "percenttolow"
  )


peopletolow_long <- peopletolow_long %>%
  mutate(percenttolow = as.numeric(percenttolow))
peopletolow_long$chrom <- factor(peopletolow_long$chrom, levels = chroms)

peopletohigh_all$gene_id <- rownames(peopletohigh_all)
peopletolow_all$gene_id <- rownames(peopletolow_all)

popshift <- peopletohigh_all %>%
  inner_join(
    peopletolow_all,
    by = c("gene_id", "chrom"),
    suffix = c("_percent_to_high", "_percent_to_low")
  )

popshift <- popshift %>%
  mutate(
    T21_percent_to_high = as.numeric(T21_percent_to_high),
    T21_percent_to_low  = as.numeric(T21_percent_to_low)
  )


#-----------------------------------------
# step 14: percent people to high per gene after subsample T21 to D21 number of people
#-----------------------------------------



make_peopletohighcounts_one_chr <- function(chrnumber,
                                            gtf,
                                            peoplegenestohighdf,
                                            ncdf_D21,
                                            ncdf_T21,
                                            ncdf_T21sim,
                                            numberofbootstraps) {
  # genes on this chromosome
  gtf_thischr <- gtf %>% dplyr::filter(seqname == chrnumber)
  gene_ids_thischr <- unique(gtf_thischr$gene_id)
  
  # 0/1 matrix of "too high" for just these genes
  peoplegenestohighdf_chr <- peoplegenestohighdf %>%
    dplyr::select(dplyr::any_of(gene_ids_thischr))
  
  # subset to participants of each genotype
  peoplegenestohighdf_D21 <- peoplegenestohighdf_chr %>%
    dplyr::filter(rownames(.) %in% colnames(ncdf_D21))
  peoplegenestohighdf_T21 <- peoplegenestohighdf_chr %>%
    dplyr::filter(rownames(.) %in% colnames(ncdf_T21))
  peoplegenestohighdf_simT21 <- peoplegenestohighdf_chr %>%
    dplyr::filter(rownames(.) %in% colnames(ncdf_T21sim))
  
  # if no rows for any group, skip this chromosome
  if (nrow(peoplegenestohighdf_D21) == 0L ||
      nrow(peoplegenestohighdf_T21) == 0L ||
      nrow(peoplegenestohighdf_simT21) == 0L) {
    return(NULL)
  }
  
  # baseline per‑gene percentages
  base_mat <- cbind(
    colSums(peoplegenestohighdf_D21)    / nrow(peoplegenestohighdf_D21),
    colSums(peoplegenestohighdf_T21)    / nrow(peoplegenestohighdf_T21),
    colSums(peoplegenestohighdf_simT21) / nrow(peoplegenestohighdf_simT21)
  )
  
  peopletohighcounts <- as.data.frame(base_mat)
  colnames(peopletohighcounts) <- c("D21", "T21", "simT21")
  rownames(peopletohighcounts) <- colnames(peoplegenestohighdf_chr)  # gene IDs
  
  # bootstrap T21 down to D21 sample size
  sample_sums_mat <- replicate(
    numberofbootstraps,
    {
      sampled <- peoplegenestohighdf_T21[
        sample(nrow(peoplegenestohighdf_T21),
               size = nrow(peoplegenestohighdf_D21),
               replace = FALSE),
        ,
        drop = FALSE
      ]
      colSums(sampled) / nrow(sampled)
    }
  )
  
  sample_sums_df <- as.data.frame(sample_sums_mat)
  colnames(sample_sums_df) <- paste0("T21_",
                                     nrow(peoplegenestohighdf_D21),
                                     "personsample",
                                     seq_len(ncol(sample_sums_df)))
  
  peopletohighcounts <- cbind(peopletohighcounts, sample_sums_df)
  
  # add identifiers
  peopletohighcounts$gene_id <- rownames(peopletohighcounts)
  peopletohighcounts$chrom   <- chrnumber
  
  peopletohighcounts
}



peopletohigh_list <- lapply(
  chroms,
  make_peopletohighcounts_one_chr,
  gtf              = gtf,
  peoplegenestohighdf = peoplegenestohighdf,
  ncdf_D21         = ncdf_D21,
  ncdf_T21         = ncdf_T21,
  ncdf_T21sim      = ncdf_T21sim,
  numberofbootstraps = numberofbootstraps
)

# drop NULLs from chromosomes with no data
#peopletohigh_list <- Filter(Negate(is.null), peopletohigh_list)

# combine into one data frame
percent_to_high_with_subsample_per_gene <- dplyr::bind_rows(peopletohigh_list)

percent_to_high_with_subsample_per_gene$gene_id <- rownames(percent_to_high_with_subsample_per_gene)

percent_to_high_with_subsample_per_gene_sampleinginfo <- percent_to_high_with_subsample_per_gene %>%
  rowwise() %>%
  mutate(
    T21_sampling_mean = mean(c_across(starts_with("T21_96personsample"))),
    T21_sampling_median = median(c_across(starts_with("T21_96personsample"))),
    T21_sampling_sd   = sd(c_across(starts_with("T21_96personsample"))),
    T21_sampling_min   = min(c_across(starts_with("T21_96personsample"))),
    T21_sampling_max   = max(c_across(starts_with("T21_96personsample"))),
    T21_sampling_mad    = mad(
      c_across(starts_with("T21_96personsample")),
      constant = 1,
      center   = median(c_across(starts_with("T21_96personsample")))
    )
  ) %>%
  ungroup()

popshift<- as.data.frame(percent_to_high_with_subsample_per_gene_sampleinginfo) %>% select(gene_id, D21, T21, simT21, T21_sampling_mean, T21_sampling_sd, T21_sampling_min, T21_sampling_max, T21_sampling_median, T21_sampling_mad)

colnames(popshift) <- paste0( "perentpop2high_",colnames(popshift))


#-----------------------------------------
# step 15: combine all the per gene information I have collected from this script and output it
#-----------------------------------------


rowstats <- merge(rowstats, overlap_by_gene, by.x="ENSEMBL", by.y="gene") #check rownames before merge

rowstats <- merge(rowstats, popshift, by.x="ENSEMBL", by.y="perentpop2high_gene_id") #check rownames before merge


rowstats <- merge(rowstats, switch_names, by.x="ENSEMBL", by.y="gene_id")


log_cols <- function(df, cols, prefix = "log_") {
  for (nm in cols) {
    new_n <- paste0(prefix, nm)
    df[[new_n]] <- log(df[[nm]])
  }
  df
}

rowstats <- log_cols(
  rowstats,
  cols = c(
    "D21median", "D21mean", "T21median","T21mean",
    "D21trimmedmaxfc", "T21trimmedmaxfc",
    "D21CV", "T21CV"
  ),
  prefix = "log_"
)

rowstats$on_21 <- rowstats$ENSEMBL %in% gtf_chr21$gene_id


write.csv(
  rowstats,
  paste0(outdir, "pergene_values_match_zscorepergene_rowparticipants_stdtohigh",howmanystd,"subsampletohigh",numberofbootstraps, ".csv")
)
