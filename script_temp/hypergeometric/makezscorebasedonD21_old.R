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


howmanystd=3

#step 1 read in the variables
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

gtf_chr21 <- gtf %>% filter(seqname=="chr21")

#step 3 read in the normalized counts

normcountsdf <- read.csv(
  HTP_normcounts_patientid,
  row.names = 1,        # use first column as rownames
) #rows are people columns are genenames, need to flip
rownames(normcountsdf) <- normcountsdf$Participant
normcountsdf <- normcountsdf %>% select(-Participant)


#normcountsdf <- normcountsdf[ , colMeans(normcountsdf) > min_mean_expression ]


m  <- as.matrix(normcountsdf)
ncdf <- t(m)

# after this:
rownames(ncdf) == colnames(normcountsdf)
colnames(ncdf) == rownames(normcountsdf)

ncdf <- as.data.frame(ncdf)

#step 4 filter so dataframes have only people with RNA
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

ncdf_D21 <- ncdf %>% select(DisomicParticipantsdf_withRNA$Participant)
ncdf_T21 <- ncdf %>% select(CompleteT21Participantsdf_withRNA$Participant)
ncdf_other <- ncdf %>% select(OtherParticipantsdf_withRNA$Participant)


ncdf_T21sim_not21 <- ncdf_D21 %>%
  filter(!rownames(ncdf_D21) %in% gtf_chr21$gene_id)
ncdf_T21sim_21 <- ncdf_D21 %>%
  filter(rownames(ncdf_D21) %in% gtf_chr21$gene_id)
ncdf_T21sim_21 <- ncdf_T21sim_21 * 1.5

ncdf_T21sim <- rbind(ncdf_T21sim_not21, ncdf_T21sim_21)
colnames(ncdf_T21sim)<-paste0("sim",colnames(ncdf_T21sim))



#-----------------------------------------
# step 5: expectations from disomic (mean/SD AND median/MAD)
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

D21expectation$tohigh <- D21expectation$D21mean + (howmanystd * D21expectation$D21st)
D21expectation$tolow  <- D21expectation$D21mean - (howmanystd * D21expectation$D21st)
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
# step 7: compare values between D21, T21 for chromosome 21 genes
#-----------------------------------------


rowstats <- merge(D21expectation, T21actual, by="ENSEMBL")

rowstats_chr21genes <- rowstats %>% filter(ENSEMBL %in% gtf_chr21$gene_id)


rowstats_chr21genes$logD21median <- log(rowstats_chr21genes$D21median)
rowstats_chr21genes$logD21mean <- log(rowstats_chr21genes$D21mean)
rowstats_chr21genes$logT21median <- log(rowstats_chr21genes$T21median)
rowstats_chr21genes$log_D21expratio <- log(rowstats_chr21genes$D21trimmedmaxfc)
rowstats_chr21genes$log_T21expratio <- log(rowstats_chr21genes$T21trimmedmaxfc)

rowstats_chr21genes$log_D21CV <- log(rowstats_chr21genes$D21CV)
rowstats_chr21genes$log_T21CV <- log(rowstats_chr21genes$T21CV)

ggplot(rowstats_chr21genes, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)


ggplot(rowstats_chr21genes, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)+coord_cartesian(ylim=c(0,1000), xlim=c(0,1000))

ggplot(rowstats_chr21genes, aes(x=D21median, y=T21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0)+coord_cartesian(ylim=c(1000,10000), xlim=c(1000,10000))


p <- ggplot(rowstats_chr21genes,
            aes(x = logD21median, y = logT21median, alpha=logD21mean)) +
  geom_point() +
  geom_abline(slope = 1, intercept = log(1.5), color = "red") +
  geom_abline(slope = 1, intercept = 0, color = "black") +
  scale_x_continuous(
    name   = "D21 median",
    labels = ~ round(exp(.x))  # back-transform ticks
  ) +
  scale_y_continuous(
    name   = "T21 median",
    labels = ~ round(exp(.x))
  ) +
  theme_bw()+
  theme(legend.position = "none")


p <- ggplot(rowstats_chr21genes,
            aes(x = logD21median, y = logT21median, alpha=logD21mean)) +
  geom_point() +
  geom_abline(slope = 1, intercept = log(1.5), color = "red") +
  geom_abline(slope = 1, intercept = 0, color = "black") +
  theme_bw()+
  theme(legend.position = "none")

p


ggsave(paste0(outdir, "median_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "median_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

p<- ggplot(rowstats_chr21genes, aes(x=log_D21expratio, y=log_T21expratio, alpha=logD21median))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()+
  theme(legend.position = "none")

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

p<- ggplot(rowstats_chr21genes, aes(x=D21CV, y=T21CV, alpha=logD21median))+geom_point()+geom_abline(slope = 1.5, intercept = 0, color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()+coord_cartesian(ylim=c(0,2.5), xlim=c(0,2.5))+
  theme(legend.position = "none")

p

p <- ggplot(rowstats_chr21genes,
            aes(x = log_D21CV, y = log_T21CV, alpha=logD21median)) +
  geom_point() +
  geom_abline(slope = 1, intercept = log(1.5), color = "red") +
  geom_abline(slope = 1, intercept = 0, color = "black") +
  theme_bw()

p

ggsave(paste0(outdir, "CV_D21_vs_T21.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "CV_D21_vs_T21.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )


#-----------------------------------------
# step 6: build combined count matrix
#-----------------------------------------
ncdf_all <- ncdf_D21  |> rownames_to_column("id") |>
  full_join(ncdf_T21    |> rownames_to_column("id"), by = "id") |>
  full_join(ncdf_T21sim |> rownames_to_column("id"), by = "id") |>
  full_join(ncdf_other  |> rownames_to_column("id"), by = "id") |>
  column_to_rownames("id")

#-----------------------------------------
# 6a: standard z-score (mean/SD) as before
#-----------------------------------------
zscoreallfromdisomic <- ncdf_all
zscoreallfromdisomic$ENSEMBL <- rownames(zscoreallfromdisomic)

zscoreallfromdisomic <- merge(
  zscoreallfromdisomic,
  D21expectation[, c("ENSEMBL","D21mean","D21st","tohigh","tolow","D21CV")],
  by = "ENSEMBL"
)

zscoreallfromdisomic <- zscoreallfromdisomic %>%
  mutate(across(
    -c(D21mean, D21st, tohigh, tolow, D21CV, ENSEMBL),
    ~ (as.numeric(.) - D21mean) / D21st
  ))

rownames(zscoreallfromdisomic) <- zscoreallfromdisomic$ENSEMBL
zscoreallfromdisomic <- zscoreallfromdisomic %>%
  dplyr::select(-D21mean, -D21st, -tohigh, -tolow, -D21CV, -ENSEMBL)

zscoreallfromdisomic <- as.data.frame(t(zscoreallfromdisomic))

#-----------------------------------------
# 6b: modified z-score (median/MAD)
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
# step 7: write outputs
#-----------------------------------------
write.csv(
  zscoreallfromdisomic,
  paste0(outdir, "zscorepergene_rowparticipants.csv")
)

write.csv(
  modifiedzscoreallfromdisomic,
  paste0(outdir, "modifiedzscore_medianmad_rowparticipants.csv")
)

write.csv(
  D21expectation,
  paste0(outdir, "Disomic_values_match_zscorepergene_rowparticipants_stdtohigh",howmanystd,".csv")
)


#-----------------------------------------
# step 8: overlap coefficent for each gene on chromsome 21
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


overlap_by_gene$chr21gene <- overlap_by_gene$gene %in% gtf_chr21$gene_id

overlap_by_gene_var <- merge(overlap_by_gene, D21expectation, by.x="gene", by.y="ENSEMBL")

overlap_by_gene_var <- merge(overlap_by_gene_var, switch_names, by.x="gene", by.y="gene_id")

overlap_by_gene_var_chr21 <- overlap_by_gene_var %>% filter(chr21gene==TRUE)

overlap_by_gene_var_chr21$logmedian <- log(overlap_by_gene_var_chr21$D21median)

ggplot(overlap_by_gene_var_chr21, aes(y=overlap, x=trimmedmaxfc, alpha = logmedian))+geom_point()

overlap_by_gene_var_chr21_nolowexp = overlap_by_gene_var_chr21 %>% filter(D21median>10)

ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=CV, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))

head(overlap_by_gene_var_chr21_nolowexp %>% arrange(desc(overlap)))
tail(overlap_by_gene_var_chr21_nolowexp %>% arrange(desc(overlap)))

p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=CV, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))

ggsave(paste0(outdir, "overlap_score.png"), p)


p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=CV, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(0,1))

ggsave(paste0(outdir, "overlap_score_trimmed.png"), p)

p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=trimmedmaxfc, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1))

ggsave(paste0(outdir, "overlap_score_trimmedfcmax.png"), p)


p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=trimmedmaxfc, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,4))

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax.png"), p)

plotgenes <- c("BRWD1", "RUNX1", "IFNAR2")
overlap_by_gene_var_chr21 %>% filter(gene_name %in% plotgenes)


p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=trimmedmaxfc, alpha = logmedian))+geom_point()+theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,4))

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax.png"), p)


overlap_by_gene_var_chr21_nolowexp$label <- ifelse(overlap_by_gene_var_chr21_nolowexp$gene %in% plotgenes, overlap_by_gene_var_chr21_nolowexp$gene_name, "")



p <- ggplot(overlap_by_gene_var_chr21_nolowexp, aes(y=overlap, x=trimmedmaxfc, alpha = logmedian))+geom_point()+
  theme_bw()+coord_cartesian(ylim=c(0,1), xlim=c(1,3))+geom_text(
    data = subset(overlap_by_gene_var_chr21_nolowexp, gene_name %in% plotgenes),
    aes(label = gene_name),
    color = "red",
    vjust = -0.5
  )+geom_point(
    data = subset(overlap_by_gene_var_chr21_nolowexp, gene_name %in% plotgenes),
    color = "red",
    alpha = 1,
    size = 2
  )

p

ggsave(paste0(outdir, "overlap_score_trimmed_trimmed_fcmax_for_paper.png"), p)


rowstats <- merge(rowstats, overlap_by_gene, by.x="ENSEMBL", by.y="gene")

rowstats_chr21genes <- merge(rowstats_chr21genes, overlap_by_gene, by.x="ENSEMBL", by.y="gene")


p <- ggplot(rowstats_chr21genes,
            aes(y = overlap, x=log_D21expratio, alpha=logD21median)) +
  geom_point() +
  theme_bw()+
  theme(legend.position = "none")

p

rowstats_chr21genes_nolow <- rowstats_chr21genes %>% filter(D21median>1000)

p <- ggplot(rowstats_chr21genes_nolow,
            aes(y = overlap, x=log_D21expratio, alpha=log_T21expratio)) +
  geom_point() +
  theme_bw()+
  theme(legend.position = "none")+coord_cartesian(xlim=c(0.18,1.5))

p


p <- ggplot(rowstats_chr21genes_nolow,
            aes(y = log_T21expratio, x=log_D21expratio, alpha=overlap)) +
  geom_point() +
  theme_bw()+coord_cartesian(xlim=c(0.18,1.5))

p

p<- ggplot(rowstats_chr21genes, aes(x=log_D21expratio, y=log_T21expratio, alpha=overlap))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()
p


p<- ggplot(rowstats_chr21genes, aes(x=log_D21expratio, y=log_T21expratio, size=D21median))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()
p+coord_cartesian(xlim=c(0.18,1.5), ylim=c(0.18,1.5))


p<- ggplot(rowstats_chr21genes, aes(x=log_D21expratio, y=log_T21expratio, size=D21median))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()
p


p<- ggplot(rowstats_chr21genes_nolow, aes(x=log_D21expratio, y=log_T21expratio, alpha=overlap))+geom_point()+geom_abline(slope = 1, intercept = log(1.5), color="red")+geom_abline(slope = 1, intercept = 0, color="black")+theme_bw()
p


p<- ggplot(rowstats_chr21genes, aes(x=log_D21expratio, y=log_T21expratio, alpha=overlap))+geom_point()+theme_bw()
p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_alphaoverlap.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_alphaoverlap.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )

p<- ggplot(rowstats_chr21genes_nolow, aes(x=log_D21expratio, y=log_T21expratio, alpha=overlap))+geom_point()+theme_bw()
p

ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_alphaoverlap_nolowexp.png"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )
ggsave(paste0(outdir, "expression_ratio_trimmed_fc_max_D21_vs_T21_alphaoverlap_nolowexp.svg"), plot=p,  width    = 6,   # inches
       height   = 5,
       dpi      = 300  )


#-----------------------------------------
# step 8: percent people to high per gene
#-----------------------------------------


peoplegenestohighdf <- as.data.frame((zscoreallfromdisomic > howmanystd) * 1L)
peoplegenestolowdf <- as.data.frame((zscoreallfromdisomic < (-howmanystd))* 1L)


chroms <- unique(gtf$seqname)[1:25]

peopletohigh_all <- lapply(chroms, function(chrnumber) {
  gtf_thischr <- gtf %>% filter(seqname == chrnumber)
  gene_ids_thischr <- unique(gtf_thischr$gene_id)
  
  peoplegenestohighdf_thischr <- peoplegenestohighdf %>%
    select(any_of(gene_ids_thischr))
  
  peoplegenestohighdf_thischr_D21 <- peoplegenestohighdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_D21))
  peoplegenestohighdf_thischr_T21 <- peoplegenestohighdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21))
  peoplegenestohighdf_thischr_simT21 <- peoplegenestohighdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21sim))
  
  peopletohighcounts <- cbind(
    chrom = chrnumber,
    D21   = colSums(peoplegenestohighdf_thischr_D21)    / nrow(peoplegenestohighdf_thischr_D21),
    T21   = colSums(peoplegenestohighdf_thischr_T21)    / nrow(peoplegenestohighdf_thischr_T21),
    simT21= colSums(peoplegenestohighdf_thischr_simT21) / nrow(peoplegenestohighdf_thischr_simT21)
  ) %>% as.data.frame()
  
  rownames(peopletohighcounts) <- colnames(peoplegenestohighdf_thischr)
  peopletohighcounts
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
  
  peoplegenestolowdf_thischr <- peoplegenestolowdf %>%
    select(any_of(gene_ids_thischr))
  
  peoplegenestolowdf_thischr_D21 <- peoplegenestolowdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_D21))
  peoplegenestolowdf_thischr_T21 <- peoplegenestolowdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21))
  peoplegenestolowdf_thischr_simT21 <- peoplegenestolowdf_thischr %>%
    filter(rownames(peoplegenestohighdf) %in% colnames(ncdf_T21sim))
  
  peopletolowcounts <- cbind(
    chrom = chrnumber,
    D21   = colSums(peoplegenestolowdf_thischr_D21)    / nrow(peoplegenestolowdf_thischr_D21),
    T21   = colSums(peoplegenestolowdf_thischr_T21)    / nrow(peoplegenestolowdf_thischr_T21),
    simT21= colSums(peoplegenestolowdf_thischr_simT21) / nrow(peoplegenestolowdf_thischr_simT21)
  ) %>% as.data.frame()
  
  rownames(peopletolowcounts) <- colnames(peoplegenestolowdf_thischr)
  peopletolowcounts
})

peopletolow_all <- bind_rows(peopletolow_all)

peopletolow_long <- peopletolow_all %>%
  tibble::rownames_to_column("gene_id") %>%
  pivot_longer(
    cols = c(D21, T21, simT21),
    names_to = "genotype",
    values_to = "percenttolow"
  )

head(peopletolow_long)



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


#rowstats <- merge(rowstats, popshift, by.x="ENSEMBL", by.y="ENSEMBL") #check rownames before merge

