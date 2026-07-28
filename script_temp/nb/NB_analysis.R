# Set working directory
  setwd("/Users/ispe1418/area_neuroblastoma_R")

# Set Environment 
  library(tidyverse)

  library(clusterProfiler)

  library(Cairo)

# Load data in 
# boolean is binary and rank is value 
# Run is same vibe as participant ID 
  import.boolean.NB <- read_csv("NB_boolean.csv")

  import.rank.NB <- read_csv("NB_rankfile.csv")
  
  import.results.NB <- read_csv("outputarea_scores_20250919-083438.adjpval.csv")

#-------------------------------GSEA--------------------------
  library(msigdbr)
  library(clusterProfiler)
  library(org.Hs.eg.db)

#Making a decreasing sorted vector based on p value and L2FC 

colnames(import.results.NB)[2] <- "gene_id"

gsea.hypoxia.favored.sorted <- import.results.NB %>% 
  filter(boolean_attribute == "hypoxia_favorable") 

gsea.hypoxia.unfavored.sorted <- import.results.NB %>% 
  filter(boolean_attribute == "hypoxia_unfavorable") 

# Lots of p values are zero --> change them to very small values
#   so GSEA will run 

gsea.hypoxia.favored.sorted$pval_fixed__hypoxia_favored <- 
  ifelse(gsea.hypoxia.favored.sorted$pval == 0,
         .Machine$double.xmin,
         gsea.hypoxia.favored.sorted$pval)

gsea.hypoxia.unfavored.sorted$pval_fixed_hypoxia_unfavored <- 
  ifelse(gsea.hypoxia.unfavored.sorted$pval == 0,
         .Machine$double.xmin,
         gsea.hypoxia.unfavored.sorted$pval)

# Rank based on p val and NES

rankeddf_hypoxia_favored <- tibble(
  gene=gsea.hypoxia.favored.sorted$gene_id,
  rnk = -log(gsea.hypoxia.favored.sorted$pval_fixed__hypoxia_favored)*sign(
    gsea.hypoxia.favored.sorted$NES)) %>% 
  arrange(desc(rnk)) %>% 
  drop_na() 

rankeddf_hypoxia_unfavored <- tibble(
  gene=gsea.hypoxia.unfavored.sorted$gene_id,
  rnk = -log(gsea.hypoxia.unfavored.sorted$pval_fixed_hypoxia_unfavored)*sign(
    gsea.hypoxia.unfavored.sorted$NES)) %>% 
  arrange(desc(rnk)) %>% 
  drop_na() 

# turning it into a vector for GSEA

hypoxia_favored_vector <-rankeddf_hypoxia_favored$rnk
names(hypoxia_favored_vector) <-rankeddf_hypoxia_favored$gene

hypoxia_unfavored_vector <-rankeddf_hypoxia_unfavored$rnk
names(hypoxia_unfavored_vector) <-rankeddf_hypoxia_unfavored$gene

# Load in gene set 

hallmark_geneset <- msigdbr(species = "Homo sapiens", category = "H") %>% 
  dplyr::select(gs_name, gene_symbol)

# Run GSEA 

hypoxia_favored_geneset <- GSEA(hypoxia_favored_vector, 
                                TERM2GENE = hallmark_geneset, 
                                pAdjustMethod = 'BH', 
                                minGSSize = 10, 
                                maxGSSize = 500, 
                                eps = 1e-20, 
                                pvalueCutoff = 0.05,
                                scoreType = "pos")

hypoxia_unfavored_geneset <- GSEA(hypoxia_unfavored_vector, 
                                  TERM2GENE = hallmark_geneset, 
                                  pAdjustMethod = 'BH', 
                                  minGSSize = 10, 
                                  maxGSSize = 500, 
                                  eps = 1e-20, 
                                  pvalueCutoff = 0.05,
                                  scoreType = "pos")



# turn results into a tibble so that we can graph it 

hypoxia_favored_tibble <- as_tibble(hypoxia_favored_geneset)

hypoxia_unfavored_tibble <- as_tibble(hypoxia_unfavored_geneset)

# plotting 
gsea_results_hypoxia_favorable_outcome <- ggplot(hypoxia_favored_tibble, 
                                                 aes(x = NES,
                                                     y = reorder(ID, NES), 
                                                     fill = pvalue)) + 
  geom_col() + 
  scale_fill_gradient(low="#b31f00", high="#88b1f5") + 
  theme_minimal() + 
  theme(plot.title = element_text(face = "bold")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(title = "Hypoxia Favored GSEA Results")

ggsave(filename = "supplemental_gsea_results_hypoxia_favorable_outcome.png", 
       plot = gsea_results_hypoxia_favorable_outcome, height = 6, width = 7)

CairoSVG("gsea_results_hypoxia_favorable_outcome.svg", height = 6, width = 7)
print(gsea_results_hypoxia_favorable_outcome)
dev.off()

gsea_results_hypoxia_unfavorable_outcome <- ggplot(hypoxia_unfavored_tibble, 
                                                   aes(x = NES, 
                                                       y = reorder(ID, NES), 
                                                       fill = pvalue)) + 
  geom_col() + 
  scale_fill_gradient(low="#b31f00", high="#88b1f5") + 
  theme_minimal() + 
  theme(plot.title = element_text(face = "bold")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(title = "Hypoxia Unfavored GSEA Results")

ggsave(filename = "supplemental_gsea_results_hypoxia_unfavorable_outcome.png",
       plot = gsea_results_hypoxia_unfavorable_outcome, height = 6, width = 7)


CairoSVG("gsea_results_hypoxia_unfavorable_outcome.svg", height = 6, width = 7)
print(gsea_results_hypoxia_unfavorable_outcome)
dev.off()

