setwd("/Users/allenma/AREA_figs/frombella/")

library(tidyverse)
library(DESeq2)
library(UpSetR)
library(clusterProfiler) 
library(AnnotationDbi) 
library(org.Hs.eg.db) 
library(ggbreak)
library(ggVennDiagram)
library(ggridges)
library(hexbin)
library(ggtern)
library(bayestestR)

# read in counts and meta data 
ptsd.counts <-read_table("PTSD_featureCounts_gene_rnaseq.txt")
ptsd.counts <- ptsd.counts %>% 
  column_to_rownames('GeneID')
ptsd.counts <- ptsd.counts[-c(1)]

ptsd.meta <- read_csv("SraRunTable.csv")
ptsd.meta <- ptsd.meta[-c(2:20, 22:28)]
ptsd.meta <- as.data.frame(ptsd.meta)
ptsd.meta$bamfile <- paste0(ptsd.meta$Run, ".sorted.bam")

#are they in the same order
table(colnames(ptsd.counts)==ptsd.meta$bamfile)

dds_ptsd <- DESeqDataSetFromMatrix(countData = ptsd.counts, 
                                   colData = ptsd.meta, 
                                   design = ~ptsd)

smallest_group_size <- 2
keep_ptsd <- rowSums(counts(dds_ptsd) >= 20) >= smallest_group_size
dds_ptsd <-dds_ptsd[keep_ptsd,]


DEdds_ptsd <- DESeq(dds_ptsd)

sf <- as.data.frame(sizeFactors(DEdds_ptsd))
colnames(sf) <- c("sizeFactors")
sf$bamfile <- rownames(sf)
sf2 <- merge(sf, ptsd.meta, by="bamfile")

ggplot(sf2, aes(y=sizeFactors, x=ptsd))+geom_violin()+geom_boxplot()+geom_jitter()


colSums(counts(DEdds_ptsd, normalized = FALSE))
colSums(counts(DEdds_ptsd, normalized = TRUE))

norm_ptsd_counts <- (as.data.frame(counts(DEdds_ptsd, normalized = TRUE)))

resultsNames(DEdds_ptsd)

never_current <- results(DEdds_ptsd, contrast = list(c('ptsd_Never_vs_Current')))

write.csv(never_current, "/Users/allenma/ptsd/Deseq2.ptsd.csv")

never_current_nice <-as.data.frame(never_current) %>% rownames_to_column('gene_id') %>% 
  tibble()
# get a column with gene names that match with the ensembl ones 
never_current_nice$ensembl_clean <- sub("\\..*$", "", never_current_nice$gene_id)

dim(never_current_nice %>% filter(padj<0.05))

gene_map_beseq <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = unique(never_current_nice$ensembl_clean),  # query only unique IDs
  columns = c("ENSEMBL", "SYMBOL", "GENENAME"),
  keytype = "ENSEMBL"
)

gene_map_beseq <- gene_map_beseq[!duplicated(gene_map_beseq$ENSEMBL), ]

beseq_results <- merge(never_current_nice, gene_map_beseq,
            by.x = "ensembl_clean",
            by.y = "ENSEMBL",
            all.x = TRUE)

beseq_results <- beseq_results %>% 
  mutate(significance = ifelse(padj <.05, 'yes significant', 'not significant'))

sig_never_current <- beseq_results %>% 
  filter(padj < .05) %>% 
  arrange(padj)

ggplot(beseq_results, aes(x=log2FoldChange, y=-log10(padj))) + 
  geom_point(aes(color=significance)) + 
  scale_color_manual(values = c('grey', 'tomato1')) + 
  theme_bw() + 
  geom_text (data = sig_never_current, aes(x=log2FoldChange , 
                                           y=-log10(padj),
                                           label = SYMBOL),
             color = 'black', nudge_x = .1, check_overlap = TRUE)

ggplot(beseq_results, aes(x=log10(baseMean), y=log2FoldChange)) + 
  geom_point(aes(color=significance), alpha = .5) + 
  scale_color_manual(values = c('grey', 'tomato1')) + 
  theme_bw() + 
geom_text (data = sig_never_current,aes(x=log10(baseMean), y=log2FoldChange,
                                           label = SYMBOL),
             color = 'black', check_overlap = TRUE)


#------------- Make AREA input files ----------------------
# boolean file 

ptsd_boolean <- ptsd.meta %>% 
  mutate (
    Current = as.integer(ptsd == "Current"), 
    Past = as.integer(ptsd == "Past"), 
    Never = as.integer(ptsd == "Never")) %>%  
  dplyr::select(-ptsd)

#write.csv(ptsd_boolean, "ptsd.boolean.beseq.csv", quote = FALSE)

# rank file 

ptsd_rank <- norm_ptsd_counts %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("Run")

ptsd_rank <- ptsd_rank %>%
  mutate(Run = sub("\\..*", "", Run))

#write.csv(ptsd_rank, "ptsd.rank.beseq.csv", quote = FALSE)

# Analyze AREA results 

area_results <- read_csv("outputarea_scores_20260419-143455.adjpval.csv")

area_results$ensembl_clean <- sub("\\..*$", "", area_results$ranked_by)

gene_map_area <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = unique(area_results$ensembl_clean),
  columns = c("ENSEMBL", "SYMBOL", "GENENAME"),
  keytype = "ENSEMBL"
)

gene_map_area <- gene_map_area[!duplicated(gene_map_area$ENSEMBL), ]

area_results <- merge(area_results, gene_map_area,
                            by.x = "ensembl_clean",
                            by.y = "ENSEMBL",
                            all.x = TRUE)


area_results_only_current <- area_results  %>% 
  filter(boolean_attribute == "Current") %>% 
  arrange(p_value_BenjaminiHochberg)

sig_area_results <- area_results %>% 
  filter(p_value_BenjaminiHochberg < .05) %>% 
  arrange(p_value_BenjaminiHochberg)

sig_area_just_current <- sig_area_results %>% 
  filter(boolean_attribute == "Current") %>% 
  arrange(p_value_BenjaminiHochberg)

# Upset plot 

gene_sets <- list(
  area = sig_area_results$SYMBOL,
  beseq = sig_never_current$SYMBOL
)

upset(fromList(gene_sets))

gene_sets_2 <- list(
  area = sig_area_just_current$SYMBOL,
  beseq = sig_never_current$SYMBOL
)

upset(fromList(gene_sets_2))

gene_sets_3 <- list(
  area = sig_area_just_current$ensembl_clean,
  beseq = sig_never_current$ensembl_clean
)

upset(fromList(gene_sets_3))

area_sig_current <- as.data.frame(sig_area_just_current$SYMBOL)
deseq2_sig_current_vs_never <- as.data.frame(sig_never_current$SYMBOL)

write.csv(area_sig_current, "area_sig_current.csv")
write.csv(deseq2_sig_current_vs_never, "deseq_sig_current.csv")

ggVennDiagram(gene_sets_2) + 
  scale_fill_gradient(low = "gold", high = "red") +
  labs (title = "Gene Overlap") +
  theme(plot.title = element_text(hjust = 0.5))

# bubble plots

bubble_never_current <- sig_never_current %>% 
  slice_head(n=30)

ggplot(bubble_never_current, aes(x = log2FoldChange, y = reorder(SYMBOL, log2FoldChange), size = -log10(padj), color = log2FoldChange)) +
  geom_point(alpha = .7) + 
  labs (x = "L2FC", y = "Gene Name", title = "Top 30 Genes BESeq") + 
  scale_color_gradient(low = "tomato1", high = "cornflowerblue") +
  theme(axis.text.y = element_text(size = 6)) + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5))

bubble_area <- sig_area_just_current %>% 
  slice_head(n=60)

ggplot(bubble_area, aes(x = NES, y = reorder(SYMBOL, NES), size = -log10(p_value_BenjaminiHochberg), color = NES)) +
  geom_point(alpha = .7) + 
  labs (x = "Normalized Enrichment Score", y = "Gene Name", title = "Top 29 Genes from AREA Results") + 
  scale_color_gradient(low = "tomato1", high = "cornflowerblue") +
  theme(axis.text.y = element_text(size = 6)) + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5))

# elements in AREA that are not in DESeq 
setdiff(sig_area_just_current$SYMBOL, sig_never_current$SYMBOL)

# adding this as a column to df for bubble 
sig_area_just_current$unique_to_area <- !sig_area_just_current$SYMBOL %in% sig_never_current$SYMBOL

# elements in DESeq that are not in AREA
setdiff(sig_never_current$SYMBOL, sig_area_just_current$SYMBOL)
# adding this as a column to df for bubble 
sig_never_current$unique_to_beseq <- !sig_never_current$SYMBOL %in% sig_area_just_current$SYMBOL

# bubble unique for BESeq 
bubble_never_current_unique <- sig_never_current %>% 
  filter(unique_to_beseq == "TRUE") %>% 
  slice_head(n = 30)

ggplot(bubble_never_current_unique, aes(x = log2FoldChange, y = reorder(SYMBOL, log2FoldChange), size = -log10(padj), color = log2FoldChange)) +
  geom_point(alpha = .7) + 
  labs (x = "L2FC", y = "Gene Name", title = "Top 30 Genes Overlap") + 
  scale_color_gradient(low = "tomato1", high = "cornflowerblue") +
  theme(axis.text.y = element_text(size = 6)) + 
  theme_minimal() + 
  theme(plot.title = element_text(hjust = 0.5))

# bubble unique for AREA 
bubble_area_unique <- sig_area_just_current %>% 
  filter(unique_to_area == "TRUE") %>% 
  slice_head(n=60)
  
  ggplot(bubble_area_unique, aes(x = NES, y = reorder(SYMBOL, NES), size = -log10(p_value_BenjaminiHochberg), color = NES)) +
    geom_point(alpha = .7) + 
    labs (x = "Normalized Enrichment Score", y = "Gene Name", title = "Top 30 Genes AREA Results Unique to AREA") + 
    scale_color_gradient(low = "tomato1", high = "cornflowerblue") +
    theme(axis.text.y = element_text(size = 6)) + 
    theme_minimal() + 
    theme(plot.title = element_text(hjust = 0.5))

  
# GO Analysis 
  hs <- org.Hs.eg.db

# -----------------All sig AREA genes (for Current)-----------------------
  sig_area_just_current # sig AREA genes 
  
  sig_area_entrez <- mapIds( org.Hs.eg.db, 
                             keys = sig_area_just_current$SYMBOL, 
                             column = "ENTREZID", 
                             keytype = "SYMBOL")
  sig_area_entrez <- as.character(sig_area_entrez)
  
  area_results_only_current # background for AREA
  area_background <- mapIds( org.Hs.eg.db, 
                             keys = area_results_only_current$SYMBOL, 
                             column = "ENTREZID", 
                             keytype = "SYMBOL")
  area_background <- as.character(area_background)
  
  area_background <- unique(area_background)
  
  
  #gocat = "BP"
  gocat = "MF"
  #gocat = "CC"
  
  go_area_results <- enrichGO( gene = sig_area_entrez, 
                               universe = area_background, 
                               OrgDb = hs, #what organism 
                               ont = gocat, 
                               pAdjustMethod = "BH", 
                               pvalueCutoff = 0.1, 
                               qvalueCutoff = 0.1, 
                               readable = TRUE)
  
  p<-barplot(go_area_results, showCategory = 10, 
          title = "Signifigant AREA Results")
  
  ggplot2::ggsave(
    filename = paste0("AREAptsd_go", gocat, ".svg"),
    plot = p,
    device = "svg",
    width = 8,
    height = 6
  )

  
# ---- All sig BESeq results (for Never vs Current comparison)-----------------
  sig_never_current # sig beseq results 
  beseq_entrez <- mapIds( org.Hs.eg.db, 
                             keys = sig_never_current$SYMBOL, 
                             column = "ENTREZID", 
                             keytype = "SYMBOL")
  beseq_entrez <- as.character(beseq_entrez)
  
  beseq_results # background for beseq 
  beseq_background <- mapIds( org.Hs.eg.db, 
                          keys = beseq_results$SYMBOL, 
                          column = "ENTREZID", 
                          keytype = "SYMBOL")
  beseq_background <- as.character(beseq_background)
  
  go_beseq_results <- enrichGO( gene = beseq_entrez, 
                               universe = beseq_background, 
                               OrgDb = hs, #what organism 
                               ont = gocat, 
                               pAdjustMethod = "BH", 
                               pvalueCutoff = 0.1, 
                               qvalueCutoff = 0.1, 
                               readable = TRUE)
  
  p<- barplot(go_beseq_results, showCategory = 10, 
          title = "Signifigant DESeq Results")
  
  
  ggplot2::ggsave(
    filename = paste0("DEseq2ptsd_go", gocat, ".svg"),
    plot = p,
    device = "svg",
    width = 8,
    height = 6
  )
  
  #--------- sig hits that are overlapping btwn AREA and BESeq-----------------
  
  overlap_sig_entrez <- intersect(beseq_entrez, sig_area_entrez)
  
  go_overlap_results <- enrichGO( gene = overlap_sig_entrez, 
                                universe = beseq_background, # should i use a diff background? 
                                OrgDb = hs, #what organism 
                                ont = gocat, 
                                pAdjustMethod = "BH", 
                                pvalueCutoff = 0.1, 
                                qvalueCutoff = 0.1, 
                                readable = TRUE)
  
  p<-barplot(go_overlap_results, showCategory = 10, 
          title = "Signifigant Overlap Results")
  
  ggplot2::ggsave(
    filename = paste0("overlapptsd_go", gocat, ".svg"),
    plot = p,
    device = "svg",
    width = 8,
    height = 6
  )
# -------- sig AREA hits that are UNIQUE to AREA ----------------------------
  only_area_entrez <- setdiff(sig_area_entrez, beseq_entrez)
  
  only_area_entrez <- as.character(only_area_entrez)
  
  only_area_results <- enrichGO( gene = only_area_entrez, 
                                  universe = area_background, 
                                  OrgDb = hs, 
                                  ont = gocat, 
                                  pAdjustMethod = "BH", 
                                  pvalueCutoff = 0.1, 
                                  qvalueCutoff = 0.1, 
                                  readable = TRUE)
  
  p<- barplot(only_area_results, showCategory = 10, 
          title = "Signifigant Only AREA Results")
  
  go_df <- as.data.frame(only_area_results)
  
  #genestohighlightdf <- go_df %>% filter(Description=="NAD+-protein-aspartate ADP-ribosyltransferase activity") %>% pull(geneID)
  genestohighlightdf <- go_df %>% filter(ID=="GO:0015453")  %>% pull(geneID)
  
  genestohighlight_list <- unlist(strsplit(genestohighlightdf, "/"))
  
  genestohighlight_df2 <- sig_area_just_current %>% filter(SYMBOL %in% genestohighlight_list)
  
  ggplot2::ggsave(
    filename = paste0("AREAonlyptsd_go", gocat, ".svg"),
    plot = p,
    device = "svg",
    width = 8,
    height = 6
  )
  
  only_area_results <- enrichGO( gene = only_area_entrez, 
                                 universe = area_background, # should i use a diff background? 
                                 OrgDb = hs, #what organism 
                                 ont = gocat, 
                                 pAdjustMethod = "BH", 
                                 pvalueCutoff = 0.1, 
                                 qvalueCutoff = 0.1, 
                                 readable = TRUE)
  
  barplot(only_area_results, showCategory = 10, 
          title = "Signifigant Only AREA Results")
  

  
  
  head(as.data.frame(only_area_results), 20)
  
  # -------- sig BESeq hits that are UNIQUE to BESeq --------------------------
  only_beseq_entrez <- setdiff(beseq_entrez, sig_area_entrez)
  
  only_beseq_entrez <- as.character(only_beseq_entrez)
  
  only_beseq_results <- enrichGO( gene = only_beseq_entrez, 
                                 universe = beseq_background, # should i use a diff background? 
                                 OrgDb = hs, #what organism 
                                 ont = gocat, 
                                 pAdjustMethod = "BH", 
                                 pvalueCutoff = 0.1, 
                                 qvalueCutoff = 0.1, 
                                 readable = TRUE)
  
  p<-barplot(only_beseq_results, showCategory = 10, 
          title = "Signifigant Only DEseq2 Results")

  ggplot2::ggsave(
    filename = paste0("DEseq2onlyptsd_go", gocat, ".svg"),
    plot = p,
    device = "svg",
    width = 8,
    height = 6
  )
  
  
  only_beseq_results <- enrichGO( gene = only_beseq_entrez, 
                                  universe = beseq_background, # should i use a diff background? 
                                  OrgDb = hs, #what organism 
                                  ont = gocat, 
                                  pAdjustMethod = "BH", 
                                  pvalueCutoff = 0.1, 
                                  qvalueCutoff = 0.1, 
                                  readable = TRUE)
  
  barplot(only_beseq_results, showCategory = 10, 
          title = "Signifigant Only DEseq2 Results")
  
  head(as.data.frame(only_beseq_results), 20)
  
  # bin analysis 

 tight_bins <- read_csv("Whole_Blood_reads_gene_population_quantiles_with_tightbins.csv") 
 
 tight_bins$ensmbl_noversion <- sub("\\.\\d+$", "", tight_bins$X)
 
 sig_area_just_current # sig AREA genes
 sig_never_current # sig BESeq results 
 
 area_only <- unique(setdiff(sig_area_just_current$ranked_by, sig_never_current$gene_id))
 area_only_noversion <- sub("\\.\\d+$", "", area_only)
 
 beseq_only <- unique(setdiff(sig_never_current$gene_id, sig_area_just_current$ranked_by))
 beseq_only_noversion <- sub("\\.\\d+$", "", beseq_only)
 
 overlap_genes <- intersect(sig_area_just_current$ranked_by, sig_never_current$gene_id)
 overlap_genes_noversion <- sub("\\.\\d+$", "", overlap_genes)
 
 gene_subsets <- bind_rows(
   data.frame(gene = area_only_noversion,     gene_set = "AREA only"),
   data.frame(gene = beseq_only_noversion,    gene_set = "beseq only"),
   data.frame(gene = overlap_genes_noversion, gene_set = "overlap")
 )

 df_filtered <- tight_bins %>%
   inner_join(gene_subsets, by = c("ensmbl_noversion" = "gene"))
 
 ggplot(df_filtered, aes(x = gene_set, y = log(median), fill = gene_set)) +
   geom_violin(trim = FALSE, alpha = 0.7) +
   geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D")) + 
   labs(
     title = "Log Median Gene Counts by Gene Set",
     x     = "Gene Set",
     y     = "Median Expression",
     fill  = "Gene Set"
   ) +
   theme_minimal()
 
 
 ggplot(df_filtered, aes(x = gene_set, y = log(min), fill = gene_set)) +
   geom_violin(trim = FALSE, alpha = 0.7) +
   geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D")) + 
   theme_minimal()
 
 ggplot(df_filtered, aes(x = gene_set, y = percent_sample_0, fill = gene_set)) +
   geom_violin(trim = FALSE, alpha = 0.7) +
   geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D")) + 
   theme_minimal()+coord_cartesian(ylim=c(0,0.1))
 
 
 ggplot(df_filtered, aes(x = gene_set, y = log(trimmed10maxfc), fill = gene_set)) +
   geom_violin(trim = FALSE, alpha = 0.7) +
   geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D")) + 
   labs(
     title = "Trimmed10faxfc by Gene Set",
     x     = "Gene Set",
     y     = "trimmed10maxfc",
     fill  = "Gene Set"
   ) +
   theme_minimal()
 

 
 ggplot(df_filtered, aes(x = gene_set, y = trimmed10maxfc, fill = gene_set)) +
   geom_violin(trim = FALSE, alpha = 0.7) +
   geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5) +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D")) + 
   scale_y_break(c(51, 306)) + 
   labs(
     title = "Trimmed10faxfc by Gene Set",
     x     = "Gene Set",
     y     = "trimmed10maxfc",
     fill  = "Gene Set"
   ) +
   theme_minimal()

 bin_fractions <- df_filtered %>%
   group_by(trimmed10maxfc_bins, gene_set) %>%
   summarise(n = n(), .groups = "drop") %>%
   group_by(trimmed10maxfc_bins) %>%
   mutate(fraction = n / sum(n)) 
 
 bin_fractions <- df_filtered %>%
   group_by(trimmed10maxfc_bins, gene_set) %>%
   summarise(n = n(), .groups = "drop") %>%
   group_by(gene_set) %>%                    # <-- changed from group_by(bin)
   mutate(fraction = n / sum(n),
          trimmed_bin = factor(trimmed10maxfc_bins, levels = paste0("trimmed10maxfc_bin_", 1:10)))
 
 ggplot(bin_fractions, aes(x = factor(trimmed10maxfc_bins, levels = paste0("trimmed10maxfc_bin_", 1:10)), y = fraction, fill = gene_set)) +
   geom_bar(stat = "identity") +
   scale_fill_manual(values = c(
     "AREA only"  = "#4C9BE8",
     "beseq only" = "#E8834C",
     "overlap"    = "#6DBE6D"
   )) +
   labs(
     title = "Fraction of Gene Subsets per Bin",
     x     = "Bin",
     y     = "Fraction",
     fill  = "Gene Set"
   ) +
   theme_minimal()
 
 ggplot(bin_fractions, aes(x = gene_set, y = fraction, fill = trimmed_bin)) +
   geom_bar(stat = "identity") +
   labs(
     title = "Fraction of Bins per Gene Subset",
     x     = "Gene Set",
     y     = "Fraction",
     fill  = "Bin"
   ) +
   theme_minimal()
 
 ggplot(df_filtered,
   aes(x =log(median), y = log(trimmed10maxfc))) +
   geom_bin2d(
     binwidth = c(0.1, 0.1)  # same width in x and y; tune this
   ) +
   scale_fill_viridis_c(direction = -1) +facet_grid(vars(gene_set)) + 
   theme_minimal()
  
 

 
 ggplot(
   df_filtered,
   aes(x =log(median), y = log(trimmed10maxfc), color=gene_set)) +
     geom_point() + 
   theme_minimal() + 
   scale_color_manual(values = c(
     "AREA only" = "red",
     "beseq only" = "blue",
     "overlap" = "green"))
 
 ggplot(
   df_filtered,
   aes(x =log(median), y = CV, color=gene_set)) +
   geom_point() + 
   theme_minimal() + 
   scale_color_manual(values = c(
     "AREA only" = "red",
     "beseq only" = "blue",
     "overlap" = "green"))
 
 ggplot(
   df_filtered,
   aes(x =log(median), y = CV, color=gene_set)) +
   geom_point() + 
   theme_minimal() + 
   scale_color_manual(values = c(
     "AREA only" = "red",
     "beseq only" = "blue",
     "overlap" = "green"))+coord_cartesian(ylim=c(0,3))
 # Violin 
 

 
 merged_input <- merged_input %>%
   mutate(group.ptsd = case_when(
     Never == 0 & Past == 0 & Current == 1 ~ " Current ", 
     Never == 0 & Past == 1 & Current == 0 ~ " Past ",
     Never == 1 & Past == 0 & Current == 0 ~ " Never "))
 
 merged_input$ENSG00000076201.14 <- as.numeric(merged_input$ENSG00000076201.14) 
 
 
 
 
 p <- ggplot(merged_input, aes( x = group.ptsd,
                       y = ENSG00000076201.14,
                       fill = group.ptsd, 
                       color = group.ptsd))  +
   geom_violin(trim = FALSE, color = "black") +
   labs (x = "PTSD State",
         y = "Expression (Norm counts)", 
         title = "Expression of PTPN23 in PTSD Study Patients") +
   theme_minimal() + 
   geom_jitter(alpha = .5, size = 1) +
   geom_boxplot(width = .1) +
   scale_fill_manual(values = c(" Current " = "#FFFF00", 
                                " Past " = "#4876FF",
                                " Never " = "#D02090")) +
   scale_color_manual(values = c(" Current " = "#8B5A2B",
                                 " Past " = "#104E8B",
                                 " Never " = "#8B668B")) +
   theme(legend.position = "none") + 
   theme(plot.title = element_text(face = "bold")) +
   stat_summary(fun = mean, geom = "crossbar", width = 0.2, color = "grey") +
   theme(plot.title = element_text(hjust = 0.5))
 
 merged_input_2 <- merged_input %>% filter(group.ptsd!=" Past ")
 merged_input_2 <- merged_input_2 %>% 
   mutate(condition = ifelse(group.ptsd == " Current ", "PTSD", "Control"))
 
 
 
 table(merged_input_2$group.ptsd)
 table(merged_input_2$condition)
 
 p <- ggplot(merged_input_2, aes( x = condition,
                                y = ENSG00000076201.14,
                                fill = condition, 
                                color = condition))  +
   geom_violin(trim = FALSE, color = "black") +
   labs (x = "PTSD State",
         y = "Expression (Norm counts)", 
         title = "Expression of PTPN23 in PTSD Study Patients") +
   theme_minimal() + 
   geom_jitter(alpha = .5, size = 1) +
   geom_boxplot(width = .1) +
   scale_fill_manual(values = c("PTSD" = "orange", 
                                "Control" = "#1b7939")) +
   scale_color_manual(values = c("PTSD" = "darkorange4",
                                 "Control" = "green")) +
   theme(legend.position = "none") + 
   theme(plot.title = element_text(face = "bold")) +
   theme(plot.title = element_text(hjust = 0.5))
 
 
 p
 
 ggplot2::ggsave(
   filename = paste0("PRPN23exp", ".svg"),
   plot = p,
   device = "svg",
   width = 8,
   height = 6
 )
 
 p <- ggplot(merged_input_2, aes( x = condition,
                                  y = ENSG00000151846.8,
                                  fill = condition, 
                                  color = condition))  +
   geom_violin(trim = FALSE, color = "black") +
   labs (x = "PTSD State",
         y = "Expression (Norm counts)", 
         title = "Expression of PABPC3 in PTSD Study Patients") +
   theme_minimal() + 
   geom_jitter(alpha = .5, size = 1) +
   geom_boxplot(width = .1) +
   scale_fill_manual(values = c("PTSD" = "orange", 
                                "Control" = "#1b7939")) +
   scale_color_manual(values = c("PTSD" = "darkorange4",
                                 "Control" = "green")) +
   theme(legend.position = "none") + 
   theme(plot.title = element_text(face = "bold")) +
   theme(plot.title = element_text(hjust = 0.5))
 
 
 p
 
 ggplot2::ggsave(
   filename = paste0("PABPC3exp", ".svg"),
   plot = p,
   device = "svg",
   width = 8,
   height = 6
 )
 
 
# plot 1 gene
 
#area only and nice
 #SRRM2
 
#genename = "PABPC3"

#onegeneensmbldf <- area_results %>% filter(SYMBOL==genename)
  
#onegeneensmbls<- unique(onegeneensmbldf$ranked_by)

onegeneensmbls="ENSG00000005810.17"

onegenenamedf <- area_results %>% filter(ranked_by==onegeneensmbls) %>% filter(boolean_attribute==MONDO)

genename<- unique(onegenenamedf$SYMBOL)
 
onegenenorm_ptsd_counts <- norm_ptsd_counts %>% filter(rownames(norm_ptsd_counts)==onegeneensmbls)

# transpose with base R
onegeneT <- t(onegenenorm_ptsd_counts)

# set row and column names explicitly
rownames(onegeneT) <- colnames(onegenenorm_ptsd_counts)  # samples
colnames(onegeneT) <- rownames(onegenenorm_ptsd_counts)  # the gene id



onegeneT <- as.data.frame(onegeneT)

colnames(onegeneT) <- c("gene_expression")

onegeneT$bamfile <- rownames(onegeneT)


onegeneT <- merge(onegeneT, ptsd.meta, by="bamfile")

ggplot(onegeneT, aes(y=gene_expression, x=ptsd))+geom_violin()+geom_boxplot(width=0.1)+geom_jitter()+ggtitle(genename)

ggplot(onegeneT, aes(y=gene_expression, x=ptsd))+geom_violin()+geom_boxplot(width=0.1)+geom_jitter()+coord_cartesian(ylim=c(0,50))+ggtitle(genename)


# why didn't dseseq call these genes


beseq_results_with_group <- merge(
  beseq_results,
  gene_subsets,
  by.x = "ensembl_clean",
  by.y = "gene",
  all.x = TRUE
)


beseq_results_with_group_rmnongroup <- beseq_results_with_group %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))

ggplot(beseq_results_with_group, aes(y=log2FoldChange, x=log10(baseMean))) + 
  geom_point(aes(color=gene_set)) +
  theme_bw()

beseq_results_with_group_rmnongroup <- beseq_results_with_group %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))

ggplot(beseq_results_with_group_rmnongroup, aes(y=log2FoldChange, x=log10(baseMean))) + 
  geom_point(aes(color=gene_set)) +
  theme_bw()


coef_mat <- assays(DEdds_ptsd)[["beta"]]    # all coefficients, all genes
colnames(coef_mat)                   # coefficient names (intercept, contrasts, etc.)




disp_df <- as.data.frame(mcols(DEdds_ptsd)) %>%
  dplyr::select(baseMean, dispGeneEst, dispFit, dispersion) %>%
  filter(baseMean > 0) %>%
  pivot_longer(cols = c(dispGeneEst, dispFit, dispersion),
               names_to = "type", values_to = "value")


disp_df2 <- as.data.frame(mcols(DEdds_ptsd)) 

disp_df2$gene_id <- rownames(DEdds_ptsd)

disp_df2$ensmbl_noversion <- sub("\\.\\d+$", "", disp_df2$gene_id)

disp_df2_with_groups <- merge(disp_df2, gene_subsets, by.x="ensmbl_noversion", by.y = "gene", all.x = TRUE)

disp_df2_with_groups$disdiff <- disp_df2_with_groups$dispGeneEst-disp_df2_with_groups$dispersion

disp_df2_with_groups <- merge(disp_df2_with_groups, tight_bins, by.x="ensmbl_noversion", by.y="ensmbl_noversion")

ranks <- rank(disp_df2_with_groups$median, ties.method = "first", na.last = "keep")

breaks10 <- quantile(ranks, probs = seq(0, 1, length.out = 11), na.rm = TRUE)

disp_df2_with_groups$exp_bin <- cut(
  ranks,
  breaks = breaks10,
  include.lowest = TRUE,
  labels = FALSE
)

table(disp_df2_with_groups$exp_bin)
bin_ranges <- disp_df2_with_groups %>%
  group_by(exp_bin) %>%
  summarise(
    min_median = min(median, na.rm = TRUE),
    max_median = max(median, na.rm = TRUE),
    .groups = "drop"
  )
bin_ranges

minexbins = bin_ranges %>% filter(max_median>0)

ranks <- rank(disp_df2_with_groups$disdiff, ties.method = "first", na.last = "keep")

breaks10 <- quantile(ranks, probs = seq(0, 1, length.out = 25), na.rm = TRUE)

disp_df2_with_groups$disdif_bins <- cut(
  ranks,
  breaks = breaks10,
  include.lowest = TRUE,
  labels = FALSE
)



table(disp_df2_with_groups$disdif_bins)
bin_ranges <- disp_df2_with_groups %>%
  group_by(disdif_bins) %>%
  summarise(
    min_diff = min(disdiff, na.rm = TRUE),
    max_diff = max(disdiff, na.rm = TRUE),
    .groups = "drop"
  )
bin_ranges

bin_ranges_no_na <- bin_ranges %>%
  filter(!is.na(disdif_bins))

disp_df2_with_groups_noNA <- disp_df2_with_groups %>% filter(!is.na(disdif_bins))

disp_df2_with_groups_noNA$disdif_bins <- as.factor(disp_df2_with_groups_noNA$disdif_bins)



disp_df2_with_groups_medianexp <- disp_df2_with_groups %>% filter(exp_bin %in% minexbins$exp_bin)

disp_df2_with_groups$trimmed10maxfc_bins <- factor(disp_df2_with_groups$trimmed10maxfc_bins, levels = paste0("trimmed10maxfc_bin_", 1:10))
disp_df2_with_groups_rmnongroup <- disp_df2_with_groups %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))



sort(unique(disp_df2_with_groups$trimmed10maxfc_bins))

ggplot(disp_df2_with_groups, aes(x=trimmed10maxfc_bins, y=disdiff))+geom_boxplot()
ggplot(disp_df2_with_groups, aes(x=disdiff))+geom_histogram()

ggplot(disp_df2_with_groups, aes(x = baseMean, y = dispGeneEst, colour = gene_set)) +
  geom_point(size = 0.4, alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts", y = "Dispersion") +
  theme_bw()

ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = dispGeneEst, colour = gene_set)) +
  geom_point(size = 0.4, alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts", y = "Dispersion") +
  theme_bw()

ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = dispersion, colour = gene_set)) +
  geom_point(size = 0.6, alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts", y = "Dispersion") +
  theme_bw()

ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = dispFit, colour = gene_set)) +
  geom_point(size = 0.6, alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts", y = "Dispersion") +
  theme_bw()


ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = dispersion, colour = gene_set)) +
  geom_point(alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts", y = "Dispersion") +
  theme_bw()


ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = disdiff, colour = gene_set)) +
  geom_point(alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts") +
  theme_bw()


ggplot(disp_df2_with_groups_rmnongroup, aes(x = baseMean, y = disdiff, colour = gene_set)) +
  geom_point(alpha = 0.6) +
  scale_x_log10() +
  scale_y_log10() +
  labs(x = "Mean of normalized counts") +
  theme_bw()



ggplot(disp_df2_with_groups, aes(x=trimmed10maxfc_bins, y=disdiff))+geom_boxplot()
ggplot(disp_df2_with_groups,
       aes(x = trimmed10maxfc_bins, y = disdiff)) +
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))


ggplot(disp_df2_with_groups,
       aes(x = trimmed10maxfc_bins, y = disdiff)) +
  geom_boxplot() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))+coord_cartesian(ylim=c(-2,2))+facet_grid(vars(exp_bin))


whichexpbin = 7
disp_df2_with_groups_onebin <- disp_df2_with_groups %>% filter(exp_bin==whichexpbin)


ggplot(disp_df2_with_groups_onebin,
       aes(x = trimmed10maxfc_bins, y = disdiff))+geom_boxplot(width=0.1)+geom_jitter()+
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))+coord_cartesian(ylim=c(-1,1))

ggplot(disp_df2_with_groups_onebin,aes(x = log(trimmed10maxfc), y = disdiff)) +geom_point()+theme(axis.text.x = element_text(angle = 90, hjust = 0.5))+coord_cartesian(ylim=c(-1,1))

ggplot(disp_df2_with_groups_medianexp,aes(x = log(trimmed10maxfc), y = disdiff )) +geom_bin_2d(bins = 60)+theme(axis.text.x = element_text(angle = 90, hjust = 0.5))+facet_grid(vars(exp_bin))
  
  
  
ggplot(disp_df2_with_groups_medianexp, aes(y = trimmed10maxfc_bins, x = disdiff)) + geom_density_ridges()+coord_cartesian(xlim=c(-2,2))
  
ggplot(
  disp_df2_with_groups_medianexp,
  aes(x = log(trimmed10maxfc), y = disdiff)
) +
  geom_hex() +   # control hex resolution
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5)) +
  facet_grid(vars(exp_bin))+coord_cartesian(ylim=c(-20,20))
  


ggplot(
  disp_df2_with_groups_noNA,
  aes(x = disdif_bins, y = log(trimmed10maxfc))
) +
  geom_boxplot() +   # control hex resolution
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5)) +
  facet_grid(vars(exp_bin))+coord_cartesian(ylim=c(-10,10))

ggplot(
  disp_df2_with_groups_noNA,
  aes(x = disdif_bins, y = log(trimmed10maxfc))
) +
  geom_boxplot() +   # control hex resolution
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5)) 


ggplot(
  disp_df2_with_groups_noNA,
  aes(
    x = disdif_bins,
    y = log(trimmed10maxfc),
    fill = ifelse(
      disdif_bins == 21, "white",
      ifelse(disdif_bins < 21, "blue", "red")
    )
  )
) +
  geom_boxplot() +
  scale_fill_identity() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))


disp_df2_with_groups_noNA$bin_num <-
  as.numeric(as.character(disdif_bins))

disp_df2_with_groups_noNA$disdif_bins <- ifelse(disp_df2_with_groups_noNA$disdif_bins < 21, "blue", "red",
  ifelse(
    disp_df2_with_groups_noNA$disdif_bins == 21, "white",
    )
  )

ggplot(
  disp_df2_with_groups_noNA,
  aes(
    x = disdif_bins,
    y = log(trimmed10maxfc),
    fill = bin_col
  )
) +
  geom_boxplot() +
  scale_fill_identity() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))


ggplot(
  disp_df2_with_groups_noNA,
  aes(
    x = disdif_bins,
    y = log(trimmed10maxfc),
    fill = bin_col
  )
) +
  geom_boxplot() +
  scale_fill_identity() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))


ggplot(
  disp_df2_with_groups_noNA,
  aes(
    x = disdif_bins,
    y = log(trimmed10maxfc),
    fill = bin_col
  )
) +
  geom_boxplot() +
  scale_fill_identity() +
  theme(axis.text.x = element_text(angle = 90, hjust = 0.5))


disp_df2_with_groups_sigonly <- disp_df2_with_groups %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))
disp_df2_with_groups_sigonly$ICR <- disp_df2_with_groups_sigonly$X75th_percentile.75.-disp_df2_with_groups_sigonly$X25th_percentile.25.
ggplot(
  disp_df2_with_groups_sigonly,
  aes(x = log(median), y = ICR)
) +
  geom_hex() +
  facet_grid(vars(gene_set))

disp_df2_with_groups_sigonly$exp_bin <- factor(disp_df2_with_groups_sigonly$exp_bin )
ggplot(
  disp_df2_with_groups_sigonly,
  aes(x =exp_bin , y = ICR, color=gene_set)
) +
  geom_boxplot() +facet_grid()+coord_cartesian(ylim=c(0,10))



row_vars  <- apply(norm_ptsd_counts, 1, var) 
row_vars <- as.data.frame(row_vars)
row_vars$geneid <- row.names(row_vars)
row_vars$ensmbl_noversion <- sub("\\.\\d+$", "", row_vars$geneid)


disp_df2_with_groups_sigonly<- merge(disp_df2_with_groups_sigonly,row_vars , by="ensmbl_noversion")


ggplot(
  disp_df2_with_groups_sigonly,
  aes(x =exp_bin , y = row_vars, color=gene_set)
) +
  geom_boxplot() +facet_grid()+coord_cartesian(ylim=c(0,500))


ggplot(
  disp_df2_with_groups_sigonly,
  aes(x =exp_bin , y = row_vars, color=gene_set)
) +
  geom_jitter() +facet_grid()+coord_cartesian(ylim=c(0,3000))+geom_boxplot()


ggplot(
  disp_df2_with_groups_sigonly,
  aes(x =exp_bin , y = row_vars, color=gene_set)
) +
  geom_jitter() +facet_grid()+coord_cartesian(ylim=c(0,100))+geom_boxplot()



table(disp_df2_with_groups_sigonly$exp_bin, disp_df2_with_groups_sigonly$gene_set)


### median expression of genes that go up and down
### split on NES and on logfc 

disp_df2_with_groups_area <- merge(disp_df2_with_groups, area_results_only_current, by.x="ensmbl_noversion", by.y="ensembl_clean")
disp_df2_with_groups_area_res <- merge(disp_df2_with_groups_area, beseq_results,  by.x="ensmbl_noversion", by.y="ensembl_clean")
disp_df2_with_groups_area_res$plotdeseqadjp = -1*log10(disp_df2_with_groups_area_res$padj)
disp_df2_with_groups_area_res$plotareaadjp = -1*log10(disp_df2_with_groups_area_res$p_value_BenjaminiHochberg)



disp_df2_with_groups_area_sigonly <- disp_df2_with_groups_area_res %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))

table(disp_df2_with_groups_area_sigonly$deseqpos)
table(disp_df2_with_groups_area_sigonly$NESpos)
table(disp_df2_with_groups_area_sigonly$gene_set, disp_df2_with_groups_area_sigonly$NESpos, disp_df2_with_groups_area_sigonly$deseqpos)


#clean_df <- as.data.frame(table(#
#disp_df2_with_groups_area_sigonly$gene_set, 
#  disp_df2_with_groups_area_sigonly$NESpos, 
#  disp_df2_with_groups_area_sigonly$deseqpos
#))
#colnames(clean_df) <- c("gene_set", "NESpos", "deseqpos", "Count")


ggplot(disp_df2_with_groups_area_sigonly, aes(x=log2FoldChange, y=plotdeseqadjp, color=gene_set))+geom_point()

ggplot(disp_df2_with_groups_area_res, aes(x=log2FoldChange, y=plotdeseqadjp, color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_res, aes(x=log2FoldChange, y=plotareaadjp, color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_res, aes(x=NES, y=plotdeseqadjp, color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_res, aes(x=NES, y=plotareaadjp, color=gene_set))+geom_point()+theme_bw()


ggplot(disp_df2_with_groups_area_res, aes(x=NES, y=plotareaadjp, color=gene_set))+geom_point()+theme_bw()+facet_grid(vars(gene_set))



ggplot(disp_df2_with_groups_area_res, aes(y=log2FoldChange, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_sigonly, aes(y=log2FoldChange, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_res, aes(y=NES, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_sigonly, aes(y=NES, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_res, aes(y=NES, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_res, aes(y=NES, x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=NES, x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))


ggplot(disp_df2_with_groups_area_res, aes(y=log2FoldChange, x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=log2FoldChange, x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))


ggplot(disp_df2_with_groups_area_res, aes(y=log(median), x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=log(median), x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_res, aes(y=log(trimmed10maxfc), x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=log(trimmed10maxfc), x=log(baseMean.x)))+geom_hex()+theme_bw()+facet_grid(vars(gene_set))


disp_df2_with_groups_area_res$logbasemean <- log(disp_df2_with_groups_area_res$baseMean.x)

logbasemeanbreaks <- c(-Inf,  1, 2, 3, 4, 5, 6, Inf)

disp_df2_with_groups_area_res$basemean_bin <- cut(
  disp_df2_with_groups_area_res$logbasemean,
  breaks = logbasemeanbreaks,
  include.lowest = TRUE,
  labels = c("lowest", "2","3","4","5","6", "highest")
)

table(disp_df2_with_groups_area_res$basemean_bin)

ggplot(disp_df2_with_groups_area_res, aes(y=log(trimmed10maxfc), x=gene_set, color=gene_set))+geom_violin()+geom_boxplot(width=0.2)+theme_bw()+facet_grid(vars(basemean_bin))

ggplot(disp_df2_with_groups_area_res, aes(y=log(trimmed10maxfc), x=gene_set, color=gene_set))+geom_violin()+geom_boxplot(width=0.2)+theme_bw()+facet_grid(vars(basemean_bin))+coord_cartesian(ylim=c(1,3))

ggplot(disp_df2_with_groups_area_res, aes(y=log(trimmed10maxfc), x=log2FoldChange, color=gene_set))+geom_point()+theme_bw()+facet_grid(vars(basemean_bin))


disp_df2_with_groups_area_res$dis_med_mean <- disp_df2_with_groups_area_res$median-disp_df2_with_groups_area_res$mean
disp_df2_with_groups_area_res$dis_med_meanovermedian <- (disp_df2_with_groups_area_res$median-disp_df2_with_groups_area_res$mean)/disp_df2_with_groups_area_res$median


disp_df2_with_groups_area_sigonly <- disp_df2_with_groups_area_res %>% filter(gene_set %in% c("AREA only", "beseq only", "overlap"))
disp_df2_with_groups_area_sigonly$NESpos =  disp_df2_with_groups_area_sigonly$NES>0
disp_df2_with_groups_area_sigonly$deseqpos <- disp_df2_with_groups_area_sigonly$log2FoldChange>0


ggplot(disp_df2_with_groups_area_sigonly, aes(y=log(trimmed10maxfc), x=log2FoldChange, color=gene_set))+geom_point()+theme_bw()+facet_grid(vars(basemean_bin))


ggplot(disp_df2_with_groups_area_sigonly, aes(y=dis_med_mean, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()+coord_cartesian(ylim=c(-5,5))
ggplot(disp_df2_with_groups_area_sigonly, aes(y=dis_med_meanovermedian, x=log(baseMean.x), color=gene_set))+geom_point()+theme_bw()+coord_cartesian(ylim=c(-5,1))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=dis_med_meanovermedian, x=gene_set))+geom_boxplot()+theme_bw()+facet_grid(vars(basemean_bin))+coord_cartesian(ylim=c(-0.5,0.1))

table(disp_df2_with_groups_area_sigonly$gene_set, disp_df2_with_groups_area_sigonly$basemean_bin)

ggplot(disp_df2_with_groups_area_sigonly, aes(y=lfcSE, x=gene_set, color=gene_set))+geom_violin()+geom_boxplot()+theme_bw()+facet_grid(vars(basemean_bin))+coord_cartesian(ylim=c(0.0,0.15))

ggplot(disp_df2_with_groups_area_sigonly, aes(y=lfcSE, x=log2FoldChange, color=gene_set, alpah=log(trimmed10maxfc)))+
  geom_point()+theme_bw()+facet_grid(vars(basemean_bin))+
  scale_size_continuous(range  = c(0.5, 3))+coord_cartesian(ylim=c(0.0,0.10))+facet_grid(vars(basemean_bin))+Map a variable to alpha in aes() and then limit its range:
  
  r
ggplot(disp_df2_with_groups_area_sigonly,
       aes(x = log2FoldChange,
           y = lfcSE,
           color = gene_set,
           size  = log(median),
           alpha = log(trimmed10maxfc))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 3)) +
  scale_alpha_continuous(range = c(0.2, 1))


ggplot(disp_df2_with_groups_area_sigonly,
       aes(x = log(baseMean.x),
           y = log2FoldChange,
           color = gene_set,
           size  = lfcSE,
           alpha = log(trimmed10maxfc))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 3)) +
  scale_alpha_continuous(range = c(0.2, 1))

    

ggplot(disp_df2_with_groups_area_sigonly,
       aes(x = log(trimmed10maxfc),
           y = lfcSE,
           color = gene_set, size=log2FoldChange)) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 3)) +
  scale_alpha_continuous(range = c(0.2, 1))+facet_grid(vars(basemean_bin))

ggplot(disp_df2_with_groups_area_sigonly,
       aes(x = log(trimmed10maxfc),
           y = lfcSE,
           color = gene_set, size=log(baseMean.x))) +
  geom_point() +
  scale_size_continuous(range = c(0.5, 3)) +
  scale_alpha_continuous(range = c(0.2, 1))

ggplot(disp_df2_with_groups_area_sigonly,aes(y = log(trimmed10maxfc), x= gene_set,color = lfcSE)) +
  geom_violin() + geom_boxplot(width=0.1)+geom_jitter()

ggtern(disp_df2_with_groups_area_sigonly, aes(x=lfcSE, y=log(baseMean.x), z=log2FoldChange, color=gene_set)) + geom_point()

disp_df2_with_groups_area_sigonly$up <- disp_df2_with_groups_area_sigonly$NES>0

disp_df2_with_groups_area_sigonly$abs_log2FoldChange <- abs(disp_df2_with_groups_area_sigonly$log2FoldChange)
disp_df2_with_groups_area_sigonly_up <- disp_df2_with_groups_area_sigonly %>% filter(NES>0)
disp_df2_with_groups_area_sigonly_down <- disp_df2_with_groups_area_sigonly %>% filter(NES<0)


ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = lfcSE,
           x = gene_set, color=log(trimmed10maxfc))) +
  geom_violin() +
  geom_jitter(alpha=0.5,aes(size=abs_log2FoldChange))+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient(
    low  = "orange",  # small lfcSE → very light
    high = "black"       # large lfcSE → dark
  ) +
  theme_bw()+facet_grid(vars(up))+scale_size_continuous(range  = c(0.1, 3))


ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = lfcSE,
           x = gene_set, color=abs_log2FoldChange)) +
  geom_violin() +
  geom_jitter(alpha=0.5,aes(size=log(trimmed10maxfc)))+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient(
    low  = "red",  # small lfcSE → very light
    high = "grey"       # large lfcSE → dark
  ) +
  theme_bw()+facet_grid(vars(up))+scale_size_continuous(range  = c(0.1, 7))

disp_df2_with_groups_area_res$abs_log2FoldChange <- abs(disp_df2_with_groups_area_res$log2FoldChange)
disp_df2_with_groups_area_res$up <- disp_df2_with_groups_area_res$NES>0

disp_df2_with_groups_area_res_notsig <- disp_df2_with_groups_area_res %>% filter(!gene_set %in% c("AREA only", "beseq only", "overlap"))

ggplot(disp_df2_with_groups_area_res,
       aes(y = lfcSE,
           color = gene_set, x=abs_log2FoldChange)) + geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(xlim=c(0,1), ylim=c(0,0.5))
  
disp_df2_with_groups_area_sigonly <- disp_df2_with_groups_area_sigonly %>%
  mutate(up = factor(up, levels = c(TRUE, FALSE)))

disp_df2_with_groups_area_res_notsig <- disp_df2_with_groups_area_res_notsig %>%
  mutate(up = factor(up, levels = c(TRUE, FALSE)))

ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = lfcSE,
           color = gene_set, x=abs_log2FoldChange)) +
  geom_hex(data=disp_df2_with_groups_area_res_notsig, aes(x=lfcSE, y=abs_log2FoldChange),binwidth = c(0.04, 0.04) )+
  geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+
  facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+
  coord_cartesian(xlim=c(0,1), ylim=c(0,0.5))+scale_fill_viridis_c(option = "B", direction = 1)  # bright yellow/blue


ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = log2FoldChange,
           color = gene_set, x=log(baseMean.x), size=lfcSE)) +
  geom_hex(data=disp_df2_with_groups_area_res_notsig, aes(x=log(baseMean.x), y=log2FoldChange),binwidth = c(0.04, 0.04) )+
  geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+
  theme_bw()+scale_fill_viridis_c(option = "B", direction = -1)  # bright yellow/blue

keepthis <- ggplot(disp_df2_with_groups_area_res,
       aes(y = log2FoldChange,
           color = gene_set, x=log(baseMean.x), size=lfcSE)) +
  geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+
  theme_bw()+ coord_cartesian(ylim=c(-1,1))

keepthis <- ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = log2FoldChange,
           color = gene_set, x=log(baseMean.x), size=lfcSE)) +
  geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+
  theme_bw()+ coord_cartesian(ylim=c(-1,1))


keepthis <- ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = log2FoldChange,
           color = gene_set, x=log(baseMean.x), size=log(trimmed10maxfc))) +
  geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+
  theme_bw()+ coord_cartesian(ylim=c(-1,1))


disp_df2_with_groups_area_sigonly$maxmin <- disp_df2_with_groups_area_sigonly$max/disp_df2_with_groups_area_sigonly$min
 
 
dodge <- position_dodge(width = 0.9)

ggplot(
  disp_df2_with_groups_area_sigonly,
  aes(x = gene_set,
      y = log(maxmin),
      color = gene_set)
) +
  geom_violin(position = dodge, width = 0.8, alpha = 0.4) +
  geom_boxplot(position = dodge, width = 0.2, alpha = 0.6) +
  geom_point(
    position = position_jitterdodge(
      dodge.width  = 0.9,
      jitter.width = 0.1
    ),
    alpha = 0.3
  ) +
  theme_bw()+facet_grid(cols=vars(basemean_bin))

ggplot(
  disp_df2_with_groups_area_sigonly,
  aes(x = gene_set,
      y = lfcSE,
      color = gene_set)
) +
  geom_violin(position = dodge, width = 0.8, alpha = 0.4) +
  geom_boxplot(position = dodge, width = 0.2, alpha = 0.6) +
  geom_point(
    position = position_jitterdodge(
      dodge.width  = 0.9,
      jitter.width = 0.1
    ),
    alpha = 0.3
  ) +
  theme_bw()+facet_grid(cols=vars(basemean_bin))

ggplot(
  disp_df2_with_groups_area_sigonly_up,
  aes(x = gene_set,
      y = log2FoldChange,
      color = gene_set)
) +
  geom_violin(position = dodge, width = 0.8, alpha = 0.4) +
  geom_boxplot(position = dodge, width = 0.2, alpha = 0.6) +
  geom_point(
    position = position_jitterdodge(
      dodge.width  = 0.9,
      jitter.width = 0.1
    ),
    alpha = 0.3
  ) +
  theme_bw()+facet_grid(cols=vars(basemean_bin))

ggplot(
  disp_df2_with_groups_area_sigonly_down,
  aes(x = gene_set,
      y = log2FoldChange,
      color = gene_set)
) +
  geom_violin(position = dodge, width = 0.8, alpha = 0.4) +
  geom_boxplot(position = dodge, width = 0.2, alpha = 0.6) +
  geom_point(
    position = position_jitterdodge(
      dodge.width  = 0.9,
      jitter.width = 0.1
    ),
    alpha = 0.3
  ) +
  theme_bw()+facet_grid(cols=vars(basemean_bin))


ggplot(
  disp_df2_with_groups_area_sigonly_down,
  aes(y = log(trimmed10maxfc),
      x = log2FoldChange,
      color = gene_set)
)+geom_point()+theme_bw()+coord_cartesian(xlim=c(0,0.75))+facet_grid(vars(basemean_bin))

ggplot(
  disp_df2_with_groups_area_sigonly_down,
  aes(y = log(trimmed10maxfc),
      x = log2FoldChange, 
      color=gene_set)
)+geom_point()+theme_bw()+coord_cartesian(xlim=c(0,0.5))+
  facet_grid(cols=vars(basemean_bin))

#I need to do a overlap stat for each gene... how?



ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = log(trimmed10maxfc),
           color = gene_set, x=abs_log2FoldChange)) + geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(xlim=c(0,1))

ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = log2FoldChange,
           color = gene_set, x=log(baseMean.x))) + geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(xlim=c(0,1))


ggplot(disp_df2_with_groups_area_res,
       aes(y = log(trimmed10maxfc),
           color = gene_set, x=abs_log2FoldChange)) + geom_point(alpha=0.5)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(xlim=c(0,1))


ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = lfcSE,color = gene_set, x=gene_set)) +geom_violin()+geom_boxplot(width=0.1)+geom_jitter(alpha=0.1)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(ylim=c(0,0.5))

ggplot(disp_df2_with_groups_area_sigonly,
       aes(y = abs_log2FoldChange,
           color = gene_set, x=gene_set)) +geom_violin()+geom_boxplot(width=0.1)+geom_jitter(alpha=0.1)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(ylim=c(0,0.5))

disp_df2_with_groups_area_res_no_inf <- disp_df2_with_groups_area_res %>% filter(!is.infinite(trimmed10maxfc))

ggplot(disp_df2_with_groups_area_res_no_inf,
       aes(y = lfcSE,color = gene_set, x=gene_set)) +geom_violin()+geom_boxplot(width=0.4)+geom_jitter(alpha=0.1)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(ylim=c(0,0.5))

ggplot(disp_df2_with_groups_area_res_no_inf,
       aes(y = abs_log2FoldChange,
           color = gene_set, x=gene_set)) +geom_violin()+geom_boxplot(width=0.1)+geom_jitter(alpha=0.1)+scale_size_continuous(range  = c(0.1, 3))+facet_grid(rows=vars(up), cols=vars(basemean_bin))+theme_bw()+coord_cartesian(ylim=c(0,0.5))


ggplot(disp_df2_with_groups_area_res,
       aes(y = lfcSE,
           x = gene_set, color=log(trimmed10maxfc))) +
  geom_violin() +
  geom_jitter(alpha=0.5,aes(size=abs_log2FoldChange))+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient(
    low  = "orange",  # small lfcSE → very light
    high = "black"       # large lfcSE → dark
  ) +
  theme_bw()

disp_no_inf <- disp_df2_with_groups_area_res[ 
  is.finite(disp_df2_with_groups_area_res$trimmed10maxfc), 
]
  
ggplot(disp_no_inf,
       aes(y = lfcSE,
           x = gene_set, color=log(trimmed10maxfc))) +
  geom_violin() +
  geom_jitter(alpha=0.5, aes(size=log(baseMean.x)))+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient2(
    low      = "purple",     # color for low values
    mid      = "red",    # color at the midpoint
    high     = "green",      # color for high values
    midpoint = 2.0,     # data value that should be 'mid'
    limits   = c(0.39, 3) 
  ) +scale_size_continuous(range  = c(0.1, 3))+
  theme_bw()+coord_cartesian(ylim=c(0,0.4))

ggplot(disp_df2_with_groups_area_sigonly_up, aes(x=log(baseMean.x), y=log2FoldChange, color=gene_set, size=lfcSE))+
  geom_point()+theme_bw()+scale_size_continuous(range  = c(0.1, 3))

ggplot(disp_df2_with_groups_area_sigonly_down, aes(x=log(baseMean.x), y=log2FoldChange, color=gene_set, size=lfcSE))+
  geom_point()+theme_bw()+scale_size_continuous(range  = c(0.1, 3))


ggplot(disp_df2_with_groups_area_res, aes(x=log(baseMean.x), y=log2FoldChange, color=gene_set, size=lfcSE))+
  geom_point()+theme_bw()+scale_size_continuous(range  = c(0.1, 3))

ggplot(disp_df2_with_groups_area_sigonly, aes(x=log(baseMean.x), y=log2FoldChange, color=gene_set, size=lfcSE))+
  geom_point()+theme_bw()+scale_size_continuous(range  = c(0.1, 3))

ggplot(disp_df2_with_groups_area_res, aes(x=log(baseMean.x), y=log2FoldChange, color=gene_set, size=lfcSE))+
  geom_point()+theme_bw()+scale_size_continuous(range  = c(1, 9))+coord_cartesian(xlim=c(5,5.5), ylim=c(0,0.25))


ggplot(disp_df2_with_groups_area_sigonly_up,
       aes(y = lfcSE,
           x = gene_set, color=abs_log2FoldChange)) +
  geom_violin() +
  geom_jitter(alpha=0.7)+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient(
    low    = "blue",
    high   = "red",
    limits = c(0,1),                 # numeric range for the scale
    breaks = c(log2(1), log2(1.1), log2(1.2), log2(1.3), log2(1.4), log2(1.5), log2(1.6), log2(1.7), log2(1.8), log2(1.9), log2(2)),     # tick positions on legend
    labels = c("1", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8", "1.9", "2")  # legend labels (optional)
  )  +
  theme_bw()

ggplot(disp_df2_with_groups_area_sigonly_down,
       aes(y = lfcSE,
           x = gene_set, color=abs_log2FoldChange)) +
  geom_violin() +
  geom_jitter(alpha=0.7)+
  geom_boxplot(width = 0.1, outlier.shape = NA) +
  scale_color_gradient(
    low    = "blue",
    high   = "red",
    limits = c(0,1),                 # numeric range for the scale
    breaks = c(log2(1), log2(1.1), log2(1.2), log2(1.3), log2(1.4), log2(1.5), log2(1.6), log2(1.7), log2(1.8), log2(1.9), log2(2)),     # tick positions on legend
    labels = c("1", "1.1", "1.2", "1.3", "1.4", "1.5", "1.6", "1.7", "1.8", "1.9", "2")  # legend labels (optional)
  )  +
  theme_bw()




ggplot(disp_df2_with_groups_area_sigonly, aes(y=lfcSE, x=log2FoldChange, color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_sigonly, 
       aes(x = basemean_bin, y = lfcSE, 
           fill = gene_set)) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.1, 
               position = position_dodge(width = 0.9),
               outlier.shape = NA) + 
  theme_bw()


disp_df2_with_groups_area_sigonly_areaoverlap <- disp_df2_with_groups_area_sigonly %>% filter(gene_set %in% c("AREA only", "overlap"))
ggplot(disp_df2_with_groups_area_sigonly_areaoverlap, 
       aes(y = log2FoldChange, x = log(baseMean.x), color=lfcSE, shape=gene_set))+geom_point()+theme_bw()

#overlap either has a higher log-fc or has a lower std error for the same expression level--- 
#problem is that is super hard to show, because both of those change with expression level

ggplot(disp_df2_with_groups_area_sigonly_areaoverlap, 
       aes(y = log2FoldChange, x = log(baseMean.x), size=lfcSE, color=gene_set))+
  geom_point()+theme_bw()+scale_size(
    range = c(0.1, 5)       # min & max point size (tune as you like)
  ) 


ggplot(disp_df2_with_groups_area_res, 
       aes(y = log2FoldChange, x = log(baseMean.x), size=lfcSE, color=gene_set))+
  geom_point()+theme_bw()+scale_size(
    range = c(0.1, 5)       # min & max point size (tune as you like)
  ) +coord_cartesian(xlim=c(2,2.1))


ggplot(disp_df2_with_groups_area_res, 
       aes(y = log2FoldChange, x = log(baseMean.x), size=lfcSE, color=gene_set))+
  geom_point()+theme_bw()+scale_size(
    range = c(0.1, 5)       # min & max point size (tune as you like)
  )

ggplot(disp_df2_with_groups_area_sigonly, 
       aes(y = log2FoldChange, x = log(baseMean.x), size=lfcSE, color=gene_set))+
  geom_point()+theme_bw()+scale_size(
    range = c(0.1, 5)       # min & max point size (tune as you like)
  )


ggplot(disp_df2_with_groups_area_sigonly, 
       aes(y = log2FoldChange, x = log(baseMean.x), size=lfcSE, color=gene_set))+
  geom_point()+theme_bw()+scale_size(
    range = c(0.1, 5)       # min & max point size (tune as you like)
  )+coord_cartesian(xlim=c(2,2.5))






# Apply to gene_subsets
gene_subsets$overlap <- sapply(gene_subsets$gene, calc_gene_overlap, merged_input = merged_input)

ggplot(gene_subsets, aes(x=gene_set, y=overlap))+geom_violin()+geom_boxplot(width=0.4)

gene_subsets_o <- gene_subsets %>% dplyr::select(gene, overlap)


disp_df2_with_groups_area_sigonly_mergeoverlap <- merge(disp_df2_with_groups_area_sigonly, gene_subsets_o, by.y="gene", by.x="ensmbl_noversion")


ggplot(disp_df2_with_groups_area_sigonly_mergeoverlap, aes(y=log(trimmed10maxfc), x=overlap, color=gene_set))+geom_point()+theme_bw()


ggplot(disp_df2_with_groups_area_sigonly_mergeoverlap, aes(y=lfcSE, x=overlap, color=gene_set))+geom_point()+theme_bw()

ggplot(disp_df2_with_groups_area_sigonly_mergeoverlap, aes(y=log2FoldChange, x=overlap, color=gene_set))+geom_point()+theme_bw()
