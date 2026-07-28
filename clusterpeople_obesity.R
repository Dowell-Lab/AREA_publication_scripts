library(readr)
library(dplyr)
library(stringr)
library(purrr)
library(tibble)
library(ComplexHeatmap)
library(cluster)
library(ggplot2)
library(GenomicFeatures)

outdir <- "/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/riskheatmaps/"
allorcompleteT21onlyLE_completeT21df="allLE"
#allorcompleteT21onlyLE_completeT21df="completeT21onlyLE_alldf"
#allorcompleteT21onlyLE_completeT21df="completeT21onlyLE_completeT21df"
onecomorbid = "MONDO_obesity_disorder"
#onecomorbid = "MONDO_obstructive_sleep_apnea_syndrome"



disease_dir = paste0("/Shares/down/public/INLCUDE_2024/AREA_paper_2025/output_data/leadingedge/",allorcompleteT21onlyLE_completeT21df,"/",onecomorbid, "/")



load_disease_directory <- function(disease_dir) {
  files <- list.files(disease_dir, pattern = "__risk\\.csv$", full.names = TRUE)
  if (length(files) == 0) {
    stop(paste("No risk CSVs found in", disease_dir))
  }
  
  # Read the first file to get disease column
  first_df <- read_csv(files[1], show_col_types = FALSE)
  disease_col <- grep("^MONDO_", names(first_df), value = TRUE)[1]
  
  merged <- first_df %>%
    select(Participant, all_of(disease_col))
  
  # Load each risk file and extract risk column
  risk_list <- map(files, function(f) {
    df <- read_csv(f, show_col_types = FALSE)
    gene_id <- str_split(basename(f), "__", simplify = TRUE)[1]
    risk_col <- grep("__risk$", names(df), value = TRUE)[1]
    
    tmp <- df %>%
      select(Participant, all_of(risk_col)) %>%
      rename(!!gene_id := all_of(risk_col))
    tmp
  })
  
  # Merge all risk columns on Participant
  risk_df <- reduce(risk_list, full_join, by = "Participant")
  
  merged <- merged %>%
    inner_join(risk_df, by = "Participant") %>%
    mutate(across(all_of(disease_col), as.integer))
  
  risk_cols <- setdiff(names(merged), c("Participant", disease_col))
  mapping <- c("high" = 1, "low" = 0)
  
  merged <- merged %>%
    mutate(across(all_of(risk_cols),
                  ~ recode(.x, !!!mapping),
                  .names = "{.col}")) %>%
    mutate(across(all_of(risk_cols), as.integer)) %>%
    column_to_rownames("Participant")
  
  return(list(merged = merged, disease_col = disease_col))
}




a <- load_disease_directory(disease_dir)
risk_disease_df <- a$merged
onecomorbid <- a$disease_col

risk_df <- risk_disease_df %>%
  select(-all_of(onecomorbid))

comorbid_df <- risk_disease_df %>%
  select(all_of(onecomorbid))
  
simplewhich <- read.csv("/Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/simple_which_T21.csv")


simplewhich <- simplewhich %>% filter(Participant %in% rownames(risk_df))
rownames(simplewhich) <- simplewhich$Participant
simplewhich <- simplewhich %>% select(genotype)


geno_cols <- c(
  "D21"               = "#00A600",  # green
  "T21"               = "#B266FF",  # light purple
  "mosaic_T21"        = "#8C3EFF",  # medium purple
  "DS_T21"            = "#6619CC",  # darker purple
  "translocation_T21" = "#4B0082"   # darkest purple
)

bin_cols <- c("0" = "powderblue", "1" = "orange")
risk_cols <- c("0" = "whitesmoke", "1" = "red")


mat1 <- as.matrix(simplewhich)
mat2 <- as.matrix(comorbid_df)
mat3 <- as.matrix(risk_df)

common_rows <- rownames(mat1)

mat1 <- mat1[common_rows, , drop = FALSE]
mat2 <- mat2[common_rows, , drop = FALSE]
mat3 <- mat3[common_rows, , drop = FALSE]

#here
npatients_gene_risk <- colSums(mat3)
n_genes_per_person <- rowSums(mat3)
per_genes_per_person <- n_genes_per_person/ncol(mat3)

per_genes_per_persondf = as.data.frame(per_genes_per_person)

per_genes_per_persondf <- merge(
  per_genes_per_persondf,
  as.data.frame(mat2),
  by = "row.names",
  all.x = TRUE
)

per_genes_per_persondf[[onecomorbid]] <- as.factor(per_genes_per_persondf[[onecomorbid]])

p <- ggplot(per_genes_per_persondf, aes(y=per_genes_per_person, x=per_genes_per_persondf[[onecomorbid]] ))+geom_violin()+geom_jitter()+geom_boxplot(width=0.1)+
  theme_bw()+xlab(onecomorbid) +ylab("Percent of AREA genes in risk zone")

p



ggsave(
  filename = paste0(outdir, onecomorbid, "percent_of_genes_in_risk_zone.svg"), 
  plot = p, 
  width = 6, 
  height = 4, 
  units = "in"
)



ht1 = Heatmap(mat1, name = "genotype",  column_title = "genotype",
              width = unit(3, "cm"),   col = geno_cols)
ht2 = Heatmap(mat2, name = "disorder",  column_title = "disorder",
              width = unit(3, "cm"),col = bin_cols,show_row_names = FALSE,show_column_names = FALSE)
ht3 <- Heatmap(
  mat3,
  name = "risk_zone",
  column_title = "risk zone",col = bin_cols,show_row_names = FALSE,show_column_names = FALSE
)



ht_list = ht3 + ht1 + ht2 

draw(ht_list, main_heatmap = "risk_zone")



#trying to pick a k to split the plot
k.max <- 25  # adjust as needed
sil <- numeric(k.max)

wss <- sapply(1:k.max, function(k) {
  kmeans(mat3, centers = k, nstart = 25)$tot.withinss
})

#elpow plot to pick k
plot(1:k.max, wss,
     type = "b", pch = 19, frame = FALSE,
     xlab = "Number of clusters K",
     ylab = "Total within-clusters sum of squares")



for (k in 2:k.max) {
  km <- kmeans(mat3, centers = k, nstart = 25)
  ss <- silhouette(km$cluster, dist(mat3))
  sil[k] <- mean(ss[, 3])
}

plot(2:k.max, sil[2:k.max],
     type = "b", pch = 19, frame = FALSE,
     xlab = "Number of clusters k",
     ylab = "Average silhouette width")
abline(v = which.max(sil), lty = 2)



#gap <- clusGap(mat3, FUN = kmeans, nstart = 25, K.max = 10, B = 50)

#plot(gap, frame = FALSE, xlab = "Number of clusters k")


#### replot with k set to split people into groups

k <- 7                           # choose number of clusters, 7 or 12 for obesity based on plots above 
km <- kmeans(mat3, centers = k)
str(km$cluster)                   # cluster ID per row

kmdf = as.data.frame(km$cluster)
colnames(kmdf) <- c("Cluster")

row_clust <- factor(km$cluster)

kmdf <- merge(kmdf, comorbid_df, by = "row.names", all = TRUE)

#write.csv(kmdf, paste0(outdir, onecomorbid, "cluster_per_person.csv"))

kmdf = read.csv(paste0(outdir, onecomorbid, "cluster_per_person.csv"), row.names = 1)
row_clust <- factor(km$cluster)

simplewhich2 <- simplewhich

simplewhich2$Row.names <- row.names(simplewhich2)

kmdf <- merge(kmdf, simplewhich2, by = "Row.names")

#show_column_dend = FALSE
df_frac <- kmdf %>%
  group_by(Cluster) %>%
  summarise(
    frac_equal_1 = mean(.data[[onecomorbid]] == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(frac_equal_1) 

#write.csv(df_frac, paste0(outdir, onecomorbid, "frac_people_with.csv"))

cluster_order <- df_frac %>%
  arrange(frac_equal_1) %>%
  pull(Cluster)

kmdf$Cluster <- factor(kmdf$Cluster, levels = cluster_order)

mat1 <- as.matrix(simplewhich)
mat2 <- as.matrix(comorbid_df)
mat3 <- as.matrix(risk_df)


common_rows <- kmdf$Row.names

mat1 <- mat1[common_rows, , drop = FALSE]
mat2 <- mat2[common_rows, , drop = FALSE]
mat3 <- mat3[common_rows, , drop = FALSE]


ht3 <- Heatmap(
  mat3,
  name = "risk_zone",
  column_title = "risk zone",
  col = risk_cols,
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_column_dend = FALSE,
  row_split = kmdf$Cluster,
  row_dend_side = "right"
)

ht1 <- Heatmap(
  mat1,
  name = "genotype",
  column_title = "genotype",
  width = unit(1.5, "cm"),
  col = geno_cols,
  show_row_dend = FALSE,
  show_row_names = FALSE
)

ht2 <- Heatmap(
  mat2,
  name = "disorder",
  column_title = "disorder",
  col = bin_cols,
  width = unit(1.5, "cm"),
  show_row_names = FALSE,
  show_row_dend = FALSE
)

ht_list <- ht3 + ht1 + ht2

draw(
  ht_list,
  main_heatmap = "risk_zone",
  ht_gap = unit(4, "mm"),
  auto_adjust = FALSE,
  row_sub_title_side = "right",
)

svg(paste0(outdir, onecomorbid, "risk_heatmap.svg"), width = 8, height = 6)  # adjust size (in inches)
draw(ht_list, main_heatmap = "risk_zone")
dev.off()


kmdf %>% filter(Cluster==5) %>%
  group_by(MONDO_obesity_disorder, genotype) %>% 
  summarise(count = n()) 

kmdf %>% filter(Cluster==5) %>%
  group_by(genotype) %>% 
  summarise(count = n()) 
