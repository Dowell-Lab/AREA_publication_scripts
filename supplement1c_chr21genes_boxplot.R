######Box plot for average fold change between t21 and typical#####
library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)


expression_data <- read.csv("~/ChrisO/PSEA/new_data/first400_express_values_chr21_df.csv") #just chr21

# (Step 0) Convert gene IDs to gene names in expression_data
#Create a mapping from gene_id to gene_name
gene_mapping <- setNames(as.character(gene_df$gene_name), as.character(gene_df$gene_id))

# Get current column names (excluding Patient column)
current_cols <- names(expression_data)
gene_cols <- setdiff(current_cols, "Patient")

# Convert gene IDs to gene names

#Convert gene IDs to gene names, keeping original if no match found
new_col_names <- current_cols
for(i in 1:length(current_cols)) {
  if(current_cols[i] != "Patient" && current_cols[i] %in% names(gene_mapping)) {
    new_col_names[i] <- gene_mapping[current_cols[i]]
  }
  # If not in mapping, keep the original column name
}

# Apply new column names and make them unique to handle duplicates
names(expression_data) <- make.unique(new_col_names)

# Check how many gene IDs were successfully converted
converted_count <- sum(gene_cols %in% names(gene_mapping))
cat("Successfully converted", converted_count, "out of", length(gene_cols), "gene IDs to gene names\n")

merged_data <- merge(phenotype_data, expression_data, by = "Patient")

# Create condition categories
merged_data$condition_category <- NA
for (i in 1:nrow(merged_data)) {
  # Check for complete trisomy 21
  complete_t21 <- merged_data$complete_trisomy_21[i]
  # Check for other Down syndrome types
  down_syndrome <- merged_data$Down_syndrome[i]
  mosaic_trans_ds <- merged_data$mosaic_translocation_Down_syndrome[i]
  mosaic_t21 <- merged_data$mosaic_trisomy_21[i]
  trans_ds <- merged_data$translocation_Down_syndrome[i]
  
  if (complete_t21 == 1) {
    merged_data$condition_category[i] <- "complete_trisomy_21"
  } else if (down_syndrome == 1 | mosaic_trans_ds == 1 | mosaic_t21 == 1 | trans_ds == 1) {
    merged_data$condition_category[i] <- "other_down_syndrome"
  } else {
    merged_data$condition_category[i] <- "typical"
  }
}

#filter out genes with no expression
#getgenecolumns
gene_columns <- setdiff(names(expression_data), "Patient")
#get genes that have non-zero expression in at least one patient
non_zero_genes <- gene_columns[sapply(gene_columns, function(gene) sum(merged_data[[gene]]) > 0)]
cat("After removing zero-expression genes:", length(non_zero_genes), "out of", length(gene_columns), "\n")

#separate into complete trisomy 21 and typicals (excluding all Down syndrome types)
complete_t21_group <- merged_data[merged_data$condition_category == "complete_trisomy_21", ]
typical_group <- merged_data[merged_data$condition_category == "typical", ]
cat("Complete Trisomy 21 group:", nrow(complete_t21_group), "patients\n")
cat("Typical group:", nrow(typical_group), "patients\n")

##genes with TPM less than 1 basically blows this plots up, as expected if we remember the binned GTEX plot
#remove genes with less than 10 TPM
genes_to_keep <- c()
for(gene in non_zero_genes) {
  t21_mean <- mean(complete_t21_group[[gene]], na.rm = TRUE)
  typical_mean <- mean(typical_group[[gene]], na.rm = TRUE)
  
  # Keep gene if mean expression >= 10 TPM in either group
  if(t21_mean >= 10 || typical_mean >= 10) {
    genes_to_keep <- c(genes_to_keep, gene)
  }
}
cat("After filtering <10 TPM genes:", length(genes_to_keep), "genes kept\n")

#Calculate mean expression for each gene in each group
t21_means <- sapply(genes_to_keep, function(gene) mean(complete_t21_group[[gene]], na.rm = TRUE))
typical_means <- sapply(genes_to_keep, function(gene) mean(typical_group[[gene]], na.rm = TRUE))

#Calculate expression ratios (Complete T21/Typical)
##Add small pseudocount to avoid division by zero
pseudocount <- 1e-6
ratios <- (t21_means + pseudocount) / (typical_means + pseudocount)

#Remove any infinite or NaN ratios (just in case, didn't find any)
ratios <- ratios[is.finite(ratios)]
cat("Final number of genes for analysis:", length(ratios), "\n")

#Prepare data for ggplot
ratio_df <- data.frame(
  gene = names(ratios),
  ratio = as.numeric(ratios)
)

# Define genes of interest to label
genes_of_interest <- c("RCAN1", "RUNX1", "IFNAR2", "DYRK1A")  # Add your genes here

boxplot <- ggplot(ratio_df, aes(x = "", y = ratio)) +
  geom_boxplot(fill = "#48515D", alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5, color = "#48515D") +
  geom_point(data = subset(ratio_df, gene %in% genes_of_interest),
             position = position_jitter(width = 0.2, seed = 42),
             size = 3, color = "black", alpha = 0.8, stroke = 1.5, shape = 21, fill = "#48515D") +
  geom_text(data = subset(ratio_df, gene %in% genes_of_interest), 
            aes(label = gene), 
            position = position_jitter(width = 0.2, seed = 42),
            hjust = -0.1, size = 3, fontface ="bold", color = "black") +
  geom_hline(yintercept = 1.0, color = "lightgrey", linetype = "solid", alpha = 0.5) +
  labs(
    title = "Chromosome 21 Gene Expression Fold Changes",
    y = "Expression Fold Change (Down syndrome/Typical)",
    x = ""
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5)
  ) +
  annotate("text", x = 1.3, y = max(ratios) * 0.7,
           label = paste0("Median: ", round(median(ratios), 3), "\n",
                          "Mean: ", round(mean(ratios), 3), "\n",
                          "Normalized Counts > 10"),
           hjust = 0, vjust = 1,
           size = 3.5,
           color = "black")
print(boxplot)
