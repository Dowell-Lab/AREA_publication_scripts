##AREA Figure 1e code##

library(ggplot2)
library(dplyr)
library(tidyr)
library(gridExtra)
library(paletteer)

# Read the data files
phenotype_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_comorbid_df.csv")
expression_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_express_values_chr21_df.csv") #just chr21
#expression_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_express_values_df.csv") #include all genes, takes a bit
gene_df  #df with genenames

#Convert gene IDs to gene names in expression_data
#from gene_id to gene_name
gene_mapping <- setNames(as.character(gene_df$gene_name), as.character(gene_df$gene_id))

# Get current column names (excluding Patient column)
current_cols <- names(expression_data)
gene_cols <- setdiff(current_cols, "Patient")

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


##merge the dataframes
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

###ANALYSIS FILTER OPTIONS###
# Set analysis_type to either "everyone" or "complete_trisomy_21_only"
analysis_type <- "complete_trisomy_21_only"  # Change to "complete_trisomy_21_only" oe "everyone"

if (analysis_type == "everyone") {
  # Include Complete Trisomy 21 vs Typical (excluding other Down syndrome types)
  merged_data <- merged_data[merged_data$condition_category %in% c("complete_trisomy_21", "typical"), ]
  cat("Analysis: Everyone (Complete Trisomy 21 + Typical)\n")
  cat("Filtered to", nrow(merged_data), "patients\n")
  cat("Complete Trisomy 21:", sum(merged_data$condition_category == "complete_trisomy_21"), "patients\n")
  cat("Typical:", sum(merged_data$condition_category == "typical"), "patients\n")
  # Color scheme for everyone
  bar_fill_color <- "#48515D"
  bar_outline_color <- "#ff9b4f"
} else if (analysis_type == "complete_trisomy_21_only") {
  # Filter to only Complete Trisomy 21 patients
  merged_data <- merged_data[merged_data$condition_category == "complete_trisomy_21", ]
  cat("Analysis: Complete Trisomy 21 patients only\n")
  cat("Filtered to", nrow(merged_data), "patients\n")
  # Color scheme for T21 only
  bar_fill_color <- "#1b7939"
  bar_outline_color <- "#ff9b4f"
} else {
  stop("analysis_type must be either 'everyone' or 'complete_trisomy_21_only'")
}

target_gene <- "BRWD1" ####### Change this to your gene of interest#DYRK1A,RCAN1,SLC5A3,MIR155HG
target_phenotype <- "skeletal_system_disorder" #congenital_heart_disease, obstructive_sleep_apnea_syndrome,pulmonary_hypertension
std_dev_threshold <- 2  # Standard deviations for defining outliers

#####Important: Set to "high" for high expression analysis, "low" for low expression analysis
expression_direction <- "high"  # Change to "low" for genes with low expression outside range

# Check if the target gene and phenotype exist in the data
if (!target_gene %in% names(merged_data)) {
  stop(paste("Gene", target_gene, "not found in data. Available genes:", 
             paste(head(setdiff(names(merged_data), c("Patient", names(phenotype_data))), 10), collapse = ", ")))
}
if (!target_phenotype %in% names(merged_data)) {
  stop(paste("Phenotype", target_phenotype, "not found in data. Available phenotypes:", 
             paste(setdiff(names(phenotype_data), "Patient"), collapse = ", ")))
}

# Calculate mean and standard deviation - always from typical patients as reference
if (analysis_type == "everyone") {
  # Use typical patients as reference when analyzing everyone
  typical_expression <- merged_data[merged_data$condition_category == "typical", target_gene]
  reference_population <- "Typical patients"
} else {
  # When analyzing T21 only, we still need a reference - use all available typical patients
  # This requires getting typical patients from the original unfiltered data
  original_merged <- merge(phenotype_data, expression_data, by = "Patient")
  # Recreate condition categories for original data
  original_merged$condition_category <- NA
  for (i in 1:nrow(original_merged)) {
    complete_t21 <- original_merged$complete_trisomy_21[i]
    down_syndrome <- original_merged$Down_syndrome[i]
    mosaic_trans_ds <- original_merged$mosaic_translocation_Down_syndrome[i]
    mosaic_t21 <- original_merged$mosaic_trisomy_21[i]
    trans_ds <- original_merged$translocation_Down_syndrome[i]
    
    if (complete_t21 == 1) {
      original_merged$condition_category[i] <- "complete_trisomy_21"
    } else if (down_syndrome == 1 | mosaic_trans_ds == 1 | mosaic_t21 == 1 | trans_ds == 1) {
      original_merged$condition_category[i] <- "other_down_syndrome"
    } else {
      original_merged$condition_category[i] <- "typical"
    }
  }
  typical_expression <- original_merged[original_merged$condition_category == "typical", target_gene]
  reference_population <- "Typical patients (reference)"
}

gene_mean <- mean(typical_expression, na.rm = TRUE)
gene_sd <- sd(typical_expression, na.rm = TRUE)

cat("Reference population:", reference_population, "\n")
cat("Gene:", target_gene, "\n")
cat("Expression direction:", expression_direction, "\n")
cat("Mean expression (typical):", round(gene_mean, 2), "\n")
cat("Standard deviation (typical):", round(gene_sd, 2), "\n")

# Define thresholds based on direction using standard deviations from typical population
gene_expression <- merged_data[[target_gene]]
if (expression_direction == "high") {
  threshold <- gene_mean + (std_dev_threshold * gene_sd)
  threshold_label <- paste0("typical mean +", std_dev_threshold, "SD")
  outside_condition <- gene_expression > threshold
  outside_label <- "High"
  normal_label <- "Normal"
  comparison_symbol <- ">"
} else if (expression_direction == "low") {
  threshold <- gene_mean - (std_dev_threshold * gene_sd)
  threshold_label <- paste0("typical mean -", std_dev_threshold, "SD")
  outside_condition <- gene_expression < threshold
  outside_label <- "Low"
  normal_label <- "Normal"
  comparison_symbol <- "<"
} else {
  stop("expression_direction must be either 'high' or 'low'")
}

cat(paste0(stringr::str_to_title(outside_label), " expression threshold (", threshold_label, "):"), round(threshold, 2), "\n")
cat("Number of patients in", outside_label, "group:", sum(outside_condition, na.rm = TRUE), "\n")

# Create expression indicator
merged_data$expression_category <- ifelse(outside_condition, 
                                          paste0(outside_label, " ", target_gene, "\n(", comparison_symbol, std_dev_threshold, " SD from typical)"), 
                                          paste0(normal_label, " ", target_gene, "\n(within ", std_dev_threshold, " SD of typical)"))

# Create phenotype labels
merged_data$phenotype_status <- ifelse(merged_data[[target_phenotype]] == 1, 
                                       paste0("Has ", target_phenotype), 
                                       paste0("No ", target_phenotype))

# Create summary table for plotting using base R approach
contingency_raw <- table(merged_data$expression_category, merged_data$phenotype_status)

# Calculate percentages within each expression group
expression_totals <- rowSums(contingency_raw)
phenotype_counts <- contingency_raw[, paste0("Has ", target_phenotype)]
percentages <- (phenotype_counts / expression_totals) * 100

# Create data frame for plotting with both percentages and sample sizes
plot_data <- data.frame(
  expression_group = names(percentages),
  percentage = as.numeric(percentages),
  n_with_phenotype = as.numeric(phenotype_counts),
  n_total = as.numeric(expression_totals)
)

# Clean up phenotype name for display
display_phenotype <- gsub("_", " ", target_phenotype)

# Print summary table
cat("\nSummary Table:\n")
print(plot_data)

# Create percentage bar plot with unified color scheme
gene_phenotype_plot <- ggplot(plot_data, aes(x = expression_group, y = percentage)) +
  geom_bar(stat = "identity", alpha = 0.8, 
           color = bar_outline_color, linewidth = 1,
           fill = bar_fill_color) +
  geom_text(aes(label = paste0(round(percentage, 1), "%\n(", n_with_phenotype, "/", n_total, ")")), 
            vjust = -0.5, size = 4, fontface = "bold") +
  labs(
    title = paste0("Prevalence of ", display_phenotype, "\nby ", target_gene, " expression level"),
    x = "",
    y = paste0("Percent patients with ", display_phenotype)
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    axis.text.x = element_text(size = 11),
    axis.title = element_text(size = 12),
    legend.position = "none"
  ) +
  scale_x_discrete(labels = function(x) gsub("\\n", " ", x)) +
  scale_y_continuous(limits = c(0, max(plot_data$percentage) * 1.2), 
                     labels = function(x) paste0(x, "%"))

# Display the plot
print(gene_phenotype_plot)

#save plot svg
ggsave(filename = "/scratch/Users/ozeroff/ChrisO/AREA_paper_plots/svgs/figure_1e_boxplot.svg", plot = gene_phenotype_plot, width = 10, height = 10, units = "in")
