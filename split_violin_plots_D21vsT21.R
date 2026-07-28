###Split Violin Plots with Fold Change###
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(gghalves)
library(svglite)

# Read the data files
phenotype_data <- read.csv("~/ChrisO/PSEA/new_data/first400_comorbid_df.csv")
expression_data <- read.csv("~/ChrisO/PSEA/new_data/first400_express_values_df.csv")
gene_mapping <- gene_df

# Function to create a TRUE split (mirrored) violin plot
create_split_violin <- function(target_gene_name, phenotype_data, expression_data, gene_mapping) {
  
  # Find the gene_id for the target gene
  target_gene_row <- gene_mapping[gene_mapping$gene_name == target_gene_name, ]
  
  if (nrow(target_gene_row) == 0) {
    warning(paste("Gene", target_gene_name, "not found in mapping file"))
    return(NULL)
  } else if (nrow(target_gene_row) > 1) {
    cat("Multiple entries found for", target_gene_name, "- using first one\n")
    target_gene_id <- as.character(target_gene_row$gene_id[1])
  } else {
    target_gene_id <- as.character(target_gene_row$gene_id)
  }
  
  cat("Processing gene:", target_gene_name, "(", target_gene_id, ")\n")
  
  # Check if gene is in expression data
  if (!target_gene_id %in% colnames(expression_data)) {
    warning(paste("Gene ID", target_gene_id, "not found in expression data"))
    return(NULL)
  }
  
  # Get common individuals
  common_individuals <- intersect(phenotype_data$Patient, expression_data$Patient)
  
  # Filter datasets
  phenotype_filtered <- phenotype_data[phenotype_data$Patient %in% common_individuals, ]
  expression_filtered <- expression_data[expression_data$Patient %in% common_individuals, ]
  
  # Create plot data
  plot_data <- data.frame(
    Patient = expression_filtered$Patient,
    Expression = expression_filtered[[target_gene_id]],
    stringsAsFactors = FALSE
  )
  
  # Add condition
  plot_data$Condition <- NA
  for (i in 1:nrow(plot_data)) {
    patient_id <- plot_data$Patient[i]
    pheno_row <- which(phenotype_filtered$Patient == patient_id)
    if (length(pheno_row) == 1) {
      complete_t21 <- phenotype_filtered$complete_trisomy_21[pheno_row]
      down_syndrome <- phenotype_filtered$Down_syndrome[pheno_row]
      mosaic_trans_ds <- phenotype_filtered$mosaic_translocation_Down_syndrome[pheno_row]
      mosaic_t21 <- phenotype_filtered$mosaic_trisomy_21[pheno_row]
      trans_ds <- phenotype_filtered$translocation_Down_syndrome[pheno_row]
      
      if (complete_t21 == 1) {
        plot_data$Condition[i] <- "T21"
      } else if (down_syndrome == 1 | mosaic_trans_ds == 1 | mosaic_t21 == 1 | trans_ds == 1) {
        plot_data$Condition[i] <- "Other DS"
      } else {
        plot_data$Condition[i] <- "Typical"
      }
    }
  }
  
  # Filter and clean data
  plot_data <- plot_data %>%
    filter(!is.na(Expression) & !is.na(Condition)) %>%
    filter(Condition %in% c("T21", "Typical")) %>%
    mutate(Condition = factor(Condition, levels = c("Typical", "T21")))
  
  # Calculate summary statistics
  summary_stats <- plot_data %>%
    group_by(Condition) %>%
    summarise(
      count = length(Expression),
      mean_expr = mean(Expression, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Calculate fold change
  typical_mean <- summary_stats$mean_expr[summary_stats$Condition == "Typical"]
  t21_mean <- summary_stats$mean_expr[summary_stats$Condition == "T21"]
  fold_change <- t21_mean / typical_mean
  
  cat("Summary for", target_gene_name, ":\n")
  print(summary_stats)
  cat("Fold Change (T21/Typical):", round(fold_change, 2), "\n\n")
  
  # Create the split (mirrored half) violin plot
  p <- ggplot(plot_data, aes(x = 1, y = Expression, fill = Condition)) +
    # Left half violin (Typical) - flipped to left
    geom_half_violin(
      data = filter(plot_data, Condition == "Typical"),
      side = "l",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Right half violin (T21) - flipped to right
    geom_half_violin(
      data = filter(plot_data, Condition == "T21"),
      side = "r",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Add points for Typical (left side)
    geom_half_point(
      data = filter(plot_data, Condition == "Typical"),
      aes(color = Condition),
      side = "l",
      size = 1.4,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Add points for T21 (right side)
    geom_half_point(
      data = filter(plot_data, Condition == "T21"),
      aes(color = Condition),
      side = "r",
      size = 1.4,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Mean lines
    geom_segment(
      aes(x = 0.65, xend = 1, y = typical_mean, yend = typical_mean),
      color = "#742881",
      linewidth = 1
    ) +
    geom_segment(
      aes(x = 1, xend = 1.35, y = t21_mean, yend = t21_mean),
      color = "#1b7939",
      linewidth = 1
    ) +
    # Vertical line connecting means (moved to the right)
    geom_segment(
      aes(x = 1.53, xend = 1.53, y = typical_mean, yend = t21_mean),
      arrow = arrow(ends = "both", length = unit(0.15, "cm")),
      color = "black",
      linewidth = 0.5
    ) +
    # Mean value labels (changed to black)
    annotate("text",
             x = 0.6,
             y = typical_mean,
             label = sprintf("%.0f", typical_mean),
             hjust = 1,
             size = 3.5,
             fontface = "bold",
             color = "black") +
    annotate("text",
             x = 1.4,
             y = t21_mean,
             label = sprintf("%.0f", t21_mean),
             hjust = 0,
             size = 3.5,
             fontface = "bold",
             color = "black") +
    # Fold change annotation
    annotate("text",
             x = 1.6,
             y = (typical_mean + t21_mean) / 2,
             label = sprintf("%.0f/%.0f\n= %.2f FC", t21_mean, typical_mean, fold_change),
             hjust = 0,
             size = 3,
             fontface = "bold",
             color = "black",
             lineheight = 0.9) +
    scale_fill_manual(
      values = c("Typical" = "#742881", "T21" = "#1b7939"),
      name = "Condition"
    ) +
    scale_color_manual(
      values = c("Typical" = "#742881", "T21" = "#1b7939"),
      name = "Condition"
    ) +
    scale_x_continuous(
      limits = c(0.4, 2.2),
      breaks = 1,
      labels = ""
    ) +
    labs(
      title = target_gene_name,
      x = "",
      y = "Expression (Norm Counts)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title.y = element_text(size = 11, face = "bold"),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 10),
      legend.position = "bottom",
      legend.title = element_text(size = 10, face = "bold"),
      legend.text = element_text(size = 9),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(10, 40, 10, 10)
    )
  
  return(p)
}

# Specify multiple genes to plot
target_genes <- c("RUNX1", "IFNAR2", "BRWD1", "RCAN1") # "SAMSN1", "PSMG1", "MIR155HG", "ADAMTS1"

# Create and display individual plots
for (gene in target_genes) {
  cat("\n========================================\n")
  cat("Creating plot for:", gene, "\n")
  cat("========================================\n")
  
  p <- create_split_violin(gene, phenotype_data, expression_data, gene_mapping)
  
  if (!is.null(p)) {
    print(p)
    
    # Optional: Save each plot as .svg
    ggsave(paste0("/scratch/Users/ozeroff/ChrisO/AREA_paper_plots/svgs/split_violin_", gene, ".svg"), plot = p, width = 10, height = 8, units = "in")
  }
  
  cat("\n")
}
