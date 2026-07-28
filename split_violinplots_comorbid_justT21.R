####split violin plots for just T21####
##Split Violin Plots with Fold Change -- Comorbidities, figure 3###
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(gghalves)

# Read the data files
phenotype_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/T21_comorbid_df.csv")
expression_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/T21express_values_df.csv")
gene_mapping <- gene_df
###with fold change###
# Function to create a TRUE split (mirrored) violin plot for comorbidity
create_split_violin_comorbidity <- function(target_gene_name, comorbid, phenotype_data, expression_data, gene_mapping) {
  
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
  
  # Add comorbidity condition
  plot_data$Condition <- NA
  for (i in 1:nrow(plot_data)) {
    patient_id <- plot_data$Patient[i]
    pheno_row <- which(phenotype_filtered$Patient == patient_id)
    if (length(pheno_row) == 1) {
      comorbid_status <- phenotype_filtered[[comorbid]][pheno_row]
      
      if (comorbid_status == 1) {
        plot_data$Condition[i] <- "With Comorbidity"
      } else {
        plot_data$Condition[i] <- "No Comorbidity"
      }
    }
  }
  
  # Filter and clean data
  plot_data <- plot_data %>%
    filter(!is.na(Expression) & !is.na(Condition)) %>%
    mutate(Condition = factor(Condition, levels = c("No Comorbidity", "With Comorbidity")))
  
  # Calculate summary statistics
  summary_stats <- plot_data %>%
    group_by(Condition) %>%
    summarise(
      count = length(Expression),
      mean_expr = mean(Expression, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Calculate fold change
  no_comorbid_mean <- summary_stats$mean_expr[summary_stats$Condition == "No Comorbidity"]
  with_comorbid_mean <- summary_stats$mean_expr[summary_stats$Condition == "With Comorbidity"]
  fold_change <- with_comorbid_mean / no_comorbid_mean
  
  cat("Summary for", target_gene_name, "in", comorbid, ":\n")
  print(summary_stats)
  cat("Fold Change (With/Without Comorbidity):", round(fold_change, 2), "\n\n")
  
  # Create the split (mirrored half) violin plot
  p <- ggplot(plot_data, aes(x = 1, y = Expression, fill = Condition)) +
    # Left half violin (No Comorbidity) - flipped to left
    geom_half_violin(
      data = filter(plot_data, Condition == "No Comorbidity"),
      side = "l",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Right half violin (With Comorbidity) - flipped to right
    geom_half_violin(
      data = filter(plot_data, Condition == "With Comorbidity"),
      side = "r",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Add points for No Comorbidity (left side)
    geom_half_point(
      data = filter(plot_data, Condition == "No Comorbidity"),
      aes(color = Condition),
      side = "l",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Add points for With Comorbidity (right side)
    geom_half_point(
      data = filter(plot_data, Condition == "With Comorbidity"),
      aes(color = Condition),
      side = "r",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Mean lines
    geom_segment(
      aes(x = 0.65, xend = 1, y = no_comorbid_mean, yend = no_comorbid_mean),
      color = "#1b7939",
      linewidth = 1
    ) +
    geom_segment(
      aes(x = 1, xend = 1.35, y = with_comorbid_mean, yend = with_comorbid_mean),
      color = "#FF9B4F",
      linewidth = 1
    ) +
    # Vertical line connecting means (moved to the right)
    geom_segment(
      aes(x = 1.53, xend = 1.53, y = no_comorbid_mean, yend = with_comorbid_mean),
      arrow = arrow(ends = "both", length = unit(0.15, "cm")),
      color = "black",
      linewidth = 0.5
    ) +
    # Mean value labels (changed to black)
    annotate("text",
             x = 0.6,
             y = no_comorbid_mean,
             label = sprintf("%.0f", no_comorbid_mean),
             hjust = 1,
             size = 3.5,
             fontface = "bold",
             color = "black") +
    annotate("text",
             x = 1.4,
             y = with_comorbid_mean,
             label = sprintf("%.0f", with_comorbid_mean),
             hjust = 0,
             size = 3.5,
             fontface = "bold",
             color = "black") +
    # Fold change annotation
    annotate("text",
             x = 1.6,
             y = (no_comorbid_mean + with_comorbid_mean) / 2,
             label = sprintf("%.0f/%.0f\n= %.2f FC", with_comorbid_mean, no_comorbid_mean, fold_change),
             hjust = 0,
             size = 3,
             fontface = "bold",
             color = "black",
             lineheight = 0.9) +
    scale_fill_manual(
      values = c("No Comorbidity" = "#1b7939", "With Comorbidity" = "#FF9B4F"), #FF9B4F #FF6F00FF
      name = "Condition"
    ) +
    scale_color_manual(
      values = c("No Comorbidity" = "#1b7939", "With Comorbidity" = "#FF9B4F"), #FF9B4F
      name = "Condition"
    ) +
    scale_x_continuous(
      limits = c(0.4, 2.2),
      breaks = 1,
      labels = ""
    ) +
    labs(
      title = paste(target_gene_name, "-", gsub("_", " ", comorbid)),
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

# Specify the comorbidity and genes to plot
comorbid <- "obstructive_sleep_apnea_syndrome"  # Change this to your comorbidity of interest, obesity_disorder
target_genes <- c("PLEKHM2","RXRB","CETN3","EEF1E1")  # Specify your genes here, Old genes: SAMSN1,ADAMTS1,PSMG1,MIR155HG   , "PLEKHM2","RXRB","CETN3","EEF1E1"

# Create and display individual plots
for (gene in target_genes) {
  cat("\n========================================\n")
  cat("Creating plot for:", gene, "with comorbidity:", comorbid, "\n")
  cat("========================================\n")
  
  p <- create_split_violin_comorbidity(gene, comorbid, phenotype_data, expression_data, gene_mapping)
  
  if (!is.null(p)) {
    print(p)
    
    # Optional: Save each plot individually
    ggsave(paste0("~/Ozeroff_scratch/ChrisO/AREA_paper_plots/svgs/3d_split_violin_T21_", gene, "_", comorbid, ".svg"), 
           plot = p, width = 10, height = 8, units = "in")
    # ggsave(paste0("split_violin_", gene, "_", comorbid, ".png"), p, width = 8, height = 6, dpi = 300)
  }
  
  cat("\n")
}
####without fold change###
# Function to create a TRUE split (mirrored) violin plot for comorbidity (without fold change)

create_split_violin_comorbidity_no_fc <- function(target_gene_name, comorbid, phenotype_data, expression_data, gene_mapping) {
  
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
  
  # Add comorbidity condition
  plot_data$Condition <- NA
  for (i in 1:nrow(plot_data)) {
    patient_id <- plot_data$Patient[i]
    pheno_row <- which(phenotype_filtered$Patient == patient_id)
    if (length(pheno_row) == 1) {
      comorbid_status <- phenotype_filtered[[comorbid]][pheno_row]
      
      if (comorbid_status == 1) {
        plot_data$Condition[i] <- "Obesity"
      } else {
        plot_data$Condition[i] <- "No Obesity"
      }
    }
  }
  
  # Filter and clean data
  plot_data <- plot_data %>%
    filter(!is.na(Expression) & !is.na(Condition)) %>%
    mutate(Condition = factor(Condition, levels = c("No Obesity", "Obesity")))
  
  # Calculate summary statistics
  summary_stats <- plot_data %>%
    group_by(Condition) %>%
    summarise(
      count = length(Expression),
      mean_expr = mean(Expression, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Calculate fold change (for console output only)
  no_comorbid_mean <- summary_stats$mean_expr[summary_stats$Condition == "No Obesity"]
  with_comorbid_mean <- summary_stats$mean_expr[summary_stats$Condition == "Obesity"]
  fold_change <- with_comorbid_mean / no_comorbid_mean
  
  cat("Summary for", target_gene_name, "in", comorbid, ":\n")
  print(summary_stats)
  cat("Fold Change (With/Without Comorbidity):", round(fold_change, 2), "\n\n")
  
  # Create the split (mirrored half) violin plot
  p <- ggplot(plot_data, aes(x = 1, y = Expression, fill = Condition)) +
    # Left half violin (No Obesity) - flipped to left
    geom_half_violin(
      data = filter(plot_data, Condition == "No Obesity"),
      side = "l",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Right half violin (Obesity) - flipped to right
    geom_half_violin(
      data = filter(plot_data, Condition == "Obesity"),
      side = "r",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Add points for No Obesity (left side)
    geom_half_point(
      data = filter(plot_data, Condition == "No Obesity"),
      aes(color = Condition),
      side = "l",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Add points for Obesity (right side)
    geom_half_point(
      data = filter(plot_data, Condition == "Obesity"),
      aes(color = Condition),
      side = "r",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Mean lines
    geom_segment(
      aes(x = 0.65, xend = 1, y = no_comorbid_mean, yend = no_comorbid_mean),
      color = "#1b7939",
      linewidth = 1
    ) +
    geom_segment(
      aes(x = 1, xend = 1.35, y = with_comorbid_mean, yend = with_comorbid_mean),
      color = "#FF6F00FF",
      linewidth = 1
    ) +
    scale_fill_manual(
      values = c("No Obesity" = "#1b7939", "Obesity" = "#FF6F00FF"),
      name = "Condition"
    ) +
    scale_color_manual(
      values = c("No Obesity" = "#1b7939", "Obesity" = "#FF6F00FF"),
      name = "Condition"
    ) +
    scale_x_continuous(
      limits = c(0.4, 1.8),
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
      plot.margin = margin(10, 10, 10, 10)
    )
  
  return(p)
}

# Specify the comorbidity and genes to plot
comorbid <- "obesity_disorder"  # Change this to your comorbidity of interest
target_genes <- c("PLEKHM2","RXRB","CETN3","EEF1E1")  # Specify your genes here

# Create and display individual plots
for (gene in target_genes) {
  cat("\n========================================\n")
  cat("Creating plot for:", gene, "with comorbidity:", comorbid, "\n")
  cat("========================================\n")
  
  p <- create_split_violin_comorbidity_no_fc(gene, comorbid, phenotype_data, expression_data, gene_mapping)
  
  if (!is.null(p)) {
    print(p)
    
    # Optional: Save each plot individually
    # ggsave(paste0("split_violin_nofc_", gene, "_", comorbid, ".pdf"), p, width = 8, height = 6)
    # ggsave(paste0("split_violin_nofc_", gene, "_", comorbid, ".png"), p, width = 8, height = 6, dpi = 300)
  }
  
  cat("\n")
}