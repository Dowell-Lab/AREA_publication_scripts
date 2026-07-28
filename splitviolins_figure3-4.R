####split violin plots for "typical" and "complete_trisomy_21"####
##Split Violin Plots with Fold Change -- Comorbidities, figure 3###
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(gghalves)

# Read the data files
phenotype_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_comorbid_df.csv")
expression_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_express_values_df.csv")
gene_mapping <- gene_df

###with fold change###
# Function to create split violin plots for both Typical and Complete Trisomy 21
create_split_violin_by_karyotype <- function(target_gene_name, comorbid, phenotype_data, expression_data, gene_mapping) {
  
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
  
  # Add karyotype and comorbidity status
  plot_data$Karyotype <- NA
  plot_data$Comorbidity <- NA
  
  for (i in 1:nrow(plot_data)) {
    patient_id <- plot_data$Patient[i]
    pheno_row <- which(phenotype_filtered$Patient == patient_id)
    
    if (length(pheno_row) == 1) {
      # Determine karyotype
      if (phenotype_filtered$complete_trisomy_21[pheno_row] == 1) {
        plot_data$Karyotype[i] <- "Complete Trisomy 21"
      } else if (phenotype_filtered$Down_syndrome[pheno_row] == 0 &
                 phenotype_filtered$mosaic_translocation_Down_syndrome[pheno_row] == 0 &
                 phenotype_filtered$mosaic_trisomy_21[pheno_row] == 0 &
                 phenotype_filtered$translocation_Down_syndrome[pheno_row] == 0 &
                 phenotype_filtered$complete_trisomy_21[pheno_row] == 0) {
        plot_data$Karyotype[i] <- "Typical"
      }
      
      # Determine comorbidity status
      comorbid_status <- phenotype_filtered[[comorbid]][pheno_row]
      if (comorbid_status == 1) {
        plot_data$Comorbidity[i] <- "With Comorbidity"
      } else {
        plot_data$Comorbidity[i] <- "No Comorbidity"
      }
    }
  }
  
  # Filter and clean data
  plot_data <- plot_data %>%
    filter(!is.na(Expression) & !is.na(Karyotype) & !is.na(Comorbidity)) %>%
    mutate(
      Karyotype = factor(Karyotype, levels = c("Typical", "Complete Trisomy 21")),
      Comorbidity = factor(Comorbidity, levels = c("No Comorbidity", "With Comorbidity"))
    )
  
  # Calculate summary statistics - FIXED HERE
  summary_stats <- plot_data %>%
    group_by(Karyotype, Comorbidity) %>%
    summarise(
      count = length(Expression),  # Changed from n() to length(Expression)
      mean_expr = mean(Expression, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Function to create individual split violin for each karyotype
  create_single_split <- function(data_subset, karyotype_label, base_color) {
    
    # Get means for this karyotype
    no_comorbid_mean <- summary_stats %>%
      filter(Karyotype == karyotype_label, Comorbidity == "No Comorbidity") %>%
      pull(mean_expr)
    
    with_comorbid_mean <- summary_stats %>%
      filter(Karyotype == karyotype_label, Comorbidity == "With Comorbidity") %>%
      pull(mean_expr)
    
    # Handle missing data
    if (length(no_comorbid_mean) == 0) no_comorbid_mean <- NA
    if (length(with_comorbid_mean) == 0) with_comorbid_mean <- NA
    
    fold_change <- if (!is.na(no_comorbid_mean) & !is.na(with_comorbid_mean)) {
      with_comorbid_mean / no_comorbid_mean
    } else {
      NA
    }
    
    p <- ggplot(data_subset, aes(x = 1, y = Expression)) +
      # Left half violin (No Comorbidity)
      geom_half_violin(
        data = filter(data_subset, Comorbidity == "No Comorbidity"),
        aes(fill = "No Comorbidity"),
        side = "l",
        alpha = 0.7,
        trim = FALSE
      ) +
      # Right half violin (With Comorbidity)
      geom_half_violin(
        data = filter(data_subset, Comorbidity == "With Comorbidity"),
        aes(fill = "With Comorbidity"),
        side = "r",
        alpha = 0.7,
        trim = FALSE
      ) +
      # Add points for No Comorbidity
      geom_half_point(
        data = filter(data_subset, Comorbidity == "No Comorbidity"),
        aes(color = "No Comorbidity"),
        side = "l",
        size = 2,
        alpha = 0.4,
        transformation = position_jitter(width = 0.05, height = 0)
      ) +
      # Add points for With Comorbidity
      geom_half_point(
        data = filter(data_subset, Comorbidity == "With Comorbidity"),
        aes(color = "With Comorbidity"),
        side = "r",
        size = 2,
        alpha = 0.4,
        transformation = position_jitter(width = 0.05, height = 0)
      )
    
    # Add mean lines if data exists
    if (!is.na(no_comorbid_mean)) {
      p <- p + geom_segment(
        aes(x = 0.65, xend = 1, y = no_comorbid_mean, yend = no_comorbid_mean),
        color = base_color,
        linewidth = 1
      ) +
        annotate("text",
                 x = 0.6,
                 y = no_comorbid_mean,
                 label = sprintf("%.0f", no_comorbid_mean),
                 hjust = 1,
                 size = 3.5,
                 fontface = "bold",
                 color = "black")
    }
    
    if (!is.na(with_comorbid_mean)) {
      p <- p + geom_segment(
        aes(x = 1, xend = 1.35, y = with_comorbid_mean, yend = with_comorbid_mean),
        color = "#FF9B4F",
        linewidth = 1
      ) +
        annotate("text",
                 x = 1.4,
                 y = with_comorbid_mean,
                 label = sprintf("%.0f", with_comorbid_mean),
                 hjust = 0,
                 size = 3.5,
                 fontface = "bold",
                 color = "black")
    }
    
    # Add fold change annotation if both means exist
    if (!is.na(fold_change)) {
      p <- p +
        # Vertical line connecting means
        geom_segment(
          aes(x = 1.53, xend = 1.53, y = no_comorbid_mean, yend = with_comorbid_mean),
          arrow = arrow(ends = "both", length = unit(0.15, "cm")),
          color = "black",
          linewidth = 0.5
        ) +
        # Fold change annotation
        annotate("text",
                 x = 1.6,
                 y = (no_comorbid_mean + with_comorbid_mean) / 2,
                 label = sprintf("%.0f/%.0f\n= %.2f FC", 
                                 with_comorbid_mean, no_comorbid_mean, fold_change),
                 hjust = 0,
                 size = 3,
                 fontface = "bold",
                 color = "black",
                 lineheight = 0.9)
    }
    
    p <- p +
      scale_fill_manual(
        values = c("No Comorbidity" = base_color, "With Comorbidity" = "#FF9B4F"),
        name = "Condition"
      ) +
      scale_color_manual(
        values = c("No Comorbidity" = base_color, "With Comorbidity" = "#FF9B4F"),  #FF6F00FF
        name = "Condition"
      ) +
      scale_x_continuous(
        limits = c(0.4, 2.2),
        breaks = 1,
        labels = ""
      ) +
      labs(
        title = karyotype_label,
        x = "",
        y = "Expression (Norm Counts)"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
        axis.title.y = element_text(size = 10, face = "bold"),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 9),
        legend.position = "none",  # Will add combined legend later
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        plot.margin = margin(5, 30, 5, 5)
      )
    
    return(p)
  }
  
  # Create plots for each karyotype
  typical_data <- filter(plot_data, Karyotype == "Typical")
  trisomy_data <- filter(plot_data, Karyotype == "Complete Trisomy 21")
  
  p_typical <- NULL
  p_trisomy <- NULL
  
  if (nrow(typical_data) > 0) {
    p_typical <- create_single_split(typical_data, "Typical", "#742881")
  }
  
  if (nrow(trisomy_data) > 0) {
    p_trisomy <- create_single_split(trisomy_data, "Complete Trisomy 21", "#1b7939")
  }
  
  # Print summary statistics
  cat("\nSummary for", target_gene_name, "in", gsub("_", " ", comorbid), ":\n")
  print(summary_stats)
  
  # Combine plots if both exist
  if (!is.null(p_typical) & !is.null(p_trisomy)) {
    combined_plot <- p_typical + p_trisomy + 
      plot_annotation(
        title = paste(target_gene_name, "-", gsub("_", " ", comorbid)),
        theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"))
      )
    return(combined_plot)
  } else if (!is.null(p_typical)) {
    return(p_typical)
  } else if (!is.null(p_trisomy)) {
    return(p_trisomy)
  } else {
    return(NULL)
  }
}

# Specify the comorbidity and genes to plot
comorbid <- "depressive_disorder"  # Change this to your comorbidity of interest
target_genes <- c("PDE9A", "SIK1B")  # Specify your genes here

# Create and display plots
plots_list <- list()
for (gene in target_genes) {
  cat("\n========================================\n")
  cat("Creating plot for:", gene, "with comorbidity:", comorbid, "\n")
  cat("========================================\n")
  
  p <- create_split_violin_by_karyotype(gene, comorbid, phenotype_data, expression_data, gene_mapping)
  
  if (!is.null(p)) {
    print(p)
    plots_list[[gene]] <- p
    
    # Optional: Save each plot
    ggsave(paste0("~/Ozeroff_scratch/ChrisO/AREA_paper_plots/svgs/3a_split_violin_karyotype_", gene, "_", comorbid, ".svg"), 
           plot = p, width = 14, height = 8, units = "in")
    # ggsave(paste0("split_violin_karyotype_", gene, "_", comorbid, ".png"), 
    #        p, width = 12, height = 6, dpi = 300)
  }
  
  cat("\n")
}

###plotting code for all, so not splitting by complete T21 and typical
# Read the data files
phenotype_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_comorbid_df.csv")
expression_data <- read.csv("~/Ozeroff_scratch/ChrisO/PSEA/new_data/first400_express_values_df.csv")
gene_mapping <- gene_df

# Function to create split violin plots combining all karyotypes
create_split_violin_combined <- function(target_gene_name, comorbid, phenotype_data, expression_data, gene_mapping) {
  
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
  
  # Add comorbidity status
  plot_data$Comorbidity <- NA
  
  for (i in 1:nrow(plot_data)) {
    patient_id <- plot_data$Patient[i]
    pheno_row <- which(phenotype_filtered$Patient == patient_id)
    
    if (length(pheno_row) == 1) {
      # Determine comorbidity status
      comorbid_status <- phenotype_filtered[[comorbid]][pheno_row]
      if (comorbid_status == 1) {
        plot_data$Comorbidity[i] <- "With Comorbidity"
      } else {
        plot_data$Comorbidity[i] <- "No Comorbidity"
      }
    }
  }
  
  # Filter and clean data
  plot_data <- plot_data %>%
    filter(!is.na(Expression) & !is.na(Comorbidity)) %>%
    mutate(
      Comorbidity = factor(Comorbidity, levels = c("No Comorbidity", "With Comorbidity"))
    )
  
  # Calculate summary statistics
  summary_stats <- plot_data %>%
    group_by(Comorbidity) %>%
    summarise(
      count = length(Expression),
      mean_expr = mean(Expression, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Get means
  no_comorbid_mean <- summary_stats %>%
    filter(Comorbidity == "No Comorbidity") %>%
    pull(mean_expr)
  
  with_comorbid_mean <- summary_stats %>%
    filter(Comorbidity == "With Comorbidity") %>%
    pull(mean_expr)
  
  # Handle missing data
  if (length(no_comorbid_mean) == 0) no_comorbid_mean <- NA
  if (length(with_comorbid_mean) == 0) with_comorbid_mean <- NA
  
  fold_change <- if (!is.na(no_comorbid_mean) & !is.na(with_comorbid_mean)) {
    with_comorbid_mean / no_comorbid_mean
  } else {
    NA
  }
  
  # Create plot
  p <- ggplot(plot_data, aes(x = 1, y = Expression)) +
    # Left half violin (No Comorbidity)
    geom_half_violin(
      data = filter(plot_data, Comorbidity == "No Comorbidity"),
      aes(fill = "No Comorbidity"),
      side = "l",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Right half violin (With Comorbidity)
    geom_half_violin(
      data = filter(plot_data, Comorbidity == "With Comorbidity"),
      aes(fill = "With Comorbidity"),
      side = "r",
      alpha = 0.7,
      trim = FALSE
    ) +
    # Add points for No Comorbidity
    geom_half_point(
      data = filter(plot_data, Comorbidity == "No Comorbidity"),
      aes(color = "No Comorbidity"),
      side = "l",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    ) +
    # Add points for With Comorbidity
    geom_half_point(
      data = filter(plot_data, Comorbidity == "With Comorbidity"),
      aes(color = "With Comorbidity"),
      side = "r",
      size = 2,
      alpha = 0.4,
      transformation = position_jitter(width = 0.05, height = 0)
    )
  
  # Add mean lines if data exists
  if (!is.na(no_comorbid_mean)) {
    p <- p + geom_segment(
      aes(x = 0.65, xend = 1, y = no_comorbid_mean, yend = no_comorbid_mean),
      color = "#d9d9d9",
      linewidth = 1
    ) +
      annotate("text",
               x = 0.6,
               y = no_comorbid_mean,
               label = sprintf("%.0f", no_comorbid_mean),
               hjust = 1,
               size = 3.5,
               fontface = "bold",
               color = "black")
  }
  
  if (!is.na(with_comorbid_mean)) {
    p <- p + geom_segment(
      aes(x = 1, xend = 1.35, y = with_comorbid_mean, yend = with_comorbid_mean),
      color = "#ff9b4f",
      linewidth = 1
    ) +
      annotate("text",
               x = 1.4,
               y = with_comorbid_mean,
               label = sprintf("%.0f", with_comorbid_mean),
               hjust = 0,
               size = 3.5,
               fontface = "bold",
               color = "black")
  }
  
  # Add fold change annotation if both means exist
  if (!is.na(fold_change)) {
    p <- p +
      # Vertical line connecting means
      geom_segment(
        aes(x = 1.53, xend = 1.53, y = no_comorbid_mean, yend = with_comorbid_mean),
        arrow = arrow(ends = "both", length = unit(0.15, "cm")),
        color = "black",
        linewidth = 0.5
      ) +
      # Fold change annotation
      annotate("text",
               x = 1.6,
               y = (no_comorbid_mean + with_comorbid_mean) / 2,
               label = sprintf("%.0f/%.0f\n= %.2f FC", 
                               with_comorbid_mean, no_comorbid_mean, fold_change),
               hjust = 0,
               size = 3,
               fontface = "bold",
               color = "black",
               lineheight = 0.9)
  }
  
  p <- p +
    scale_fill_manual(
      values = c("No Comorbidity" = "#d9d9d9", "With Comorbidity" = "#ff9b4f"),
      name = "Condition"
    ) +
    scale_color_manual(
      values = c("No Comorbidity" = "#d9d9d9", "With Comorbidity" = "#ff9b4f"),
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
      axis.title.y = element_text(size = 10, face = "bold"),
      axis.text.x = element_blank(),
      axis.text.y = element_text(size = 9),
      legend.position = "right",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5, 30, 5, 5)
    )
  
  # Print summary statistics
  cat("\nSummary for", target_gene_name, "in", gsub("_", " ", comorbid), ":\n")
  print(summary_stats)
  
  return(p)
}

# Specify the comorbidity and genes to plot
comorbid <- "obesity_disorder"  # Change this to your comorbidity of interest
target_genes <- c("SAMSN1", "MIR155HG", "PSMG1", "ADAMTS1")  # Specify your genes here "AGMAT", "PDE9A", "SIK1B", "RRP1B", "S100B", "PCDHGA10", "KLK1"

# Create and display plots
plots_list <- list()
for (gene in target_genes) {
  cat("\n========================================\n")
  cat("Creating plot for:", gene, "with comorbidity:", comorbid, "\n")
  cat("========================================\n")
  
  p <- create_split_violin_combined(gene, comorbid, phenotype_data, expression_data, gene_mapping)
  
  if (!is.null(p)) {
    print(p)
    plots_list[[gene]] <- p
    
    # Optional: Save each plot
    ggsave(paste0("~/Ozeroff_scratch/ChrisO/AREA_paper_plots/svgs/5a_split_violin_combined_", gene, "_", comorbid, ".svg"), 
           plot = p, width = 10, height = 8, units = "in")
    # ggsave(paste0("split_violin_combined_", gene, "_", comorbid, ".png"), 
    #        p, width = 8, height = 6, dpi = 300)
  }
  
  cat("\n")
}