####Plot a single gene for everyone, and with Down syndrome dot color coding###

library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(svglite)

# get gene names
express_name_df <- express_df %>%
  left_join(gene_df %>% select(gene_id, gene_name), by = c("Transcript" = "gene_id"))

# Reshape express_name_df from wide to long format
long_express_df <- express_name_df %>%
  select(-Transcript) %>%  # Remove the Transcript column
  pivot_longer(
    cols = -gene_name,  # Keep gene_name, pivot the rest (patient IDs)
    names_to = "Patient",  # Create a column "Patient" for IDs
    values_to = "TPM"      # Expression values go under "TPM"
  )

# Define the comorbidity of interest, this changes (start running plot code here)
gene_of_interest <- "BRWD1" #RUNX2, RCAN1,DONSON, MIR155HG, RRP1B, PDE9A

# Prepare data (can change T21 vs not for filtering)
merged_df <- long_express_df %>%
  filter(gene_name == gene_of_interest) %>%
  left_join(first400_comorbid_df, by = "Patient") %>%
  #  filter(complete_trisomy_21 == TRUE) %>%  #filter for complete T21 only, get rid of line for "everyone"
  ungroup() %>%
  mutate(
    # Ensure comorbid column is numeric/vector, then create clean status (debugging with claude)
    comorbid_status = ifelse(as.numeric(.data[[comorbid]]) == 1,
                             paste("With", gsub("_", " ", comorbid)),
                             paste("No", gsub("_", " ", comorbid))),
    comorbid_status = as.character(comorbid_status)
  )

# Create Down syndrome status column
merged_df <- merged_df %>%
  mutate(
    down_syndrome_status = case_when(
      complete_trisomy_21 == 1 ~ "complete_trisomy_21",
      Down_syndrome == 1 | mosaic_translocation_Down_syndrome == 1 | 
        mosaic_trisomy_21 == 1 | translocation_Down_syndrome == 1 ~ "other_down_syndrome",
      TRUE ~ "no_down_syndrome"
    )
  )

# Find min and max TPM values
min_tpm <- min(merged_df$TPM)
max_tpm <- max(merged_df$TPM)

# Find 10th and 90th percentiles
p10_tpm <- quantile(merged_df$TPM, 0.10)
p90_tpm <- quantile(merged_df$TPM, 0.90)

# Find actual data points closest to percentiles
p10_closest <- merged_df$TPM[which.min(abs(merged_df$TPM - p10_tpm))]
p90_closest <- merged_df$TPM[which.min(abs(merged_df$TPM - p90_tpm))]

# Calculate fold changes
fold_change_minmax <- max_tpm / min_tpm
fold_change_p10p90 <- p90_closest / p10_closest

# Define color mapping, greens: #295e11, #1b7939. Purple: #58094f, #742881. grey: #f9f9f9, #413430, #48515D 
color_mapping <- c("complete_trisomy_21" = "#1b7939", "other_down_syndrome" = "#1b7939", "no_down_syndrome" = "#742881")

# Create the plot
ggplot(merged_df, aes(x = "", y = TPM)) +
  geom_violin(
    fill = "#48515D",  ##48515D
    color = "#48515D",
    trim = FALSE, 
    alpha = 0.5
  ) +
  geom_boxplot(width = 0.1, color = "black", alpha = 0.7, outlier.shape = NA) +
  
  # Regular points colored by Down syndrome status
  geom_jitter(
    data = merged_df[!(merged_df$TPM == min_tpm | merged_df$TPM == max_tpm | 
                         merged_df$TPM == p10_closest | merged_df$TPM == p90_closest), ],
    aes(fill = down_syndrome_status),
    width = 0.15,
    height = 0,
    size = 3.0,
    alpha = 0.8,
    shape = 21
  ) +
  
  # Highlighted min/max points - colored by trisomy status but darker
  geom_jitter(
    data = merged_df[merged_df$TPM == min_tpm | merged_df$TPM == max_tpm, ],
    aes(fill = down_syndrome_status, color = down_syndrome_status),
    width = 0.15,
    height = 0,
    size = 3.5,  # Slightly larger
    alpha = 1,   # Full opacity
    shape = 21,
    stroke = 2   # Thicker border
  ) +
  
  # Highlighted 10th/90th percentile points - colored by trisomy status but darker
  geom_jitter(
    data = merged_df[merged_df$TPM == p10_closest | merged_df$TPM == p90_closest, ],
    aes(fill = down_syndrome_status, color = down_syndrome_status),
    width = 0.15,
    height = 0,
    size = 3.5,  # Slightly larger
    alpha = 1,   # Full opacity
    shape = 21,
    stroke = 2   # Thicker border
  ) +
  
  # Add color scales
  scale_fill_manual(values = color_mapping, name = "Down Syndrome Status") +
  scale_color_manual(values = color_mapping, name = "Down Syndrome Status") +
  
  # Add mean line
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.4,
    color = "grey25",
    size = 0.3,
    alpha = 0.9
  ) +
  
  # Add mean value label
  annotate("text", x = 1.23, y = mean(merged_df$TPM), 
           label = paste("Mean:", round(mean(merged_df$TPM), 2)), 
           size = 2.5, fontface = "bold", color = "grey25",
           hjust = 0) +
  
  # Add sample size annotation
  annotate("text", x = 1, y = max_tpm * 1.25, 
           label = paste0("n=", nrow(merged_df)), 
           size = 4, fontface = "bold") +
  
  # Label for max value (black text)
  annotate("text", x = 0.7, y = max_tpm, 
           label = paste("Max:", round(max_tpm, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 0) +
  
  # Label for min value (black text)
  annotate("text", x = 0.7, y = min_tpm, 
           label = paste("Min:", round(min_tpm, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 0) +
  
  # Label for 90th percentile (black text)
  annotate("text", x = 1.4, y = p90_closest, 
           label = paste("90th Percentile:", round(p90_closest, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 1) +
  
  # Label for 10th percentile (black text)
  annotate("text", x = 1.4, y = p10_closest, 
           label = paste("10th Percentile:", round(p10_closest, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 1) +
  
  # Fold change annotations
  annotate("text", x = 0.6, y = min_tpm * 0.5, 
           label = paste("Max/Min Fold Change:", round(fold_change_minmax, 2)), 
           size = 3.5, fontface = "bold", color = "black",
           hjust = 0) +
  
  annotate("text", x = 1.4, y = min_tpm * 0.5, 
           label = paste("90th/10th Fold Change:", round(fold_change_p10p90, 2)), 
           size = 3.5, fontface = "bold", color = "black",
           hjust = 1) +
  
  labs(
    title = paste("Variable Expression of", gene_of_interest, "Across Patients"),
    x = "",
    y = "Norm Counts"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )

##just min max
plot <- ggplot(merged_df, aes(x = "", y = TPM)) +
  geom_violin(
    fill = "#48515D",
    color = "#48515D",
    trim = FALSE, 
    alpha = 0.5
  ) +
  geom_boxplot(width = 0.1, color = "black", alpha = 0.7, outlier.shape = NA) +
  
  # Regular points colored by Down syndrome status
  geom_jitter(
    data = merged_df[!(merged_df$TPM == min_tpm | merged_df$TPM == max_tpm), ],
    aes(fill = down_syndrome_status),
    width = 0.15,
    height = 0,
    size = 3.0,
    alpha = 0.8,
    shape = 21
  ) +
  
  # Highlighted min/max points - colored by trisomy status but darker
  geom_jitter(
    data = merged_df[merged_df$TPM == min_tpm | merged_df$TPM == max_tpm, ],
    aes(fill = down_syndrome_status, color = down_syndrome_status),
    width = 0.15,
    height = 0,
    size = 3.5,
    alpha = 1,
    shape = 21,
    stroke = 2
  ) +
  
  # Add color scales
  scale_fill_manual(values = color_mapping, name = "Down Syndrome Status") +
  scale_color_manual(values = color_mapping, name = "Down Syndrome Status") +
  
  # Add mean line
  stat_summary(
    fun = mean,
    geom = "crossbar",
    width = 0.4,
    color = "grey25",
    size = 0.3,
    alpha = 0.9
  ) +
  
  # Add mean value label
  annotate("text", x = 1.21, y = mean(merged_df$TPM), 
           label = paste("Mean:", round(mean(merged_df$TPM), 2)), 
           size = 2.5, fontface = "bold", color = "grey25",
           hjust = 0) +
  
  # Add sample size annotation # the n-value
  #annotate("text", x = 1, y = max_tpm * 1.25, 
           #label = paste0("n=", nrow(merged_df)), 
           #size = 4, fontface = "bold") +
  
  # Label for max value
  annotate("text", x = 0.7, y = max_tpm, 
           label = paste("Max:", round(max_tpm, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 0) +
  
  # Label for min value
  annotate("text", x = 0.7, y = min_tpm, 
           label = paste("Min:", round(min_tpm, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 0) +
  
  # Fold change annotation
  annotate("text", x = 0.6, y = min_tpm * 0.5, 
           label = paste("Max/Min Fold Change:", round(fold_change_minmax, 2)), 
           size = 3.5, fontface = "bold", color = "black",
           hjust = 0) +
  
  labs(
    title = paste("Variable Expression of", gene_of_interest, "Across Patients"),
    x = "",
    y = "Norm Counts"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none"
  )
print(plot)
#save it
ggsave(filename = "/scratch/Users/ozeroff/ChrisO/AREA_paper_plots/svgs/figure_1a.svg", plot = plot, width = 9, height = 9, units = "in")
