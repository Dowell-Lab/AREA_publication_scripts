####Plotting in and out of 2 std deviations of mean violin plot####
library(dplyr)
library(ggplot2)
library(tidyr)
library(tibble)

express_name_df <- express_df %>%
  left_join(gene_df %>% select(gene_id, gene_name), by = c("Transcript" = "gene_id"))
# flip, graph, etc...

#Reshape express_name_df from wide to long format, get gene name column
long_express_df <- express_name_df %>%
  select(-Transcript) %>%  # Remove the Transcript column
  pivot_longer(
    cols = -gene_name,  # Keep gene_name, pivot the rest (patient IDs)
    names_to = "Patient",  # Create a column "Patient" for IDs
    values_to = "TPM"      # Expression values go under "TPM"
  )
# Define the comorbidity of interest, this changes (start running plot code here)
comorbid <- "skeletal_system_disorder" # skeletal_system_disorder, depressive_disorder
gene_of_interest <- "BRWD1" #RUNX2, RCAN1,DONSON, MIR155HG, RRP1B, PDE9A, BRWD1, BTG3, SLC5A3, LSS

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
# Down syndrome status column
merged_df <- merged_df %>%
  mutate(
    down_syndrome_status = case_when(
      complete_trisomy_21 == 1 ~ "complete_trisomy_21",
      Down_syndrome == 1 | mosaic_translocation_Down_syndrome == 1 | 
        mosaic_trisomy_21 == 1 | translocation_Down_syndrome == 1 ~ "other_down_syndrome",
      TRUE ~ "no_down_syndrome"
    )
  )

# Filter to only complete trisomy 21 patients
t21_only_df <- merged_df %>%
  filter(down_syndrome_status == "complete_trisomy_21")

# Calculate typical population mean and SD
typical_expression <- merged_df %>%
  filter(down_syndrome_status == "no_down_syndrome") %>%
  pull(TPM)

typical_mean <- mean(typical_expression, na.rm = TRUE)
typical_sd <- sd(typical_expression, na.rm = TRUE)

# Define HIGH outlier threshold only (2 standard deviations above typical mean)
outlier_threshold_high <- typical_mean + (2 * typical_sd)

# Identify HIGH outliers in T21 population
t21_only_df <- t21_only_df %>%
  mutate(
    is_high_outlier = TPM > outlier_threshold_high
  )

cat("Typical population stats:\n")
cat("Mean:", round(typical_mean, 2), "\n")
cat("SD:", round(typical_sd, 2), "\n")
cat("High threshold (+2SD):", round(outlier_threshold_high, 2), "\n")
cat("T21 HIGH outliers:", sum(t21_only_df$is_high_outlier), "out of", nrow(t21_only_df), "\n")


# Create the plot
p <- ggplot(t21_only_df, aes(x = "", y = TPM)) +
  geom_violin(
    fill = "#1b7939",
    color = "#1b7939",
    trim = FALSE, 
    alpha = 0.5
  ) +
  
  # Add typical reference bar (shorter and thinner)
  geom_segment(aes(x = 0.85, xend = 1.15, y = typical_mean, yend = typical_mean), 
               color = "#742881", size = 1, alpha = 0.8) +
  
  # Add T21 mean bar
  #geom_segment(aes(x = 0.85, xend = 1.15, y = mean(t21_only_df$TPM), yend = mean(t21_only_df$TPM)), 
  #             color = "#1b7939", size = 1, alpha = 0.8) +
  
  # Regular T21 points (NOT high outliers)
  geom_jitter(
    data = t21_only_df[!t21_only_df$is_high_outlier, ],
    width = 0.15,
    height = 0,
    size = 3.0,
    alpha = 0.8,
    shape = 21,
    fill = "#1b7939",  # Green for normal T21
    color = "#1b7939"
  ) +
  
  # HIGH outlier T21 points only (above typical mean + 2SD)
  geom_jitter(
    data = t21_only_df[t21_only_df$is_high_outlier, ],
    width = 0.15,
    height = 0,
    size = 3.0,
    alpha = 0.8,
    shape = 21,
    fill = "#FFD54FFF",  # Yellow/peach for high outliers
    color = "#FFD54FFF"  # Matching outline
  ) +
  
  # Add typical mean label
  annotate("text", x = 1.2, y = typical_mean, 
           label = paste("Typical Mean:", round(typical_mean, 2)), 
           size = 3, fontface = "bold", color = "black",
           hjust = 0, vjust = -0.5) +
  
  # Add T21 mean label #take out to get rid of t21 mean line
  # annotate("text", x = 1.2, y = mean(t21_only_df$TPM),
  #         label = paste("T21 Mean:", round(mean(t21_only_df$TPM), 2)), 
  #         size = 3, fontface = "bold", color = "black",
  #        hjust = 0, vjust = -0.5) +
  
  # Legend with colored dots
  annotate("point", x = 0.6, y = max(t21_only_df$TPM) * 0.95, 
           size = 3, shape = 21, fill = "#FFD54FFF", color = "#FFD54FFF") +
  annotate("text", x = 0.65, y = max(t21_only_df$TPM) * 0.95, 
           label = "≥ 2 std dev", size = 3, hjust = 0, vjust = 0.5) +
  
  annotate("point", x = 0.6, y = max(t21_only_df$TPM) * 0.90, 
           size = 3, shape = 21, fill = "#1b7939", color = "#1b7939") +
  annotate("text", x = 0.65, y = max(t21_only_df$TPM) * 0.90, 
           label = "< 2 std dev", size = 3, hjust = 0, vjust = 0.5) +
  
  labs(
    title = paste("Expression of", gene_of_interest, "in Complete Trisomy 21"),
    x = "",
    y = "Norm Counts"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    legend.position = "none"
  )
print(p)

#Save svg
ggsave(filename = "/scratch/Users/ozeroff/ChrisO/AREA_paper_plots/svgs/figure_1d.svg", plot = p, width = 9, height = 7, units = "in")
