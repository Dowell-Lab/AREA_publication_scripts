###AREA validation using an independent data source (NEW HTP RELEASE)
#How many significant genes in the old dataset preserve directionality in the new set?
library(dplyr)
library(tidyr)
library(ggplot2)

#All400, WG, confounding comorbids removed
indir <- "~/Ozeroff_scratch/ChrisO/AREA_git/chris_AREA/output/AREA_output/400all_WG_filterednormcounts_filteredconfounding_MONDO_area_scores_20260109-141122.adjpval.csv"
All_WG_remconf_AREA_res <- read.csv(indir)
#clean
All_WG_remconf_AREA_res <- All_WG_remconf_AREA_res %>%
  mutate(gene_id_clean = gsub("\\..*", "", ranked_by)) %>%  
  left_join(gene_df %>% select(gene_id, gene_name),  # Select only the columns you want
            by = c("gene_id_clean" = "gene_id"))


str(All_WG_remconf_AREA_res)
head(All_WG_remconf_AREA_res)

#significant threshold
significance_threshold <- 0.01

significant_associations <- All_WG_remconf_AREA_res %>%
  filter(p_value_BenjaminiHochberg < significance_threshold) %>%
  select(boolean_attribute, gene_name, NES, p_value_BenjaminiHochberg) %>%
  mutate(
    expected_direction = ifelse(NES > 0, "higher_in_comorbid", "lower_in_comorbid")
  )

# Check how many significant associations we have
cat("Total significant gene-comorbidity pairs:", nrow(significant_associations), "\n")
cat("Unique comorbidities:", length(unique(significant_associations$boolean_attribute)), "\n")
cat("Unique genes:", length(unique(significant_associations$gene_name)), "\n")

#per comorbid summary
comorbidity_summary <- significant_associations %>%
  group_by(boolean_attribute) %>%
  summarise(
    n_genes = length(gene_name),
    n_positive_NES = sum(NES > 0),
    n_negative_NES = sum(NES < 0)
  ) %>%
  arrange(desc(n_genes))

print(comorbidity_summary)

#bring in the new comorbid and count df's form all participants
full_MONDO_binary_attribute_df <- read.csv("~/down_public/INLCUDE_2024/kallisto_20241030/selfannoated/full_MONDO_binary_attribute.csv")
HTP_notwhite_participants_removerepeatpeople_normcounts_df <- read.csv("/Shares/down/public/INLCUDE_2024/kallisto_20241030/selfannoated/kallisto_244998_HTP_notwhite_participants_removerepeatpeople_normcounts.csv")
#clean HTP_notwhite_participants_removerepeatpeople_normcounts_df
HTP_notwhite_participants_removerepeatpeople_normcounts_df$X <- sub("\\..*", "", 
                                                                    HTP_notwhite_participants_removerepeatpeople_normcounts_df$X)

#rename X column
HTP_notwhite_participants_removerepeatpeople_normcounts_df <- HTP_notwhite_participants_removerepeatpeople_normcounts_df %>%
  rename(gene_id = X)
#Add gene names using gene_df
HTP_notwhite_participants_removerepeatpeople_normcounts_df <- HTP_notwhite_participants_removerepeatpeople_normcounts_df %>%
  left_join(gene_df %>% select(gene_id, gene_name), by = c("gene_id" = "gene_id"))

##need to use the same filtering as we did for the original AREA run cohort
# save original gene count
original_gene_count <- nrow(HTP_notwhite_participants_removerepeatpeople_normcounts_df)
cat("Original genes:", original_gene_count, "\n")
# get expression columns
expr_cols <- setdiff(colnames(HTP_notwhite_participants_removerepeatpeople_normcounts_df), 
                     c("gene_id", "gene_name"))
##FILTER: Mean expression > 1 (matching original cohort)##
HTP_notwhite_participants_removerepeatpeople_normcounts_df <- HTP_notwhite_participants_removerepeatpeople_normcounts_df %>%
  rowwise() %>%
  mutate(mean_expr = mean(c_across(all_of(expr_cols)), na.rm = TRUE)) %>%
  ungroup() %>%
  filter(mean_expr > 1) %>%
  select(-mean_expr)
cat("  Genes remaining:", nrow(HTP_notwhite_participants_removerepeatpeople_normcounts_df), "\n")
cat("  Total genes removed:", original_gene_count - nrow(HTP_notwhite_participants_removerepeatpeople_normcounts_df), "\n")
##filter done

# Get the participant IDs from the col names
new_cohort_ids <- setdiff(colnames(HTP_notwhite_participants_removerepeatpeople_normcounts_df), 
                          c("gene_id", "gene_name"))

#clean full mondo
full_MONDO_binary_attribute_df <- full_MONDO_binary_attribute_df %>%
  rename(Participant.ID = Participant)
full_MONDO_binary_attribute_df <- full_MONDO_binary_attribute_df %>%
  select(-X)
full_MONDO_binary_attribute_df$Participant.ID <- gsub("-", ".", full_MONDO_binary_attribute_df$Participant.ID)

#the naming issue with these two again...
colnames(full_MONDO_binary_attribute_df) <- gsub("MONDO_otitis_media\\._susceptibility_to", 
                                                 "MONDO_otitis_media,_susceptibility_to", 
                                                 colnames(full_MONDO_binary_attribute_df))

colnames(full_MONDO_binary_attribute_df) <- gsub("MONDO_attention_deficit\\.hyperactivity_disorder", 
                                                 "MONDO_attention_deficit-hyperactivity_disorder", 
                                                 colnames(full_MONDO_binary_attribute_df))
#change false and true to 0 and 1
for(col in comorbidity_cols) {
  # Convert "True" to 1 and "False" to 0
  full_MONDO_binary_attribute_df[[col]] <- ifelse(
    full_MONDO_binary_attribute_df[[col]] == "True", 1,
    ifelse(full_MONDO_binary_attribute_df[[col]] == "False", 0, NA)
  )
}

#get the significant comorbids
sig_comorbidities <- unique(as.character(significant_associations$boolean_attribute))
#which ones exist in full_MONDO_binary_attribute_df
matching_comorbidities <- sig_comorbidities[sig_comorbidities %in% comorbidity_cols]
missing_comorbidities <- sig_comorbidities[!sig_comorbidities %in% comorbidity_cols]

cat("  Matching comorbidities:", length(matching_comorbidities), "\n")
if(length(missing_comorbidities) > 0) {
  cat("  WARNING - Missing comorbidities:", length(missing_comorbidities), "\n")
  cat("  Examples of missing:", head(missing_comorbidities, 5), "\n")
}

#grab filtered sig associations, only matching comorbids
significant_associations_filtered <- significant_associations %>%
  filter(boolean_attribute %in% matching_comorbidities)
# and only ids in both
valid_new_cohort_ids <- intersect(new_cohort_ids, full_MONDO_binary_attribute_df$Participant.ID)

##Now lets calculate which genes are moving in the same direction as before
# Function to calculate expression stats for a given set of IDs
calculate_expression_stats <- function(id_vector, express_df, gene_name) {
  
  # Filter for the gene
  gene_row <- express_df %>%
    filter(gene_name == !!gene_name)
  
  # If gene not found, return NA
  if(nrow(gene_row) == 0) {
    return(list(
      median_expression = NA,
      mean_expression = NA,
      n_participants = 0
    ))
  }
  
  # Get valid IDs that exist in both the ID vector and expression columns
  valid_ids <- intersect(id_vector, colnames(express_df))
  
  if (length(valid_ids) == 0) {
    return(list(
      median_expression = NA,
      mean_expression = NA,
      n_participants = 0
    ))
  }
  
  # Extract expression values for these IDs - use unlist to convert from list
  expression_values <- as.numeric(unlist(gene_row[, valid_ids]))
  
  # Calculate mean and median
  return(list(
    median_expression = median(expression_values, na.rm = TRUE),
    mean_expression = mean(expression_values, na.rm = TRUE),
    n_participants = length(valid_ids)
  ))
}

####need to get the comorbid counts for the new cohort, this will be used in graphing later
# Get comorbidity counts for the new cohort only
new_cohort_comorbidity_counts <- data.frame()

for(comorbidity in comorbidity_cols) {
  # Get IDs with this comorbidity
  ids_with <- full_MONDO_binary_attribute_df %>%
    filter(!!sym(comorbidity) == 1) %>%
    pull(Participant.ID)
  
  # Count how many are in the new cohort
  n_in_new_cohort <- sum(ids_with %in% valid_new_cohort_ids)
  n_without_in_new_cohort <- sum(valid_new_cohort_ids %in% 
                                   (full_MONDO_binary_attribute_df %>%
                                      filter(!!sym(comorbidity) == 0) %>%
                                      pull(Participant.ID)))
  
  new_cohort_comorbidity_counts <- rbind(new_cohort_comorbidity_counts, 
                                         data.frame(
                                           comorbidity = comorbidity,
                                           n_with = n_in_new_cohort,
                                           n_without = n_without_in_new_cohort,
                                           total_new_cohort = length(valid_new_cohort_ids),
                                           percent_with = round(100 * n_in_new_cohort / length(valid_new_cohort_ids), 1)
                                         ))
}

# Sort by number with comorbidity
new_cohort_comorbidity_counts <- new_cohort_comorbidity_counts %>%
  arrange(desc(n_with))

print(new_cohort_comorbidity_counts)

# Initialize results dataframe
validation_results <- data.frame()

# Get unique comorbidities to process (as character)
unique_comorbidities <- unique(as.character(significant_associations_filtered$boolean_attribute))

# Process each comorbidity
for(i in seq_along(unique_comorbidities)) {
  
  comorbidity <- unique_comorbidities[i]
  
  if(i %% 5 == 0) {
    cat("  Progress:", i, "/", length(unique_comorbidities), "\n")
  }
  
  # Get genes for this comorbidity
  comorbidity_genes <- significant_associations_filtered %>%
    filter(boolean_attribute == comorbidity)
  
  # Get participant IDs with and without this comorbidity
  ids_with_comorbid <- full_MONDO_binary_attribute_df %>%
    filter(!!sym(comorbidity) == 1) %>%
    pull(Participant.ID)
  
  ids_without_comorbid <- full_MONDO_binary_attribute_df %>%
    filter(!!sym(comorbidity) == 0) %>%
    pull(Participant.ID)
  
  # Filter to new cohort only
  new_cohort_with <- intersect(ids_with_comorbid, valid_new_cohort_ids)
  new_cohort_without <- intersect(ids_without_comorbid, valid_new_cohort_ids)
  
  # Skip if insufficient data
  if(length(new_cohort_with) == 0 || length(new_cohort_without) == 0) {
    next
  }
  
  # Process each gene for this comorbidity
  for(j in 1:nrow(comorbidity_genes)) {
    gene <- as.character(comorbidity_genes$gene_name[j])
    nes <- comorbidity_genes$NES[j]
    pval <- comorbidity_genes$p_value_BenjaminiHochberg[j]
    expected_dir <- comorbidity_genes$expected_direction[j]
    
    # Calculate expression in new cohort
    expr_with <- calculate_expression_stats(new_cohort_with, 
                                            HTP_notwhite_participants_removerepeatpeople_normcounts_df, 
                                            gene)
    expr_without <- calculate_expression_stats(new_cohort_without, 
                                               HTP_notwhite_participants_removerepeatpeople_normcounts_df, 
                                               gene)
    
    # Skip if gene not found or insufficient data
    if(is.na(expr_with$median_expression) || 
       is.na(expr_without$median_expression) ||
       expr_with$n_participants == 0 || 
       expr_without$n_participants == 0) {
      next
    }
    
    # Determine observed direction in new cohort
    median_with <- expr_with$median_expression
    median_without <- expr_without$median_expression
    
    # Check if moving in correct direction
    if(expected_dir == "higher_in_comorbid") {
      correct_direction <- median_with > median_without
    } else {
      correct_direction <- median_with < median_without
    }
    
    # Store results
    validation_results <- rbind(validation_results, data.frame(
      boolean_attribute = comorbidity,
      gene_name = gene,
      NES = nes,
      p_value_BH = pval,
      expected_direction = expected_dir,
      median_with_comorbid = median_with,
      median_without_comorbid = median_without,
      n_with = expr_with$n_participants,
      n_without = expr_without$n_participants,
      correct_direction = correct_direction,
      stringsAsFactors = FALSE
    ))
  }
}
# Quick summary
summary_stats <- validation_results %>%
  summarise(
    total_tested = length(gene_name),
    correct = sum(correct_direction),
    incorrect = sum(!correct_direction),
    percent_correct = round(100 * sum(correct_direction) / length(gene_name), 1)
  )

print(summary_stats)

#per comorbid
validation_by_comorbidity <- validation_results %>%
  group_by(boolean_attribute) %>%
  summarise(
    total_genes = length(gene_name),
    genes_correct = sum(correct_direction),
    genes_incorrect = sum(!correct_direction),
    percent_correct = round(100 * sum(correct_direction) / length(gene_name), 1)
  ) %>%
  arrange(desc(total_genes))

print(validation_by_comorbidity)

# Filter to comorbidities with at least X genes
validation_plot_data <- validation_by_comorbidity %>%
  filter(total_genes >= 0)

# Create the plot
validation_plot <- ggplot(validation_plot_data,
                          aes(x = reorder(boolean_attribute, -total_genes), 
                              y = percent_correct, 
                              fill = total_genes)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = paste0(percent_correct, "%")), 
            vjust = -0.5, size = 3) +
  geom_text(aes(label = total_genes), 
            vjust = 1.5, size = 3, color = "white") +
  scale_fill_gradient(
    low = "lightblue", 
    high = "darkblue", 
    name = "Number of Genes\nper Comorbidity"
  ) +
  labs(
    x = "Comorbidity (Ordered by Total Gene Count)", 
    y = "Validation Rate (%)",
    title = "AREA Validation: median"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 10)
  ) +
  #geom_hline(yintercept = 50, linetype = "dashed", color = "red", alpha = 0.5) +
  ylim(0, 100)

print(validation_plot)

##Do the same, but with the mean instead
# Initialize results dataframe
validation_results_mean <- data.frame()

#process each comorbid
for(i in seq_along(unique_comorbidities)) {
  
  comorbidity <- unique_comorbidities[i]
  
  if(i %% 5 == 0) {
    cat("  Progress:", i, "/", length(unique_comorbidities), "\n")
  }
  
  # Get genes for this comorbidity
  comorbidity_genes <- significant_associations_filtered %>%
    filter(boolean_attribute == comorbidity)
  
  # Get participant IDs with and without this comorbidity
  ids_with_comorbid <- full_MONDO_binary_attribute_df %>%
    filter(!!sym(comorbidity) == 1) %>%
    pull(Participant.ID)
  
  ids_without_comorbid <- full_MONDO_binary_attribute_df %>%
    filter(!!sym(comorbidity) == 0) %>%
    pull(Participant.ID)
  
  # Filter to new cohort only
  new_cohort_with <- intersect(ids_with_comorbid, valid_new_cohort_ids)
  new_cohort_without <- intersect(ids_without_comorbid, valid_new_cohort_ids)
  
  # Skip if insufficient data
  if(length(new_cohort_with) == 0 || length(new_cohort_without) == 0) {
    next
  }
  
  # Process each gene for this comorbidity
  for(j in 1:nrow(comorbidity_genes)) {
    gene <- as.character(comorbidity_genes$gene_name[j])
    nes <- comorbidity_genes$NES[j]
    pval <- comorbidity_genes$p_value_BenjaminiHochberg[j]
    expected_dir <- comorbidity_genes$expected_direction[j]
    
    # Calculate expression in new cohort
    expr_with <- calculate_expression_stats(new_cohort_with, 
                                            HTP_notwhite_participants_removerepeatpeople_normcounts_df, 
                                            gene)
    expr_without <- calculate_expression_stats(new_cohort_without, 
                                               HTP_notwhite_participants_removerepeatpeople_normcounts_df, 
                                               gene)
    
    # Skip if gene not found or insufficient data
    if(is.na(expr_with$mean_expression) || 
       is.na(expr_without$mean_expression) ||
       expr_with$n_participants == 0 || 
       expr_without$n_participants == 0) {
      next
    }
    
    # Determine observed direction in new cohort using MEAN
    mean_with <- expr_with$mean_expression
    mean_without <- expr_without$mean_expression
    
    # Check if moving in correct direction
    if(expected_dir == "higher_in_comorbid") {
      correct_direction <- mean_with > mean_without
    } else {
      correct_direction <- mean_with < mean_without
    }
    
    # Store results
    validation_results_mean <- rbind(validation_results_mean, data.frame(
      boolean_attribute = comorbidity,
      gene_name = gene,
      NES = nes,
      p_value_BH = pval,
      expected_direction = expected_dir,
      mean_with_comorbid = mean_with,
      mean_without_comorbid = mean_without,
      n_with = expr_with$n_participants,
      n_without = expr_without$n_participants,
      correct_direction = correct_direction,
      stringsAsFactors = FALSE
    ))
  }
}

# Quick summary for mean
summary_stats_mean <- validation_results_mean %>%
  summarise(
    total_tested = length(gene_name),
    correct = sum(correct_direction),
    incorrect = sum(!correct_direction),
    percent_correct = round(100 * sum(correct_direction) / length(gene_name), 1)
  )
print(summary_stats_mean)

#per comorbid
validation_by_comorbidity_mean <- validation_results_mean %>%
  group_by(boolean_attribute) %>%
  summarise(
    total_genes = length(gene_name),
    genes_correct = sum(correct_direction),
    genes_incorrect = sum(!correct_direction),
    percent_correct = round(100 * sum(correct_direction) / length(gene_name), 1)
  ) %>%
  arrange(desc(total_genes))

print(validation_by_comorbidity_mean)

#Filter based on "X" number genes, add the comorbidity counts to the validation data
validation_plot_data_mean <- validation_by_comorbidity_mean %>%
  filter(total_genes >= 10) %>%
  left_join(new_cohort_comorbidity_counts %>% select(comorbidity, n_with), 
            by = c("boolean_attribute" = "comorbidity")) %>%
  #Remove "MONDO_" prefix from comorbidity names
  mutate(boolean_attribute_clean = gsub("MONDO_", "", boolean_attribute))
# Create the plot
validation_plot_mean <- ggplot(validation_plot_data_mean,
                                        aes(x = reorder(boolean_attribute_clean, -total_genes), 
                                            y = percent_correct, 
                                            fill = total_genes)) +  #
  geom_bar(stat = "identity") +
  geom_text(aes(label = paste0(percent_correct, "%")), 
            vjust = -0.5, size = 5) +
  #only show n= for number with comorbidity
  geom_text(aes(label = paste0("n=", n_with)), 
            vjust = 1.5, size = 5, color = "white", fontface = "italic") +
  scale_fill_gradient(
    low = "lightblue", 
    high = "darkblue", 
    name = "Number of Genes\nper Comorbidity"
  ) +
  labs(
    x = "Comorbidity (Ordered by Total Gene Count)", 
    y = "Validation Rate (%)",
    title = "Validation of AREA Gene-Comorbidity Associations in Independent Cohort"#,
    #subtitle = paste0("") #Validation rate: % of significant genes from AREA analysis moving in same direction in independent cohort.White text (n=) shows number of people with disease in independent cohort
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 9)
  )

print(validation_plot_mean)

###Now going to add a binomial test to this
#Essentially, 50% is what we expect by chance, however even relatively small deviation from the null is actually quite unlikly by chance with lots of genes

# Add binomial test for each comorbidity
validation_by_comorbidity_mean_stats <- validation_by_comorbidity_mean %>%
  filter(total_genes >= 10) %>%
  rowwise() %>%
  mutate(
    # Binomial test: is genes_correct/total_genes significantly different from 0.5?
    binom_pvalue = binom.test(
      x = genes_correct,           # number of successes
      n = total_genes,              # number of trials
      p = 0.5,                      # null hypothesis probability
      alternative = "greater"       # one-sided: greater than 50%
    )$p.value
  ) %>%
  ungroup() %>%
  mutate(
    significant = ifelse(binom_pvalue < 0.05, "Significant", "Not Significant"),
    stars = case_when(
      binom_pvalue < 0.001 ~ "***",
      binom_pvalue < 0.01 ~ "**",
      binom_pvalue < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  arrange(desc(total_genes))

print(validation_by_comorbidity_mean_stats)

# Overall binomial test
overall_binom <- binom.test(
  x = summary_stats_mean$correct,
  n = summary_stats_mean$total_tested,
  p = 0.5,
  alternative = "greater"
)
##most the comorbids are significant, lets add that to the plot
# Filter based on "X" number genes, add the comorbidity counts and stats
validation_plot_data_final <- validation_by_comorbidity_mean_stats %>%
  filter(total_genes >= 10) %>%
  left_join(new_cohort_comorbidity_counts %>% select(comorbidity, n_with), 
            by = c("boolean_attribute" = "comorbidity")) %>%
  # Remove "MONDO_" prefix from comorbidity names
  mutate(boolean_attribute_clean = gsub("MONDO_", "", boolean_attribute))

# Create the plot
validation_plot_final <- ggplot(validation_plot_data_final,
                                aes(x = reorder(boolean_attribute_clean, -total_genes), 
                                    y = percent_correct, 
                                    fill = total_genes)) +
  geom_bar(stat = "identity") +
  # Stars on top
  geom_text(aes(label = stars), 
            vjust = -1.5, size = 5) +
  # Percent below stars
  geom_text(aes(label = paste0(percent_correct, "%")), 
            vjust = -0.5, size = 5) +
  # only show n= for number with comorbidity
  geom_text(aes(label = paste0("n=", n_with)), 
            vjust = 1.5, size = 5, color = "white", fontface = "italic") +
  scale_fill_gradient(
    low = "lightblue", 
    high = "darkblue", 
    name = "Number of Genes\nper Comorbidity"
  ) +
  labs(
    x = "Comorbidity (Ordered by Total Gene Count)", 
    y = "Validation Rate (%)",
    title = "Validation of AREA Gene-Comorbidity Associations in Independent Cohort",
    subtitle = "*** p<0.001, ** p<0.01, * p<0.05 (binomial test vs. 50% chance)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 9)
  ) +
  ylim(0, 105)  # Extend y-axis to fit stars above bars

print(validation_plot_final)
