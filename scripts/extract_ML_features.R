# Not sure what number script yet, still finalizing and will update later

# Purpose: Extract the sequences of the top features from the top-performing ML model and run in MolEvolvR
# Step 1. Figure out which model was the highest performing.
# LR PCA had the highest MCC for the ecotype prediction
# RF PCA had the highest MCC for depth prediction

# Step 2. Determine which pangenome file outputs are needed for mapping group/gene names to sequences

# Step 3. Extract the top genes and run in MolEvolvR

# Overview
# Two metrics were used to evaluate features:
# Mean Absolute Contribution: Reflects the average magnitude of a feature's contribution across runs.
# Frequency: Indicates how often a feature appeared across all runs.

# Normalization: Both metrics were normalized to a scale of 0 to 1 to ensure comparability.
# Weighted Combination: A combined score was calculated for each feature as a weighted sum of the normalized metrics:
# Combined Score = (Weight1 * Normalized Contribution) + (Weight2 * Normalized Frequency)
# Initial weights were chosen (e.g., 0.5 for both metrics), but these could be adjusted based on domain knowledge or further analysis.

# Ranking:Features were ranked in descending order based on their combined scores.
# Selection: The top n features with the highest combined scores were selected as the most important features.

# This is for ecotype LR PCA which was the best performing model by MCC for ecotype prediction
# Since this is LR, take into account the signs of the features
# Load necessary library
library(dplyr)

# Load the data
contribution_df <- read.table("/pl/active/jravilab/BRaVE/manuscript/results/lr_pca/pca/best_pc_gene_contribution_summary.tsv", header = TRUE, sep = "\t")
frequency_df <- read.table("/pl/active/jravilab/BRaVE/manuscript/results/lr_pca/pca/best_pc_gene_frequency.tsv", header = TRUE, sep = "\t")

# Merge the two data frames on the 'Gene' column
merged_df <- merge(contribution_df, frequency_df, by = "Gene")

# Separate features into positive (LL) and negative (HL) contributions
positive_features <- merged_df %>% filter(mean_signed_contribution > 0)
negative_features <- merged_df %>% filter(mean_signed_contribution < 0)

# Normalize the 'mean_abs_contribution' and 'frequency' columns for each group
normalize <- function(df) {
  df %>%
    mutate(
      normalized_contribution = (mean_abs_contribution - min(mean_abs_contribution)) / 
                                (max(mean_abs_contribution) - min(mean_abs_contribution)),
      normalized_frequency = (frequency - min(frequency)) / 
                             (max(frequency) - min(frequency))
    )
}

positive_features <- normalize(positive_features)
negative_features <- normalize(negative_features)

# Compute the combined score (adjust weights as needed)
weight_contribution <- 0.5
weight_frequency <- 0.5

positive_features <- positive_features %>%
  mutate(combined_score = weight_contribution * normalized_contribution +
                          weight_frequency * normalized_frequency)

negative_features <- negative_features %>%
  mutate(combined_score = weight_contribution * normalized_contribution +
                          weight_frequency * normalized_frequency)

# Rank genes by the combined score within each group
positive_features <- positive_features %>%
  arrange(desc(combined_score))

negative_features <- negative_features %>%
  arrange(desc(combined_score))

# Select the top n features for each phenotype/ecotype
n <- 50  # Change this to your desired number of features
top_positive_features <- head(positive_features, n)
top_negative_features <- head(negative_features, n)

# Save the top features to files 
write.table(top_positive_features, "/scratch/alpine/cvang@xsede.org/cyano/ecotype_LR-PCA_top_LL_features.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(top_negative_features, "/scratch/alpine/cvang@xsede.org/cyano/ecotype_LR-PCA_top_HL_features.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# Print the top features for each phenotype/ecotype
print("Top features for LL (positive contributions):")
print(top_positive_features)

print("Top features for HL (negative contributions):")
print(top_negative_features)
```

```{r}
# Load necessary libraries
library(ggplot2)
library(dplyr)

# Load the data
top_positive_features <- read.table("/scratch/alpine/cvang@xsede.org/cyano/ecotype_LR-PCA_top_LL_features.tsv", header = TRUE, sep = "\t")
top_negative_features <- read.table("/scratch/alpine/cvang@xsede.org/cyano/ecotype_LR-PCA_top_HL_features.tsv", header = TRUE, sep = "\t")

# Define a pastel color palette
pastel_colors <- c("#FFB3BA", "#FFDFBA", "#FFFFBA", "#BAFFC9", "#BAE1FF")

# Plot for top positive features
plot_positive <- ggplot(top_positive_features, aes(x = reorder(Gene, combined_score), y = combined_score)) +
  geom_bar(stat = "identity", fill = pastel_colors[4], color = "black", width = 0.7) +
  coord_flip() +
  labs(
    title = "Top 50 Positive Features (LL)",
    x = "Gene",
    y = "Combined Score"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 10))

# Plot for top negative features
plot_negative <- ggplot(top_negative_features, aes(x = reorder(Gene, combined_score), y = combined_score)) +
  geom_bar(stat = "identity", fill = pastel_colors[1], color = "black", width = 0.7) +
  coord_flip() +
  labs(
    title = "Top 50 Negative Features (HL)",
    x = "Gene",
    y = "Combined Score"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 10))

# Combine the datasets for a unified plot
top_positive_features <- top_positive_features %>% mutate(Contribution = "Positive")
top_negative_features <- top_negative_features %>% mutate(Contribution = "Negative")
combined_features <- bind_rows(top_positive_features, top_negative_features)

# Plot for combined features
plot_combined <- ggplot(combined_features, aes(x = reorder(Gene, combined_score), y = combined_score, fill = Contribution)) +
  geom_bar(stat = "identity", color = "black", width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = c("Positive" = pastel_colors[4], "Negative" = pastel_colors[1])) +
  labs(
    title = "Top 50 Features (Positive and Negative)",
    x = "Gene",
    y = "Combined Score",
    fill = "Contribution"
  ) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 10))

# Save the plots
ggsave("/scratch/alpine/cvang@xsede.org/cyano/top_positive_features_plot.png", plot = plot_positive, width = 8, height = 10, dpi = 300)
ggsave("/scratch/alpine/cvang@xsede.org/cyano/top_negative_features_plot.png", plot = plot_negative, width = 8, height = 10, dpi = 300)
ggsave("/scratch/alpine/cvang@xsede.org/cyano/top_combined_features_plot.png", plot = plot_combined, width = 10, height = 12, dpi = 300)

# Print the plots
print(plot_positive)
print(plot_negative)
print(plot_combined)
```

```{r}
# Instead of group names, use the annotated names from the gene_annotation.csv in the pangenome folder 
# Load necessary libraries
library(jsonlite)
library(dplyr)
library(tidyverse)

top_positive_features <- read.table("/Users/jravilab/Documents/cyano/ecotype_LR-PCA_top_LL_features.tsv", header = TRUE, sep = "\t")
top_negative_features <- read.table("/Users/jravilab/Documents/cyano/ecotype_LR-PCA_top_HL_features.tsv", header = TRUE, sep = "\t")

# Step 1: Parse the JSON file
annotated_clusters <- fromJSON("/Users/jravilab/Documents/cyano/annotated_clusters.json")

# Step 2: Create a mapping table
# Flatten the JSON structure to create a data frame with Gene and gene_id
mapping_df <- annotated_clusters %>%
  enframe(name = "Gene", value = "data") %>%
  unnest_wider(data) %>%
  unnest(gene_id) %>%
  select(Gene, gene_id)

write.table(mapping_df, "/Users/jravilab/Documents/cyano/mapping_df.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

# Step 3: Join the mapping with top_negative_features and top_positive_features
top_negative_features <- top_negative_features %>%
  left_join(mapping_df, by = "Gene")

top_positive_features <- top_positive_features %>%
  left_join(mapping_df, by = "Gene")

# Step 4: Join with gene_annotation to enrich the data
gene_annotation <- read.csv("/Users/jravilab/Documents/cyano/gene_annotation.csv", header = TRUE)

top_negative_features <- top_negative_features %>%
  left_join(gene_annotation, by = "gene_id")

top_positive_features <- top_positive_features %>%
  left_join(gene_annotation, by = "gene_id")

# Save updated top features with mapped names for plotting
write.table(top_positive_features, "/Users/jravilab/Documents/cyano/top_positive_features_with_names.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(top_negative_features, "/Users/jravilab/Documents/cyano/top_negative_features_with_names.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
```


```{r}
# Need to map features to their sequences so that I can submit to MolEvolvR
# Load necessary libraries
library(Biostrings)
library(dplyr)

# Load the FASTA file
fasta_sequences <- readAAStringSet("/Users/jravilab/Documents/cyano/representative_clusters_prot.fasta")

# Step 1: Extract and clean gene_id from FASTA headers
fasta_headers <- names(fasta_sequences)
fasta_gene_ids <- sapply(fasta_headers, function(header) {
  # Extract the second part of the header (gene_id) and remove trailing commas
  str_trim(str_remove(strsplit(header, " ")[[1]][2], ","))
})

# Create a mapping of gene_id to full FASTA header
fasta_mapping <- data.frame(
  gene_id = fasta_gene_ids,
  header = fasta_headers,
  stringsAsFactors = FALSE
)

# Step 2: Filter sequences for top positive features
# Ensure gene_id in top_positive_features matches the extracted gene_id
positive_gene_ids <- top_positive_features$gene_id

# Find matching sequences
matching_positive_indices <- which(fasta_mapping$gene_id %in% positive_gene_ids)
positive_fasta <- fasta_sequences[matching_positive_indices]

# Write the sequences to a FASTA file
writeXStringSet(positive_fasta, filepath = "/Users/jravilab/Documents/cyano/top_positive_features.fasta")

# Step 3: Repeat for top negative features
negative_gene_ids <- top_negative_features$gene_id
matching_negative_indices <- which(fasta_mapping$gene_id %in% negative_gene_ids)
negative_fasta <- fasta_sequences[matching_negative_indices]

# Write the sequences to a FASTA file
writeXStringSet(negative_fasta, filepath = "/Users/jravilab/Documents/cyano/top_negative_features.fasta")

# Print a message
cat("FASTA files for top positive and negative features have been created.\n")

# Submit the fasta files to MolEvolvR
```

