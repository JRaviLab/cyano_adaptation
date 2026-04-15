# 22_extract_ML_features.R

# Purpose: Extract the sequences of the top features from ML models and run in MolEvolvR
# Step 1. Choose models.
# Ecotype LR and RF MCC scores were high across model permutations. Will take the
# full feature spaces to avoid hiding any possible gene contributors.
# RF PCA had the lowest error for depth prediction. Will use just RF PCA.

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

# Ranking: Features were ranked in descending order based on their combined scores.
# Selection: The top n features with the highest combined scores were selected as the most important features.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(Biostrings)
  library(here)
})

# Adjustable parameters
n_top_features      <- 50L
min_freq_fraction   <- 0.20
weight_importance   <- 0.5
weight_frequency    <- 0.5

# Defining relative instead of absolute paths
p <- function(...) here::here(...)

lr_dir   <- p("results", "ecotype", "lr_full")
rf_dir   <- p("results", "ecotype", "rf_full")
out_dir  <- p("results", "ecotype", "lr_rf_union")

# Load pangenome data
fasta_in <- p("data", "representative_clusters_prot.fasta.gz")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(p("results", "depth_regression", "rf_pca"), recursive = TRUE, showWarnings = FALSE)

range01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) == 0) return(rep(0, length(x)))
  (x - r[1]) / diff(r)
}

## Ecotype models
# LR‑full feature processing
lr_freq <- read_tsv(p(lr_dir, "vip_feature_frequency.tsv"), col_types = cols())
lr_imp  <- read_tsv(p(lr_dir, "vip_features_signed_final_fit.tsv"), col_types = cols())

lr_df <- lr_freq %>%
  inner_join(lr_imp, by = "Variable")

lr_min_freq <- ceiling(min_freq_fraction * max(lr_df$frequency))

lr_df <- lr_df %>%
  filter(frequency >= lr_min_freq) %>%
  mutate(
    norm_importance = range01(Importance),
    norm_frequency  = frequency / max(frequency),
    combined_score  = weight_importance * norm_importance +
      weight_frequency  * norm_frequency,
    ecotype = case_when(
      Direction < 0 ~ "HL",
      Direction > 0 ~ "LL",
      TRUE          ~ NA_character_
    )
  ) %>%
  arrange(desc(combined_score))

lr_top <- lr_df %>% slice_head(n = n_top_features)

# RF‑full feature processing
rf_freq <- read_tsv(p(rf_dir, "vip_feature_frequency.tsv"), col_types = cols())
rf_imp  <- read_tsv(p(rf_dir, "vip_features_final_fit.tsv"), col_types = cols())

rf_df <- rf_freq %>%
  inner_join(rf_imp, by = "Variable")

rf_min_freq <- ceiling(min_freq_fraction * max(rf_df$frequency))

rf_df <- rf_df %>%
  filter(frequency >= rf_min_freq) %>%
  mutate(
    norm_importance = range01(Importance),
    norm_frequency  = frequency / max(frequency),
    combined_score  = weight_importance * norm_importance +
      weight_frequency  * norm_frequency
  ) %>%
  arrange(desc(combined_score))

rf_top <- rf_df %>% slice_head(n = n_top_features)

# Save full-feature LR top genes with LR directionality
lr_top_out <- p(out_dir, sprintf("lr_full_top%d_features.tsv", n_top_features))
write_tsv(
  lr_top %>%
    select(
      Variable,
      ecotype,
      frequency,
      Importance,
      combined_score
    ),
  lr_top_out
)

message("Saved LR_full top ", n_top_features, " features: ", lr_top_out)

# Save full-feature RF top genes
rf_top_out <- p(out_dir, sprintf("rf_full_top%d_features.tsv", n_top_features))
write_tsv(
  rf_top %>%
    select(
      Variable,
      frequency,
      Importance,
      combined_score
    ),
  rf_top_out
)

message("Saved RF_full top ", n_top_features, " features: ", rf_top_out)

# The LR–RF overlap set (assuming these are reliable signal to show up in both)
overlap_vars <- intersect(lr_top$Variable, rf_top$Variable)

overlap_df <- lr_top %>%
  filter(Variable %in% overlap_vars) %>%
  select(
    Variable,
    ecotype,
    lr_frequency        = frequency,
    lr_importance       = Importance,
    lr_combined_score   = combined_score
  ) %>%
  left_join(
    rf_top %>%
      select(
        Variable,
        rf_frequency      = frequency,
        rf_importance     = Importance,
        rf_combined_score = combined_score
      ),
    by = "Variable"
  ) %>%
  arrange(desc(lr_combined_score))

overlap_tsv <- p(out_dir, sprintf("lr_rf_overlap_top%d.tsv", n_top_features))
write_tsv(overlap_df, overlap_tsv)

message("Saved LR–RF overlap table: ", overlap_tsv)

## RF PCA showed the lowest RMSE among PCA-based depth models
## Overall performance was modest; analysis included for completeness
# Load gene-level frequency within PC1
rf_pca_freq <- read_tsv(
  p("results", "depth_regression", "rf_pca", "best_pc_gene_frequency.tsv"),
  col_types = cols()
)

# Keep only PC1-associated genes; rename Gene -> Variable for consistency with ecotype models
rf_pca_genes <- rf_pca_freq %>%
  filter(best_pc == "PC1") %>%
  arrange(desc(frequency)) %>%
  slice_head(n = n_top_features) %>%
  rename(Variable = Gene)

# Save table
rf_pca_out <- p("results", "depth_regression", "rf_pca", sprintf("rf_pca_top%d_pc1_genes.tsv", n_top_features))
write_tsv(rf_pca_genes, rf_pca_out)

message("Saved RF_PCA top ", n_top_features, " PC1 genes for depth prediction.")

# FASTA extraction for MolEvolvR (ecotype)
aa <- readAAStringSet(fasta_in)
aa_names <- names(aa)

fasta_ids <- str_extract(aa_names, "^[^\\s]+")

fasta_map <- tibble(
  Variable = fasta_ids,
  header   = aa_names
)

keep_headers <- fasta_map %>%
  filter(Variable %in% overlap_vars) %>%
  pull(header)

aa_out <- aa[match(keep_headers, names(aa))]

fasta_out <- p(out_dir, sprintf("lr_rf_overlap_top%d.fasta", n_top_features))
writeXStringSet(aa_out, fasta_out)

message("Saved FASTA for MolEvolvR: ", fasta_out)

# Extract FASTA for LR-full top features
lr_fasta_headers <- fasta_map %>%
  filter(Variable %in% lr_top$Variable) %>%
  pull(header)

lr_fasta <- aa[match(lr_fasta_headers, names(aa))]
writeXStringSet(
  lr_fasta,
  p(out_dir, sprintf("lr_full_top%d_features.fasta", n_top_features))
)

message("Saved FASTA for LR_full top features.")


# Extract FASTA for RF-full top features
rf_fasta_headers <- fasta_map %>%
  filter(Variable %in% rf_top$Variable) %>%
  pull(header)

rf_fasta <- aa[match(rf_fasta_headers, names(aa))]
writeXStringSet(
  rf_fasta,
  p(out_dir, sprintf("rf_full_top%d_features.fasta", n_top_features))
)

message("Saved FASTA for RF_full top features.")

# Extract FASTA for RF PCA top PC1 genes
rf_pca_fasta_headers <- fasta_map %>%
  filter(Variable %in% rf_pca_genes$Variable) %>%
  pull(header)

rf_pca_fasta <- aa[match(rf_pca_fasta_headers, names(aa))]

writeXStringSet(
  rf_pca_fasta,
  filepath = p("results", "depth_regression", "rf_pca", sprintf("rf_pca_top%d_pc1_genes.fasta", n_top_features))
)

message("Saved FASTA for RF_PCA PC1 genes.")
# Submit the fasta files to MolEvolvR
