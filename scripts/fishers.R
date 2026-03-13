# 17_perform_fishers_testing.R

# Purpose: Run Fisher's exact test on ML features for ecotype
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(here)
  library(data.table)
})

p <- function(...) here::here(...)

processed_dir <- p("data", "processed")
results_dir   <- p("results", "fishers")
if (!dir.exists(results_dir)) dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
# Check if necessary files actually exist
if (!file.exists(pang_in)) stop("Missing input: ", pang_in)
if (!file.exists(meta_in)) stop("Missing input: ", meta_in)

# If so, proceed with constructing the feature + label matrix
pang <- readr::read_tsv(pang_in, show_col_types = FALSE)
if (!("accession" %in% colnames(pang))) {
  stop("WARNING! pangenome_transposed.tsv is missing the 'accession' column.")
}

# Read metadata and standardize ecotype
metadata <- readr::read_tsv(meta_in, show_col_types = FALSE)

standardize_ecotype <- function(x) {
  x <- as.character(x)
  stringr::str_extract(x, "(HL|LL)")
}

# Requires the ProPortal ecotype column from metadata_with_busco.tsv
if (!("Proportal Ecotype" %in% colnames(metadata))) {
  stop("WARNING! metadata_with_busco.tsv is missing the `Proportal Ecotype` column.")
}

meta_lab <- metadata %>%
  mutate(Ecotype = standardize_ecotype(`Proportal Ecotype`)) %>%
  select(accession, Ecotype)

# Join ecotype labels to gene features
ml_tbl <- pang %>%
  inner_join(meta_lab, by = "accession")

if (nrow(ml_tbl) == 0) {
  stop("Join did not produce any rows. Try checking whether 'accession' values match between pangenome and metadata.")
}

# Ensure Ecotype is HL/LL, drop stray NA ecotypes if any snuck through
ml_tbl <- ml_tbl %>%
  filter(!is.na(Ecotype)) %>%
  mutate(Ecotype = factor(Ecotype, levels = c("HL", "LL")))

if (nrow(ml_tbl) == 0) {
  stop("After filtering NA labels, no rows remain. Check your upstream ecotype data.")
}

# Shift accession to first column, and ecotype to the last
all_cols <- colnames(ml_tbl)
gene_cols <- setdiff(all_cols, c("accession", "Ecotype"))
ml_tbl <- ml_tbl %>%
  select(accession, all_of(gene_cols), Ecotype)

# Turn gene features to binary 1s and 0s instead of counts
ml_tbl <- ml_tbl %>%
  mutate(across(all_of(gene_cols), ~ suppressWarnings(as.numeric(.)))) %>%
  mutate(across(all_of(gene_cols), ~ ifelse(is.na(.), 0, .))) %>%
  mutate(across(all_of(gene_cols), ~ ifelse(. > 0, 1, 0)))

# Save the CSV
readr::write_csv(ml_tbl, ml_ready_out)

# Load necessary libraries
library(dplyr)

# Initialize a results data frame to store Fisher's test results
results <- data.frame(
  Gene = character(),
  P_Value = numeric(),
  Odds_Ratio = numeric(),
  stringsAsFactors = FALSE
)
# Ensure columns exist before we index them
if (!("Ecotype" %in% colnames(ml_tbl))) stop("ML-ready data must include 'Ecotype' as the last column.")
if (!("accession" %in% colnames(ml_tbl))) stop("ML-ready data must include 'accession' column.")

# Set positions for gene columns (after accession, and excluding final ecotype col)
gene_start_idx <- 2L
gene_end_idx   <- ncol(ml_tbl) - 1L
if (gene_end_idx < gene_start_idx) stop("No gene columns found between 'accession' and 'Ecotype'. Check your feature merge!"
# Loop through each gene column (excluding Genome and Ecotype)
for (gene in colnames(ml_tbl)[gene_start_idx:gene_end_idx]) {
  # Create a contingency table for the gene and Ecotype
  contingency_table <- table(ml_tbl[[gene]], ml_tbl$Ecotype)
  
  # If there are non-2x2 contingency tables, skip 'em 
  if (!all(dim(contingency_table) == c(2, 2))) next
  
  # Perform Fisher's exact test
  fisher_test <- fisher.test(contingency_table)
  
  # Store the results
  results <- rbind(results, data.frame(
    Gene = gene,
    P_Value = fisher_test$p.value,
    Odds_Ratio = fisher_test$estimate
  ))
}

# Adjust p-values for multiple testing using the Benjamini-Hochberg method
results$Adjusted_P_Value <- p.adjust(results$P_Value, method = "BH")

# Filter for significant results (e.g., adjusted p-value < 0.05)
significant_results <- results %>% filter(Adjusted_P_Value < 0.05)

# View the significant results
print(head(significant_results, 25))

# View the updated results table
print(head(results, 25))

# Save the updated results tables
readr::write_tsv(results, file.path(results_dir, "fishers_all_results.tsv"))
readr::write_tsv(significant_results, file.path(results_dir, "fishers_significant_results.tsv"))
