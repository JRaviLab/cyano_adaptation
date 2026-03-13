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
# Load ML ready dataset
library(data.table)
ml_data <- fread("/pl/active/jravilab/BRaVE/cyano_fishers/cyano_mlReady_data.csv")
# This ML ready data was generated from Evan's basic_ML.R script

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
