# 18_calculate_permutation_correlations.R
# Purpose:
# Analyze correlation between performance of permuted/shuffled models (MCC)
# and how often shuffled training labels accidentally match the true ecotypes (HL/LL).
# Accidental correctness is computed as the fraction of permuted training labels
# that equal the true ecotype after joining by accession. We then correlate
# MCC vs. prop_accidental_correct using Spearman and Pearson correlations.
#
# Inputs:
#   data/processed/metadata_with_busco.tsv
#   results/ecotype_perm_per_repeat/<algorithm>/rep_<01-10>/
#     - train_labels_used.tsv
#     - test_metrics_by_resample_summary.tsv
#
# Outputs:
#   results/ecotype_perm_analysis/permutation_label_match_summary.tsv
#   results/ecotype_perm_analysis/correlations_by_algorithm.tsv
#   results/ecotype_perm_analysis/correlations_by_model_family.tsv
#
# Notes:
#   - Only ecotype is analyzed here, not depth.
#   - Accessions are joined after stripping NCBI version suffix (NC_##### [.1] )

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(here)
})

# Set repo paths via here()
p <- function(...) here::here(...)

# Paths/utilities
dir_exists <- function(path) {
  out <- dir.exists(path)
  out[is.na(out)] <- FALSE
  out
}

file_exists <- function(path) {
  out <- file.exists(path)
  out[is.na(out)] <- FALSE
  out
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

# Inputs
metadata_in <- p("data", "processed", "metadata_with_busco.tsv")
task        <- "ecotype_perm_per_repeat"
algorithms  <- c("lr_full", "rf_full", "lr_reduced", "rf_reduced", "lr_pca", "rf_pca")
reps        <- sprintf("rep_%02d", 1:10) # REplicates for label shuffling

# Outputs
out_dir <- p("results", "ecotype_perm_analysis")
ensure_dir(out_dir)

out_match  <- p(out_dir, "permutation_label_match_summary.tsv")
out_alg    <- p(out_dir, "correlations_by_algorithm.tsv")
out_family <- p(out_dir, "correlations_by_model_family.tsv")

# Input checks
if (!file_exists(metadata_in)) {
  stop("Missing input: ", metadata_in, " (metadata_with_busco.tsv required in data/processed/.)")
}

# Helpers
strip_version <- function(x) str_replace(x, "\\.\\d+$", "")

normalize_true_ecotype <- function(df) {
  # Map ecotype strings like "High light adapted (HL)" to "HL" and "LL"
  df %>%
    mutate(
      accession   = str_trim(accession),
      ecotype_raw = str_trim(`Proportal Ecotype`),
      ecotype_token = str_match(ecotype_raw, "\\((HL|LL)\\)")[, 2],
      true_ecotype = dplyr::case_when(
        !is.na(ecotype_token)                                   ~ ecotype_token,
        str_detect(ecotype_raw, regex("^HL",   ignore_case = TRUE)) ~ "HL",
        str_detect(ecotype_raw, regex("^LL",   ignore_case = TRUE)) ~ "LL",
        str_detect(ecotype_raw, regex("^High", ignore_case = TRUE)) ~ "HL",
        str_detect(ecotype_raw, regex("^Low",  ignore_case = TRUE)) ~ "LL",
        TRUE ~ NA_character_
      )
    )
}

# Function to figure out how often correct labels are accidentally assigned
compute_prop_correct <- function(train_df, meta_df) {
  # train_df: accession, ecotype (shuffled labels)
  # meta_df : accession, true_ecotype from metadata
  train2 <- train_df %>%
    mutate(
      accession = str_trim(accession),
      ecotype   = str_trim(ecotype),
      accession_stripped = strip_version(accession)
    )
  
  meta2 <- meta_df %>%
    transmute(
      accession = str_trim(accession),
      true_ecotype = true_ecotype,
      accession_stripped = strip_version(accession)
    )
  
  joined <- train2 %>%
    inner_join(meta2, by = "accession_stripped") %>%
    transmute(perm_ecotype = ecotype, true_ecotype = true_ecotype)
  
  n_total <- nrow(joined)
  if (n_total == 0) {
    return(tibble(training_size = 0, prop_accidental_correct = NA_real_))
  }
  
  tibble(
    training_size = n_total,
    prop_accidental_correct = mean(joined$perm_ecotype == joined$true_ecotype)
  )
}

# Map the slew of different algorithm variants to hit everything
algo_map <- function(alg_vec) {
  alg <- tolower(alg_vec)
  family <- dplyr::case_when(
    str_starts(alg, "rf_") ~ "RF",
    str_starts(alg, "lr_") ~ "LR",
    TRUE ~ "OTHER"
  )
  variant <- dplyr::case_when(
    str_detect(alg, "_full$")    ~ "full",
    str_detect(alg, "_reduced$") ~ "reduced",
    str_detect(alg, "_pca$")     ~ "pca",
    TRUE ~ "unknown"
  )
  tibble(model_family = family, model_variant = variant)
}

# Load metadata and normalize ecotypes
metadata <- read_tsv(metadata_in, show_col_types = FALSE)
metadata_norm <- normalize_true_ecotype(metadata) %>%
  select(accession, true_ecotype)

# Aggregate across algorithms and permutation replicates
results_list <- list()

for (alg in algorithms) {
  for (rep in reps) {
    train_labels_in <- p("results", task, alg, rep, "train_labels_used.tsv")
    metrics_in      <- p("results", task, alg, rep, "test_metrics_by_resample_summary.tsv")
    
    if (!file_exists(train_labels_in) || !file_exists(metrics_in)) {
      next
    }
    
    train_labels <- read_tsv(train_labels_in, show_col_types = FALSE) %>%
      select(accession, ecotype)
    
    metrics <- read_tsv(metrics_in, show_col_types = FALSE)
    mcc_val <- metrics %>%
      filter(.metric == "mcc") %>%
      pull(mean) %>%
      dplyr::first()
    
    pc <- compute_prop_correct(train_labels, metadata_norm)
    
    results_list[[length(results_list) + 1]] <-
      tibble(
        task = task,
        algorithm = alg,
        rep = rep,
        mcc = mcc_val
      ) %>%
      bind_cols(pc)
  }
}

if (length(results_list) == 0) {
  stop("No permutation results found under results/. You need those.")
}

match_results <- bind_rows(results_list) %>%
  mutate(algorithm = tolower(algorithm)) %>%
  bind_cols(algo_map(.$algorithm))

# Save per-rep summary
write_tsv(match_results, out_match)

# Correlation metrics for MCC vs. prop_accidental_correct
cor_by_algorithm <- match_results %>%
  filter(!is.na(mcc), !is.na(prop_accidental_correct)) %>%
  group_by(task, algorithm) %>%
  summarise(
    n_perms = n(),
    spearman_mcc_vs_prop_correct = suppressWarnings(cor(mcc, prop_accidental_correct, method = "spearman", use = "complete.obs")),
    pearson_mcc_vs_prop_correct  = suppressWarnings(cor(mcc, prop_accidental_correct, method = "pearson",  use = "complete.obs")),
    .groups = "drop"
  )

write_tsv(cor_by_algorithm, out_alg)

cor_by_family <- match_results %>%
  filter(model_family %in% c("RF", "LR"), !is.na(mcc), !is.na(prop_accidental_correct)) %>%
  group_by(task, model_family) %>%
  summarise(
    n_perms = n(),
    spearman_mcc_vs_prop_correct = suppressWarnings(cor(mcc, prop_accidental_correct, method = "spearman", use = "complete.obs")),
    pearson_mcc_vs_prop_correct  = suppressWarnings(cor(mcc, prop_accidental_correct, method = "pearson",  use = "complete.obs")),
    .groups = "drop"
  )

write_tsv(cor_by_family, out_family)

message("Wrote ", out_alg, " and ", out_family)