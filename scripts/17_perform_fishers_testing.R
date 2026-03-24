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

# Wee helper to write png/pdf/svg with the same name
save_all <- function(plot_obj, out_stem, width = 6, height = 8, dpi = 600) {
  ggsave(paste0(out_stem, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(out_stem, ".pdf"), plot_obj, width = width, height = height, device = grDevices::pdf)
  ggsave(paste0(out_stem, ".svg"), plot_obj, width = width, height = height)
}
# Simple volcano plot
## Build per-gene summary with HL/LL counts
ec_levels <- c("HL", "LL")
ml_tbl$Ecotype <- factor(ml_tbl$Ecotype, levels = ec_levels)
# Define ecotype palette
ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")
# ID gene cols
gene_cols <- setdiff(colnames(ml_tbl), c("accession", "Ecotype"))
# Count summary of presence or absence per HL or LL ecotype with directionality
counts_summary <- purrr::map_dfr(gene_cols, function(g) {
  x <- ml_tbl[[g]]
  tibble(
    Gene       = g,
    HL_present = sum(x == 1 & ml_tbl$Ecotype == "HL", na.rm = TRUE),
    HL_absent  = sum(x == 0 & ml_tbl$Ecotype == "HL", na.rm = TRUE),
    LL_present = sum(x == 1 & ml_tbl$Ecotype == "LL", na.rm = TRUE),
    LL_absent  = sum(x == 0 & ml_tbl$Ecotype == "LL", na.rm = TRUE)
  )
})
# Merge the counts with the Fisher results, and build a volcano
volcano_df <- results %>%
  left_join(counts_summary, by = "Gene") %>%
  mutate(
    log2OR         = log2(Odds_Ratio),
    neglog10_adjP  = -log10(Adjusted_P_Value),
    significant    = Adjusted_P_Value < 0.05,
    # Capturing the direction of odds ratio wrt ecotype
    ## Or put another way, with our 2x2s, left skew = HL, right skew = LL
    hl_prop        = HL_present / pmax(HL_present + HL_absent, 1L),
    ll_prop        = LL_present / pmax(LL_present + LL_absent, 1L),
    direction      = dplyr::case_when(
      hl_prop > ll_prop ~ "HL",
      ll_prop > hl_prop ~ "LL",
      TRUE              ~ "tie"
    )
  )
# Replace any broken infinity log2 odds ratios with NA
volcano_df <- volcano_df %>%
  mutate(
    log2OR = ifelse(is.infinite(log2OR), NA_real_, log2OR)
  )
# Behold the volcano
volcano_df <- volcano_df %>%
  mutate(
    color_key = dplyr::case_when(
      significant & direction == "HL" ~ "HL",
      significant & direction == "LL" ~ "LL",
      TRUE                            ~ "nonsig"
    )
  )
palette_full <- c(ecotype_cols, "nonsig" = "gray65")
p_volcano <- ggplot(volcano_df, aes(x = log2OR, y = neglog10_adjP)) +
  # Throw in the non-significant layer first
  geom_point(
    data = subset(volcano_df, color_key == "nonsig"),
    color = palette_full[["nonsig"]], alpha = 0.35, size = 1.6, na.rm = TRUE
  ) +
  # Then add significant points with color determined by direction
  geom_point(
    data = subset(volcano_df, color_key != "nonsig"),
    aes(color = color_key),
    alpha = 0.85, size = 1.9, na.rm = TRUE
  ) +
  scale_color_manual(values = palette_full, breaks = c("HL","LL"), name = "Enriched") +
  labs(x = "log2(odds ratio)", y = "-log10(FDR)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
# If you want a dashed significance cutoff line
#p_volcano <- p_volcano +
 # geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray40")
# Save volcano
save_all(p_volcano, file.path(results_dir, "fishers_volcano"))
