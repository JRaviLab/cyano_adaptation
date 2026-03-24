# 20_bakta_summary_stats_and_clade_analysis.R
# Purpose:
#   - Parse Bakta per-genome summary files
#   - Join Bakta metrics with genome metadata
#   - Coerce numeric fields and compute derived features
#   - Perform ecotype- and clade-level statistical tests
#   - Generate clade-level boxplots for key genome features
#
# Inputs:
#   data/bakta/**/**/*.txt
#   data/processed/metadata_with_busco.tsv
#
# Outputs:
#   data/processed/bakta_summary_stats.tsv
#   data/processed/bakta_with_metadata.tsv
#   data/processed/bakta_with_metadata_numeric.tsv
#   plots/bakta_clade_comparison.pdf
#
# Notes:
#   - All statistical analyses and plots are restricted to genomes with
#     BUSCO completeness >= 75%, matching ML training cutoffs elsewhere.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(cowplot)
  library(rstatix)
})

# Set repo paths via here()
p <- function(...) here::here(...)

dir_exists <- function(path) { out <- dir.exists(path); out[is.na(out)] <- FALSE; out }
file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir <- function(path) { if (!dir_exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }
`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x)==0) y else x

# Paths
bakta_root  <- p("data", "bakta")
metadata_in <- p("data", "processed", "metadata_with_busco.tsv")

stats_out_1 <- p("data", "processed", "bakta_summary_stats.tsv")
stats_out_2 <- p("data", "processed", "bakta_with_metadata.tsv")
stats_out_3 <- p("data", "processed", "bakta_with_metadata_numeric.tsv")
plots_dir <- plot_out
ensure_dir(plots_dir)
plot_prefix <- p(plots_dir, "bakta_clade_comparison")

# Fetch Bakta summary files
bakta_txt_files <- list.files(
  path = bakta_root,
  pattern = "\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(bakta_txt_files) == 0)
  stop("No Bakta .txt summary files found under: ", bakta_root)

# Parse stuff out of Bakta summaries
parse_bakta_file <- function(txt_file) {
  
  lines <- readLines(txt_file, warn = FALSE)
  accession <- str_extract(txt_file, "GCA_\\d+\\.\\d+")
  
  tibble(line = lines) %>%
    filter(str_detect(line, ":")) %>%
    mutate(
      key   = str_trim(str_match(line, "^([^:]+):")[, 2]),
      value = str_trim(str_match(line, ":(.*)$")[, 2]),
      accession = accession
    ) %>%
    filter(
      key != "",
      !key %in% c("Sequence(s)", "Annotation", "Bakta")
    ) %>%
    select(accession, key, value)
}

# Parse all Bakta summaries
bakta_long <- map_dfr(bakta_txt_files, parse_bakta_file)

# Pivot!
bakta_wide <- bakta_long %>%
  pivot_wider(
    id_cols = accession,
    names_from = key,
    values_from = value
  )

write_tsv(bakta_wide, stats_out_1)
message("Saved Bakta summary table: ", stats_out_1)

# Load and join metadata
metadata <- read_tsv(metadata_in, show_col_types = FALSE) %>%
  mutate(accession = str_extract(accession, "GCA_\\d+\\.\\d+")) %>%
  filter(!is.na(accession))

bakta_annotated <- bakta_wide %>%
  left_join(metadata, by = "accession")

stopifnot(nrow(bakta_annotated) == nrow(bakta_wide))

write_tsv(bakta_annotated, stats_out_2)
message("Saved Bakta + metadata table: ", stats_out_2)

# Coerce numeric columns
numeric_bakta_cols <- c(
  "Length","Count","GC","N50","N90","N ratio","coding density",
  "tRNAs","tmRNAs","rRNAs","ncRNAs","ncRNA regions",
  "CRISPR arrays","CDSs","pseudogenes","hypotheticals",
  "sORFs","gaps","oriCs","oriVs","oriTs"
)

numeric_metadata_cols <- c(
  "BUSCO_completeness","depth_m","depth_value","busco_value"
)

bakta_numeric <- bakta_annotated %>%
  mutate(
    across(any_of(numeric_bakta_cols), ~ suppressWarnings(as.numeric(.x))),
    across(any_of(numeric_metadata_cols), ~ suppressWarnings(as.numeric(.x)))
  )

write_tsv(bakta_numeric, stats_out_3)
message("Saved numeric Bakta table: ", stats_out_3)

# Derived features and a bit of cleanup
bakta <- bakta_numeric %>%
  rename_with(~ gsub(" ", "_", .x)) %>%
  mutate(
    genome_mbp = Length / 1e6,
    CDSs_per_mbp = CDSs / genome_mbp,
    hypothetical_fraction = hypotheticals / CDSs,
    RNAs_total = tRNAs + rRNAs + ncRNAs,
    Proportal_Ecotype = factor(Proportal_Ecotype),
    Proportal_Clade   = factor(Proportal_Clade)
  )

# Restrict to higher completeness genomes like the ML training set
bakta_hq <- bakta %>%
  filter(!is.na(BUSCO_completeness),
         BUSCO_completeness >= 75)

bakta_hq_clade <- bakta_hq %>%
  filter(
    !is.na(Proportal_Clade),
    Proportal_Clade != "Not Assigned"
  )

# Statistical tests
features_all <- c(
  "GC",
  "genome_mbp",
  "CDSs",
  "CDSs_per_mbp",
  "hypothetical_fraction",
  "coding_density"
)

ecotype_tests <- map_dfr(features_all, function(feat) {
  bakta_hq %>%
    filter(!is.na(.data[[feat]]),
           !is.na(Proportal_Ecotype)) %>%
    wilcox_test(
      formula = as.formula(paste(feat, "~ Proportal_Ecotype"))
    ) %>%
    mutate(feature = feat)
})

ecotype_effects <- map_dfr(features_all, function(feat) {
  bakta_hq %>%
    filter(!is.na(.data[[feat]]),
           !is.na(Proportal_Ecotype)) %>%
    wilcox_effsize(
      formula = as.formula(paste(feat, "~ Proportal_Ecotype"))
    ) %>%
    mutate(feature = feat)
})

clade_tests <- map_dfr(features_all, function(feat) {
  bakta_hq_clade %>%
    filter(!is.na(.data[[feat]])) %>%
    rstatix::kruskal_test(
      formula = as.formula(paste(feat, "~ Proportal_Clade"))
    ) %>%
    mutate(feature = feat)
}) %>%
  arrange(p)

# Post-hoc Dunn tests
posthoc_features <- c(
  "GC",
  "hypothetical_fraction",
  "coding_density",
  "CDSs_per_mbp",
  "genome_mbp",
  "CDSs"
)

clade_posthoc <- map_dfr(posthoc_features, function(feat) {
  bakta_hq_clade %>%
    filter(!is.na(.data[[feat]])) %>%
    dunn_test(
      formula = as.formula(paste(feat, "~ Proportal_Clade")),
      p.adjust.method = "BH"
    ) %>%
    mutate(feature = feat)
})

# Save the raw results out
write_tsv(ecotype_tests,  p(plots_dir, "bakta_ecotype_tests_hq.tsv"))
write_tsv(ecotype_effects, p(plots_dir, "bakta_ecotype_effects_hq.tsv"))
write_tsv(clade_tests,   p(plots_dir, "bakta_clade_tests_hq.tsv"))

# Sup table: Ecotype differences, but slightly cleaner for display
ecotype_summary <- ecotype_tests %>%
  left_join(
    ecotype_effects %>%
      select(feature, effsize, magnitude),
    by = "feature"
  ) %>%
  transmute(
    feature,
    group_HL_n = n1,
    group_LL_n = n2,
    wilcox_statistic = statistic,
    p_value = p,
    effect_size = effsize,
    effect_magnitude = magnitude
  ) %>%
  arrange(p_value)

ecotype_out <- p("plots", "supplemental_ecotype_differences.tsv")
write_tsv(ecotype_summary, ecotype_out)

message("Saved supplemental ecotype stats table: ", ecotype_out)

# Sup table: Clade differences (global tests) but cleaner for display
clade_summary <- clade_tests %>%
  transmute(
    feature,
    n,
    kruskal_statistic = statistic,
    df,
    p_value = p
  ) %>%
  arrange(p_value)

clade_global_out <- p("plots", "supplemental_clade_global_tests.tsv")
write_tsv(clade_summary, clade_global_out)

message("Saved supplemental clade global stats table: ", clade_global_out)

# Sup table: Clade post-hoc comparisons but cleaner for display
clade_posthoc_clean <- clade_posthoc %>%
  transmute(
    feature,
    clade_1 = group1,
    clade_2 = group2,
    z_statistic = statistic,
    p_value = p,
    p_value_adj = p.adj
  ) %>%
  arrange(feature, p_value_adj)

clade_posthoc_out <- p("plots", "supplemental_clade_posthoc_dunn.tsv")
write_tsv(clade_posthoc_clean, clade_posthoc_out)

message("Saved supplemental clade post-hoc table: ", clade_posthoc_out)

# Clade-level boxplots
clade_colors <- c(
  "HLI"      = "#D55E00",
  "HLII"     = "#E69F00",
  "HLVI"     = "#CC79A7",
  "LLI"      = "#0072B2",
  "LLII/III" = "#009E73",
  "LLIV"     = "#004488"
)

bakta_plot <- bakta_hq %>%
  filter(!is.na(Proportal_Clade),
         Proportal_Clade %in% names(clade_colors)) %>%
  mutate(
    Proportal_Clade = factor(
      Proportal_Clade,
      levels = names(clade_colors)
    )
  )

clade_boxplot <- function(df, yvar, ylab) {
  ggplot(df, aes(x = Proportal_Clade,
                 y = .data[[yvar]],
                 fill = Proportal_Clade)) +
    geom_boxplot(width = 0.75, outlier.shape = NA) +
    scale_fill_manual(values = clade_colors, guide = "none") +
    labs(x = NULL, y = ylab) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
}

p_final <- plot_grid(
  clade_boxplot(bakta_plot, "genome_mbp", "Genome size (Mbp)"),
  clade_boxplot(bakta_plot, "coding_density", "Coding density (%)"),
  clade_boxplot(bakta_plot, "hypothetical_fraction", "Fraction hypothetical CDSs"),
  clade_boxplot(bakta_plot, "GC", "GC content (%)"),
  labels = c("A", "B", "C", "D"),
  ncol = 2
)

# Save clade-level comparison plots
ggsave(
  filename = paste0(plot_prefix, ".png"),
  plot = p_final,
  width = 10,
  height = 8,
  dpi = 300
)

ggsave(
  filename = paste0(plot_prefix, ".svg"),
  plot = p_final,
  width = 10,
  height = 8,
  device = "svg"
)

message("Saved clade comparison plots:")
message("  ", plot_prefix, ".png")
message("  ", plot_prefix, ".svg")