# 16_plot_proportal_metadata_summary.R
# Script to plot available metadata for ProPortal genomes
# and clean up column names by metadata type
# 
# Inputs: inst/extdata/metadata.tsv (from script 01_fetch_and_filter_metadata.R)
#         data/*.txt (handmade metadata category groupings like environment_metadata.txt, etc.)
#
# Output: plots/metadata_summary.(png, pdf, svg) plus provenance TSVs

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
})

# Set repo paths via here()
p <- function(...) here::here(...)

metadata_in <- p("inst", "extdata", "metadata.tsv")
groups_dir  <- p("data")
plots_dir   <- p("plots")
ensure_dir(plots_dir)

file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir  <- function(path) { if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }

# Wee helper to write png/pdf/svg with the same name
save_all <- function(plot_obj, out_stem, width = 6, height = 8, dpi = 600) {
  ggsave(paste0(out_stem, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(out_stem, ".pdf"), plot_obj, width = width, height = height, device = grDevices::pdf)
  ggsave(paste0(out_stem, ".svg"), plot_obj, width = width, height = height)
}

if (!file_exists(metadata_in)) {
  stop("Missing input: ", metadata_in, "\nRun step 01 or place ProPortal metadata in inst/extdata/metadata.tsv")
}

# Load existing ProPortal metadata
pro_genomes <- readr::read_tsv(metadata_in, col_names = TRUE, show_col_types = FALSE)

# Cleanup column names
clean_colnames <- function(x) {
  x <- tolower(x)
  x <- str_replace_all(x, "%", "pc")
  x <- str_replace_all(x, "\\.|/|-|\\*", "_")
  x <- str_replace_all(x, "\\([^\\)]+\\)", "")
  x <- str_replace_all(x, " ", "_")
  x <- str_replace_all(x, "_+", "_")
  x <- str_replace_all(x, "_$|^_", "")
  x
}
cols_proportal <- colnames(pro_genomes)
colnames(pro_genomes) <- clean_colnames(cols_proportal)

# Load metadata attribute groups from data/*.txt
group_files <- list.files(groups_dir, pattern = "_metadata\\.txt$", full.names = TRUE)
metadata_attr_groups <- purrr::map_df(group_files, function(x) {
  df <- readr::read_tsv(x, col_names = c("attribute", "description"), comment = "#", show_col_types = FALSE)
  df$group <- str_replace(basename(x), "_metadata\\.txt$", "")
  df
}) %>% 
  bind_rows()

# Normalize attribute names
metadata_attr_groups$attribute <- clean_colnames(metadata_attr_groups$attribute)

# Summarize non-NA counts for all columns
metadata_summary <- purrr::map_df(colnames(pro_genomes), function(x) {
  tibble(attribute = x, n = sum(!is.na(pro_genomes[[x]])))
}) %>%
  arrange(desc(n), attribute)

# Save the raw table for data provenance
readr::write_tsv(metadata_summary, p(plots_dir, "metadata_summary_availability_all.tsv"))

# Environment-only bar plot
envt_cols <- metadata_attr_groups %>%
  filter(group == "environment") %>%
  pull(attribute)

metadata_envt <- metadata_summary %>%
  filter(attribute %in% envt_cols) %>%
  mutate(attribute = forcats::fct_reorder(attribute, n))

p_env <- ggplot(metadata_envt, aes(x = attribute, y = n)) +
  geom_bar(stat = "identity", fill = "#9ecae1") +
  coord_flip() +
  theme_bw() +
  labs(x = "Metadata attribute", y = "Number of genomes with attribute") +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))

save_all(p_env, p(plots_dir, "metadata_environment_availability"))

# Merge availability with attribute descriptions/groups
metadata_summary <- left_join(metadata_summary, metadata_attr_groups, by = "attribute")

# Grouped bar plot
metadata_forplot <- metadata_summary %>%
  mutate(attribute_group = paste0(group, ": ", attribute)) %>%
  mutate(attribute_group = forcats::fct_reorder(attribute_group, n)) %>%
  filter(!is.na(group)) %>%
  filter(!group %in% c("genome", "sequencing", "data_stats", "project_contact", "project_info", "jgi")) %>%
  filter(attribute != "relevance") %>%
  filter(n > 20)

p_group <- ggplot(metadata_forplot, aes(x = attribute_group, y = n, fill = group)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_bw() +
  labs(x = "Metadata attribute", y = "No. of genomes with attribute info (n>20)") +
  scale_x_discrete(labels = function(x) sub("^[^:]+: ", "", x)) +
  scale_fill_brewer(palette = "Pastel1") +
  theme(axis.text   = element_text(size = 8),
        axis.title  = element_text(size = 10),
        legend.text = element_text(size = 8),
        legend.title= element_text(size = 10)) +
  guides(fill = guide_legend(title = "Metadata type"))

save_all(p_group, p(plots_dir, "metadata_summary"))