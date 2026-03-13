# 16_plot_proportal_metadata_summary.R
# Script to plot available metadata for ProPortal genomes
# and clean up column names by metadata type
#
# Inputs:
#   inst/extdata/metadata.tsv
#   data/*.txt (hand-curated metadata groupings)
#
# Outputs:
#   plots/metadata_environment_availability.(png,pdf,svg)
#   plots/metadata_summary.(png,pdf,svg)
#   plots/metadata_summary_availability_all.tsv
#   plots/metadata_summary_availability_grouped.tsv
#   plots/metadata_envt_attributes_missing.tsv
#   plots/metadata_counts_diff.tsv

suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(RColorBrewer)
})

# Helpers
p <- function(...) here::here(...)
file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir  <- function(path) { if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }

# Plot saver function
save_all <- function(plot_obj, out_stem, width = 6, height = 6, dpi = 600) {
  ggsave(paste0(out_stem, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(out_stem, ".pdf"), plot_obj, width = width, height = height, device = grDevices::pdf)
  ggsave(paste0(out_stem, ".svg"), plot_obj, width = width, height = height)
}

# paths
metadata_in <- p("inst", "extdata", "metadata.tsv")
groups_dir  <- p("data")
plots_dir   <- p("plots")
ensure_dir(plots_dir)

if (!file_exists(metadata_in)) {
  stop("Missing input: ", metadata_in, "\nRun step 01 or place ProPortal metadata in inst/extdata/metadata.tsv")
}

# load metadata
pro_genomes <- readr::read_tsv(metadata_in, col_names = TRUE, show_col_types = FALSE)

# convert blank/whitespace strings to NA for character columns
pro_genomes <- pro_genomes %>%
  mutate(across(where(is.character), ~ {
    x <- stringr::str_squish(.)
    x[x == ""] <- NA_character_
    x
  }))

# cleanup column names
clean_colnames <- function(x) {
  x <- tolower(x)
  #x <- str_replace_all(x, "^\\* ", "mag_") # colnames don't have this info!
  x <- str_replace_all(x, "\\%", "pc")
  x <- str_replace_all(x, "\\.|\\/|-|\\*", "_")
  x <- str_replace_all(x, "\\([^\\)]+\\)", "")
  x <- str_replace_all(x, " ", "_")
  x <- str_replace_all(x, "_+", "_")
  x <- str_replace_all(x, "_$|^_", "")
  x
}
colnames(pro_genomes) <- clean_colnames(colnames(pro_genomes))

# load metadata attribute groups (supports 1- or 2-col files)
group_files <- list.files(groups_dir, pattern = "\\.txt$", full.names = TRUE)

read_group_file <- function(x) {
  df <- tryCatch(
    {
      readr::read_tsv(
        x,
        col_names = c("attribute", "description"),
        comment = "#",
        show_col_types = FALSE
      )
    },
    error = function(e) {
      tmp <- readr::read_tsv(
        x,
        col_names = FALSE,
        comment = "#",
        show_col_types = FALSE
      )
      if (ncol(tmp) == 0) {
        tibble(attribute = character(), description = character())
      } else if (ncol(tmp) == 1) {
        tibble(attribute = tmp[[1]], description = NA_character_)
      } else {
        tibble(attribute = tmp[[1]], description = tmp[[2]])
      }
    }
  )
  df$group <- stringr::str_replace(basename(x), "_metadata.txt", "")
  df
}

metadata_attr_groups <- purrr::map_df(group_files, read_group_file) %>%
  mutate(attribute = clean_colnames(attribute)) %>%
  filter(!is.na(attribute), attribute != "") %>%
  distinct(attribute, group, .keep_all = TRUE)

# summarize non-NA counts for all columns
metadata_summary <- purrr::map_df(colnames(pro_genomes), function(x) {
  tibble(attribute = x, n = sum(!is.na(pro_genomes[[x]])))
}) %>%
  arrange(desc(n), attribute)

# save availability table
readr::write_tsv(metadata_summary, p(plots_dir, "metadata_summary_availability_all.tsv"))

# environment-only plot
envt_cols <- metadata_attr_groups %>%
  filter(group == "environment") %>%
  pull(attribute) %>%
  unique()

metadata_envt <- metadata_summary %>%
  filter(attribute %in% envt_cols) %>%
  mutate(attribute = forcats::fct_reorder(attribute, n))

# record any environment attributes that don't map to columns
envt_missing <- tibble(attribute = setdiff(envt_cols, metadata_summary$attribute))
if (nrow(envt_missing) > 0) {
  readr::write_tsv(envt_missing, p(plots_dir, "metadata_envt_attributes_missing.tsv"))
}

p_env <- ggplot(metadata_envt, aes(x = attribute, y = n)) +
  geom_bar(stat = "identity", fill = "#9ecae1") +
  coord_flip() +
  theme_bw() +
  labs(x = "Metadata attribute", y = "Number of genomes with attribute") +
  theme(axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))

save_all(p_env, p(plots_dir, "metadata_environment_availability"))

# merge availability with attribute group/description
metadata_summary2 <- left_join(metadata_summary, metadata_attr_groups, by = "attribute")

# plot all attributes by group; clean labels and filter noisy groups
metadata_forplot <- metadata_summary2 %>%
  mutate(attribute_group = paste0(group, ": ", attribute)) %>%
  mutate(attribute_group = forcats::fct_reorder(attribute_group, n)) %>%
  filter(!is.na(group)) %>%
  filter(!group %in% c("genome", "sequencing", "data_stats",
                       "project_contact", "project_info", "jgi")) %>%
  filter(attribute != "relevance") %>%
  filter(n > 20)

# save grouped availability for provenance
readr::write_tsv(
  metadata_forplot %>% select(attribute, group, n),
  p(plots_dir, "metadata_summary_availability_grouped.tsv")
)

# stabilize fill colors by mapping names -> colors
groups_present <- metadata_forplot %>%
  distinct(group) %>%
  arrange(group) %>%
  pull(group)

pal_fun <- colorRampPalette(brewer.pal(9, "Pastel1"))
pal     <- setNames(pal_fun(length(groups_present)), groups_present)

p_group <- ggplot(metadata_forplot, aes(x = attribute_group, y = n, fill = group)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_bw() +
  labs(x = "Metadata attribute", y = "No. of genomes with attribute info (n>20)") +
  scale_x_discrete(labels = function(x) sub("^[^:]+: ", "", x)) +
  scale_fill_manual(values = pal, drop = FALSE) +
  theme(axis.text   = element_text(size = 8),
        axis.title  = element_text(size = 10),
        legend.text = element_text(size = 8),
        legend.title= element_text(size = 10)) +
  guides(fill = guide_legend(title = "Metadata type"))

# Save all plots
save_all(p_group, p(plots_dir, "metadata_summary"))