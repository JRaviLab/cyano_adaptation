# 13_plot_fastani_heatmap.R
# Purpose:
# Plot a FastANI heatmap with metadata annotations (ecotype + depth).
# This script ONLY reads existing outputs and saves figures (no FastANI run here).
#
# Inputs:
#   data/fastani/fastani_pairs.tsv                 (from 12_run_fastani.R)
#   data/processed/metadata_with_busco.tsv         (from 06_pangenome_data_prep.R)
#
# Output:
#   plots/fastani_with_metadata.pdf
#   plots/fastani_with_metadata.png
#
# Notes:
#   - Builds a symmetrical ANI matrix from the FastANI pairs output from script 12.
#   - Self-ANI manually set to 100, and missing pairs set to 0.
#   - Orders rows/cols by ecotype, then by depth.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(tibble)
  library(ComplexHeatmap)
  library(circlize)
  library(viridisLite)
  library(here)
})

# Set repo paths via here()
p <- function(...) here::here(...)

dir_exists <- function(path) { out <- dir.exists(path); out[is.na(out)] <- FALSE; out }
file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir <- function(path) { if (!dir_exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }
`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x)==0) y else x

# Paths
data_dir    <- p("data", "processed")
fastani_tsv <- p("data", "fastani", "fastani_pairs.tsv")
plots_dir   <- p("plots")
ensure_dir(plots_dir)

if (!file_exists(fastani_tsv)) stop("FastANI pairs not found: ", fastani_tsv, " (Run 12_run_fastani.R first.)")

metadata_in <- p(data_dir, "metadata_with_busco.tsv")
if (!file_exists(metadata_in)) stop("Metadata with BUSCO not found: ", metadata_in, " (Run 06_pangenome_data_prep.R first.)")

# Load data
metadata <- readr::read_tsv(metadata_in, show_col_types = FALSE)
if (!("accession" %in% colnames(metadata))) stop("metadata_with_busco.tsv is missing 'accession' column.")

ani_pairs <- readr::read_tsv(fastani_tsv, col_names = FALSE, show_col_types = FALSE) %>%
  setNames(c("query_path", "ref_path", "ani", "fragments", "total_fragments")) %>%
  mutate(
    query_id = str_extract(query_path, "GCA_\\d+(\\.\\d+)?"),
    ref_id   = str_extract(ref_path,   "GCA_\\d+(\\.\\d+)?")
  ) %>%
  filter(!is.na(query_id), !is.na(ref_id))

if (nrow(ani_pairs) == 0) stop("FastANI table has 0 valid rows after parsing GCA_* IDs.")

# Build symmetrical ANI matrix
ani_bidir <- bind_rows(
  ani_pairs %>% transmute(q = query_id, r = ref_id, ani = as.numeric(ani)),
  ani_pairs %>% transmute(q = ref_id,   r = query_id, ani = as.numeric(ani))
) %>%
  group_by(q, r) %>%
  summarize(ani = max(ani, na.rm = TRUE), .groups = "drop")

ani_matrix <- ani_bidir %>%
  pivot_wider(names_from = r, values_from = ani) %>%
  column_to_rownames("q") %>%
  as.matrix()

# Fill diagonal and missing
common_ids <- sort(intersect(rownames(ani_matrix), colnames(ani_matrix)))
ani_matrix <- ani_matrix[common_ids, common_ids, drop = FALSE]
diag(ani_matrix) <- 100
ani_matrix[is.na(ani_matrix)] <- 0

# Align to metadata and sort by ecotype, then depth
md <- metadata %>%
  mutate(
    accession     = str_extract(accession, "GCA_\\d+(\\.\\d+)?"),
    depth_numeric = suppressWarnings(as.numeric(depth_numeric)) %||% NA_real_,
    ecotype       = stringr::str_extract(as.character(ecotype), "(HL|LL)")
  ) %>%
  filter(!is.na(accession)) %>%
  distinct(accession, .keep_all = TRUE)

md <- md %>% filter(accession %in% rownames(ani_matrix))
if (nrow(md) == 0) stop("No metadata accessions matched the ANI matrix rownames.")

ani_matrix <- ani_matrix[md$accession, md$accession, drop = FALSE]

md_sorted <- md %>% arrange(ecotype, depth_numeric)
sorted_ids <- intersect(md_sorted$accession, rownames(ani_matrix))

ani_sorted <- ani_matrix[sorted_ids, sorted_ids, drop = FALSE]

# The usual colors per annotations
ecotype_colors <- c("HL" = "skyblue1", "LL" = "blue4")

depth_vals <- md_sorted$depth_numeric
depth_vals <- depth_vals[is.finite(depth_vals)]
if (length(depth_vals) < 2) {
  depth_breaks <- c(0, 1)
} else {
  depth_breaks <- seq(min(depth_vals), max(depth_vals), length.out = 5)
}
depth_colors <- viridisLite::viridis(5, direction = -1)

md_sorted <- md_sorted %>% filter(accession %in% colnames(ani_sorted)) %>%
  arrange(match(accession, colnames(ani_sorted)))

col_anno <- HeatmapAnnotation(
  Ecotype = md_sorted$ecotype,
  col = list(Ecotype = ecotype_colors),
  which = "column",
  annotation_name_side = "left"
)

row_md <- md_sorted %>% arrange(match(accession, rownames(ani_sorted)))
row_anno <- rowAnnotation(
  Depth = row_md$depth_numeric,
  col = list(Depth = circlize::colorRamp2(depth_breaks, depth_colors)),
  annotation_name_side = "top"
)

hm_col <- circlize::colorRamp2(c(74, 85, 100), c("white", "gray50", "gray15"))

# Ask ComplexHeatmap nicely to work
hm <- Heatmap(
  ani_sorted,
  name = "ANI",
  col = hm_col,
  show_row_names = FALSE, show_column_names = FALSE,
  top_annotation = col_anno,
  left_annotation = row_anno,
  cluster_rows = FALSE, cluster_columns = FALSE,
  use_raster = TRUE
)

# Save figures
pdf_file <- p(plots_dir, "fastani_with_metadata.pdf")
png_file <- p(plots_dir, "fastani_with_metadata.png")

grDevices::pdf(pdf_file, width = 10, height = 9, onefile = TRUE)
draw(hm)
dev.off()

grDevices::png(png_file, width = 4500, height = 4000, res = 600)
draw(hm)
dev.off()

message("Saved: ", pdf_file)
message("Saved: ", png_file)