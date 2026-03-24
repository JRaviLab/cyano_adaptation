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

# Labels
var_labels <- c(
  proportal_clade = "Clade",
  ecotype         = "Ecotype",
  depth_m         = "Depth (m)",
  BUSCO           = "BUSCO (%)",
  bioproject      = "NCBI BioProject"
)

# Color palettes
ecotype_colors <- c("HL" = "skyblue1", "LL" = "blue4")

clade_colors <- c(
  "HLI"          = "#D55E00",
  "HLII"         = "#E69F00",
  "HLVI"         = "#CC79A7",
  "LLI"          = "#0072B2",
  "LLII/III"     = "#009E73",
  "LLIV"         = "#004488",
  "Not Assigned" = "#4D4D4D"
)

# Depth colors
depth_col_fun <- circlize::colorRamp2(
  c(0, 100, 200),
  viridisLite::viridis(3, direction = -1)
)

# BUSCO completeness colors
busco_col_fun <- circlize::colorRamp2(
  c(0, 50, 100),
  viridisLite::plasma(3, direction = -1)
)

# NCBI BioProject colors
bioproject_palette <- c(
  "#E69F00",
  "#56B4E9",
  "#009E73",
  "#F0E442",
  "#0072B2",
  "#D55E00",
  "#CC79A7",
  "#000000",
  "#999999",
  "#882255",
  "#F5CF80",
  "#AAD9F4",
  "#80CEB9",
  "#F7F0A0",
  "#80B9D9",
  "#EAAF80",
  "#E6BCD3",
  "#808080",
  "#CCCCCC",
  "#C491AA"
)

# Prepare the metadata
md_base <- metadata %>%
  mutate(
    accession = str_extract(accession, "GCA_\\d+(\\.\\d+)?"),
    ecotype   = str_extract(as.character(`Proportal Ecotype`), "(HL|LL)"),
    depth_m   = suppressWarnings(as.numeric(depth_m)),
    BUSCO     = suppressWarnings(as.numeric(BUSCO_completeness)),
    proportal_clade = case_when(
      `Proportal Clade` %in% c("unassigned", NA) ~ "Not Assigned",
      TRUE ~ as.character(`Proportal Clade`)
    ),
    
    # Exciting and fun BioProject accession ID handling
    bioproject_raw = as.character(`NCBI Bioproject Accession`),
    bioproject = case_when(
      is.na(bioproject_raw) ~ "Not Available",
      TRUE ~ bioproject_raw
    ),
    bioproject_num = suppressWarnings(
      as.numeric(str_extract(bioproject, "\\d+"))
    )
  ) %>%
  filter(!is.na(accession)) %>%
  distinct(accession, .keep_all = TRUE) %>%
  mutate(
    ecotype = factor(ecotype, levels = c("HL", "LL")),
    proportal_clade = factor(
      proportal_clade,
      levels = c("HLI","HLII","HLVI","LLI","LLII/III","LLIV","Not Assigned")
    )
  )

# Factoring and freezing stuff in place so colors don't jump around wildly
bioproject_levels <- md_base %>%
  distinct(bioproject, bioproject_num) %>%
  arrange(
    is.na(bioproject_num),  # puts "Not Available" last
    bioproject_num
  ) %>%
  pull(bioproject)

md_base <- md_base %>%
  mutate(
    bioproject = factor(bioproject, levels = bioproject_levels)
  )

# Now we stick the colors to the frozen factors
stopifnot(length(bioproject_levels) <= length(bioproject_palette))

bioproject_colors <- setNames(
  bioproject_palette[seq_along(bioproject_levels)],
  bioproject_levels
)


plot_fastani_pair <- function(
    ani_matrix,
    md,
    order_var,
    annot_var,
    out_dir
) {
  
  # Order the metadata: primary = order_var, secondary = annot_var
  md_use <- md %>%
    filter(accession %in% rownames(ani_matrix)) %>%
    arrange(.data[[order_var]], .data[[annot_var]])
  
  stopifnot(nrow(md_use) > 0)
  
  ani_sorted <- ani_matrix[
    md_use$accession,
    md_use$accession,
    drop = FALSE
  ]
  
  # Column annotation
  col_df <- md_use %>% select(all_of(annot_var))
  
  col_colors <- list()
  if (annot_var == "ecotype")         col_colors[[annot_var]] <- ecotype_colors
  if (annot_var == "proportal_clade") col_colors[[annot_var]] <- clade_colors
  if (annot_var == "depth_m")         col_colors[[annot_var]] <- depth_col_fun
  if (annot_var == "BUSCO")           col_colors[[annot_var]] <- busco_col_fun
  if (annot_var == "bioproject")      col_colors[[annot_var]] <- bioproject_colors
  
  
  col_anno <- HeatmapAnnotation(
    df = col_df,
    col = col_colors,
    which = "column",
    annotation_name_side = "right",
    annotation_label = var_labels[[annot_var]]
  )
  
  # Row annotation
  row_df <- md_use %>% select(all_of(order_var))
  
  row_colors <- list()
  if (order_var == "ecotype")         row_colors[[order_var]] <- ecotype_colors
  if (order_var == "proportal_clade") row_colors[[order_var]] <- clade_colors
  if (order_var == "depth_m")         row_colors[[order_var]] <- depth_col_fun
  if (order_var == "BUSCO")           row_colors[[order_var]] <- busco_col_fun
  if (order_var == "bioproject")      row_colors[[order_var]] <- bioproject_colors
  
  row_anno <- rowAnnotation(
    df = row_df,
    col = row_colors,
    annotation_name_side = "top",
    annotation_label = var_labels[[order_var]]
  )
  
  # Ask ComplexHeatmap nicely to work
  hm <- Heatmap(
    ani_sorted,
    name = "ANI",
    col = circlize::colorRamp2(c(74, 85, 100), c("white","gray50","gray15")),
    show_row_names = FALSE,
    show_column_names = FALSE,
    top_annotation = col_anno,
    left_annotation = row_anno,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    use_raster = TRUE
  )
  
  prefix <- paste0(
    "fastani_order_", order_var,
    "_annot_", annot_var
  )
  
  # Save figures
  pdf_file <- p(out_dir, paste0(prefix, ".pdf"))
  png_file <- p(out_dir, paste0(prefix, ".png"))
  
  grDevices::pdf(pdf_file, width = 10, height = 9)
  draw(hm)
  dev.off()
  
  grDevices::png(png_file, width = 4500, height = 4000, res = 600)
  draw(hm)
  dev.off()
  
  message("Saved: ", pdf_file)
  message("Saved: ", png_file)
}

# Iterate through stuff and save plots
vars <- c("proportal_clade", "ecotype", "depth_m", "BUSCO", "bioproject")

for (order_var in vars) {
  for (annot_var in vars) {
    if (order_var == annot_var) next
    
    plot_fastani_pair(
      ani_matrix = ani_matrix,
      md = md_base,
      order_var = order_var,
      annot_var = annot_var,
      out_dir = plots_dir
    )
  }
}
