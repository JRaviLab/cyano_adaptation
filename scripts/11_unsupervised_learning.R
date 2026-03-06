# 11_unsupervised_learning.R
# Purpose:
# Unsupervised UMAP visualizations of the full pangenome feature space.
# This script will generates UMAPs for the full dataset (all genomes with
# metadata + pangenome features), the training-only subset (as defined by
# data/processed/train_ids.txt), and the testing-only subset (as defined by
# data/processed/test_ids.txt). This helps us see patterns in the genome feature
# space.
#
# Each UMAP is saved with multiple annotations:
#   color by ecotype (HL vs. LL)
#   color by depth (NA values shown in gray)
#   color by BUSCO completeness
# Also produces UMAPs showing ecotype model misclassifications using each
#   final ecotype model’s test predictions (if present):
#     color = TRUE ecotype, shape = PREDICTED ecotype
#
# Outputs:
#   plots/unsupervised/umap/
#     umap_seeds.tsv
#     umap_coords_full.tsv
#     umap_coords_train.tsv
#     umap_coords_test.tsv
#     umap_<scope>_ecotype.(png, pdf, svg)
#     umap_<scope>_depth.(png, pdf, svg)
#     umap_<scope>_busco.(png, pdf, svg)
#     For each ecotype model with test predictions:
#     umap_test_truecolor_predshape_<model>_<feature>.(png, pdf, svg)
#     misclass_counts_<model>_<feature>.tsv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(uwot)
  library(viridisLite)
  library(tidyr)
  library(purrr)
  library(here)
})

# Set repo paths via here()
p <- function(...) here::here(...)

dir_exists <- function(path) {
  out <- dir.exists(path); out[is.na(out)] <- FALSE; out
}
file_exists <- function(path) {
  out <- file.exists(path); out[is.na(out)] <- FALSE; out
}
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}
standardize_ecotype <- function(x) {
  x <- as.character(x)
  stringr::str_extract(x, "(HL|LL)")
}

# Wee helper to write png/pdf/svg with the same name
save_all <- function(plot_obj, out_stem, width = 7, height = 5.5, dpi = 600) {
  ggsave(paste0(out_stem, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(out_stem, ".pdf"), plot_obj, width = width, height = height, device = grDevices::pdf)
  ggsave(paste0(out_stem, ".svg"), plot_obj, width = width, height = height)
}

# Paths
processed_dir <- p("data", "processed")
plots_dir     <- p("plots", "unsupervised", "umap")
ensure_dir(plots_dir)

meta_in      <- p(processed_dir, "metadata_with_busco.tsv")
pang_in      <- p(processed_dir, "pangenome_transposed.tsv")
train_ids_in <- p(processed_dir, "train_ids.txt")
test_ids_in  <- p(processed_dir, "test_ids.txt")

if (!file_exists(meta_in))      stop("Missing input: ", meta_in)
if (!file_exists(pang_in))      stop("Missing input: ", pang_in)
if (!file_exists(train_ids_in)) stop("Missing input: ", train_ids_in)
if (!file_exists(test_ids_in))  stop("Missing input: ", test_ids_in)

# Parameters
## Adjust for your specific system's CPU counts
n_threads        <- 4
umap_n_neighbors <- 30
umap_metric      <- "euclidean"
seed             <- 1989L

# Save seed for reproducibility
write_tsv(
  tibble(scope = c("full", "train", "test"), seed = c(seed, seed, seed)),
  p(plots_dir, "umap_seeds.tsv")
)

# Load inputs
metadata <- read_tsv(meta_in, show_col_types = FALSE)
pang_t   <- read_tsv(pang_in, show_col_types = FALSE)

train_ids <- read_lines(train_ids_in) |> str_trim()
train_ids <- train_ids[nzchar(train_ids)]

test_ids <- read_lines(test_ids_in) |> str_trim()
test_ids <- test_ids[nzchar(test_ids)]

# Double check that the accession column is there since we're joining by it
if (!("accession" %in% colnames(metadata))) stop("metadata_with_busco.tsv must include column: accession")
if (!("accession" %in% colnames(pang_t)))   stop("pangenome_transposed.tsv must include column: accession")

# Require columns we control upstream
if (!("Proportal Ecotype" %in% colnames(metadata)))  stop("metadata_with_busco.tsv must include column: Proportal Ecotype")
if (!("depth_m" %in% colnames(metadata)))            stop("metadata_with_busco.tsv must include column: depth_m")
if (!("BUSCO_completeness" %in% colnames(metadata))) stop("metadata_with_busco.tsv must include column: BUSCO_completeness")

# Identify gene columns in pangenome matrix
gene_cols <- setdiff(colnames(pang_t), "accession")
if (length(gene_cols) == 0) stop("No gene columns detected in pangenome_transposed.tsv.")

# Normalize ecotype from required ProPortal label
metadata <- metadata %>%
  mutate(
    ecotype_raw = as.character(`Proportal Ecotype`),
    ecotype     = standardize_ecotype(ecotype_raw)
  )

bad_eco <- metadata %>% filter(is.na(ecotype) | !(ecotype %in% c("HL","LL")))
if (nrow(bad_eco) > 0) {
  write_tsv(bad_eco %>% select(accession, ecotype_raw), p(processed_dir, "bad_ecotype_rows_unsupervised.tsv"))
  stop("Some rows could not be mapped to HL/LL ecotype. Wrote: data/processed/bad_ecotype_rows_unsupervised.tsv")
}

make_umap_df <- function(df_merged, gene_cols, seed, scope_label) {
  gene_mat <- df_merged %>%
    select(all_of(gene_cols)) %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(.)))) %>%
    mutate(across(everything(), ~ ifelse(is.na(.), 0, .))) %>%
    as.matrix()

  set.seed(seed)
  um <- uwot::umap(
    gene_mat,
    n_neighbors = umap_n_neighbors,
    metric      = umap_metric,
    n_threads   = n_threads,
    verbose     = TRUE
  )

  umap_df <- as_tibble(um, .name_repair = "minimal") %>%
    setNames(c("UMAP1", "UMAP2")) %>%
    bind_cols(df_merged %>% select(accession, ecotype, depth_m, BUSCO_completeness)) %>%
    mutate(
      scope       = scope_label,
      depth_value = suppressWarnings(as.numeric(depth_m)),
      busco_value = suppressWarnings(as.numeric(BUSCO_completeness))
    )

  umap_df
}

save_umap_plots <- function(umap_df, scope_label, out_dir) {
  ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")

  p_eco <- ggplot(umap_df, aes(UMAP1, UMAP2, color = ecotype)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_manual(values = ecotype_cols, drop = FALSE) +
    labs(color = "Recorded ecotype", title = paste0("UMAP (", scope_label, ")")) +
    theme_minimal()
  save_all(p_eco, p(out_dir, paste0("umap_", scope_label, "_ecotype")))

  p_dep <- ggplot(umap_df, aes(UMAP1, UMAP2, color = depth_value)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_viridis_c(direction = -1, na.value = "gray70") +
    labs(color = "Depth of isolation\n(meters)", title = paste0("UMAP (", scope_label, ")")) +
    theme_minimal()
  save_all(p_dep, p(out_dir, paste0("umap_", scope_label, "_depth")))

  p_bus <- ggplot(umap_df, aes(UMAP1, UMAP2, color = busco_value)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_viridis_c(option = "plasma", direction = -1, na.value = "gray70") +
    labs(color = "BUSCO completeness\n(%)", title = paste0("UMAP (", scope_label, ")")) +
    theme_minimal()
  save_all(p_bus, p(out_dir, paste0("umap_", scope_label, "_busco")))
}

merged_full <- inner_join(metadata, pang_t, by = "accession")
if (nrow(merged_full) == 0) stop("After joining metadata + pangenome, 0 rows remain. Check accession consistency.")

merged_train <- merged_full %>% filter(accession %in% train_ids)
merged_test  <- merged_full %>% filter(accession %in% test_ids)

if (nrow(merged_train) == 0) stop("Training subset is empty after filtering by train_ids.txt. Check IDs.")
if (nrow(merged_test) == 0)  stop("Testing subset is empty after filtering by test_ids.txt. Check IDs.")

umap_full_df  <- make_umap_df(merged_full,  gene_cols, seed, "full")
write_tsv(umap_full_df,  p(plots_dir, "umap_coords_full.tsv"))

umap_train_df <- make_umap_df(merged_train, gene_cols, seed, "train")
write_tsv(umap_train_df, p(plots_dir, "umap_coords_train.tsv"))

umap_test_df  <- make_umap_df(merged_test,  gene_cols, seed, "test")
write_tsv(umap_test_df,  p(plots_dir, "umap_coords_test.tsv"))

save_umap_plots(umap_full_df,  "full",  plots_dir)
save_umap_plots(umap_train_df, "train", plots_dir)
save_umap_plots(umap_test_df,  "test",  plots_dir)

# Misclassification UMAPs using ecotype model predictions
# color = TRUE ecotype; shape = PREDICTED ecotype
ecotype_models_root <- p("results", "ecotype")
if (dir_exists(ecotype_models_root)) {
  # Find all <model>_<feature> dirs that contain test_predictions.tsv
  model_dirs <- list.dirs(ecotype_models_root, full.names = TRUE, recursive = FALSE)
  model_dirs <- model_dirs[dir_exists(model_dirs)]

  for (md in model_dirs) {
    pred_path <- p(md, "test_predictions.tsv")
    if (!file_exists(pred_path)) next

    tag <- basename(md)
    preds <- read_tsv(pred_path, show_col_types = FALSE)
    req_cols <- c("accession", "ecotype", ".pred_class")
    if (!all(req_cols %in% colnames(preds))) next

    join_df <- umap_test_df %>%
      select(accession, UMAP1, UMAP2, ecotype_true = ecotype) %>%
      inner_join(
        preds %>% transmute(accession, ecotype_pred = .pred_class, ecotype = ecotype),
        by = "accession"
      ) %>%
      mutate(
        ecotype_true = factor(ecotype_true, levels = c("HL","LL")),
        ecotype_pred = factor(standardize_ecotype(ecotype_pred), levels = c("HL","LL")),
        misclassified = ecotype_true != ecotype_pred
      )

    if (nrow(join_df) == 0) next

    mis_counts <- join_df %>%
      count(ecotype_true, ecotype_pred, misclassified, name = "n") %>%
      arrange(desc(n))
    write_tsv(mis_counts, p(plots_dir, paste0("misclass_counts_", tag, ".tsv")))

    ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")
    pred_shapes  <- c("HL" = 16, "LL" = 17)  # filled circle, filled triangle

    p_predshape <- ggplot(join_df, aes(UMAP1, UMAP2)) +
      geom_point(aes(color = ecotype_true, shape = ecotype_pred),
                 size = 2.0, alpha = 0.85) +
      scale_color_manual(values = ecotype_cols, drop = FALSE, name = "True ecotype") +
      scale_shape_manual(values = pred_shapes, drop = FALSE, name = "Predicted") +
      labs(title = paste0("UMAP (test) — true color, predicted shape: ", tag)) +
      theme_minimal()

    save_all(p_predshape, p(plots_dir, paste0("umap_test_truecolor_predshape_", tag)))
  }
} else {
  message("Note: results/ecotype not found. Skipping misclassification overlays.")
}

message("Unsupervised UMAP complete.")
message("Wrote plots + coordinates to: ", plots_dir)