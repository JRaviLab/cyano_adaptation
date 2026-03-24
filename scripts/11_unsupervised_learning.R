# 11_unsupervised_learning.R
# Purpose:
# Unsupervised UMAP visualizations of the pangenome feature spaces.
# Generates UMAPs for the full dataset (all genomes with metadata + pangenome features),
# the training-only subset, and the testing-only subset. Also builds overlays showing
# ecotype model misclassifications and multipanel figures for the paper.
#
# Each UMAP is saved with multiple annotations:
#   color by ecotype (HL vs. LL)
#   color by depth (NA values shown in gray)
#   color by BUSCO completeness
# Also produces UMAPs showing ecotype model misclassifications using each
#   final ecotype model’s test predictions (if present):
#     color = TRUE ecotype, shape = PREDICTED ecotype
#
# Outputs under: plots/unsupervised/umap/
#   umap_seeds.tsv
#   umap_coords_{full|train|test}.tsv
#   umap_coords_{full|train|test}_reduced.tsv
#   umap_coords_{full|train|test}_pca.tsv
#   umap_<scope>_{ecotype|depth|busco}.(png, pdf, svg)
#   umap_<scope>_{ecotype|depth|busco}_{reduced|pca}.(png, pdf, svg)
#   umap_test_truecolor_predshape_<model>_<feature>.(png, pdf, svg)
#   misclass_counts_<model>_<feature>.tsv
#   umap_test_truecolor_predshape_multipanel.(png, pdf, svg)
#   umap_test_truecolor_predshape_multipanel_full_vs_pca.(png, pdf, svg)
#   umap_test_depth_true_vs_pred.(png, pdf, svg)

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
  library(cowplot)
  library(workflows)
  library(recipes)
})

# Set repo paths via here()
p <- function(...) here::here(...)

dir_exists <- function(path) { out <- dir.exists(path); out[is.na(out)] <- FALSE; out }
file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir <- function(path) { if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }
standardize_ecotype <- function(x) { x <- as.character(x); stringr::str_extract(x, "(HL|LL)") }

# Write png/pdf/svg with the same name
save_all <- function(plot_obj, out_stem, width = 7, height = 5.5, dpi = 600) {
  ggsave(paste0(out_stem, ".png"), plot_obj, width = width, height = height, dpi = dpi)
  ggsave(paste0(out_stem, ".pdf"), plot_obj, width = width, height = height, device = grDevices::pdf)
  ggsave(paste0(out_stem, ".svg"), plot_obj, width = width, height = height)
}

# Paths
processed_dir <- p("data", "processed")
plots_dir     <- p("plots", "unsupervised", "umap")
ensure_dir(plots_dir)

meta_in       <- p(processed_dir, "metadata_with_busco.tsv")
pang_full_in  <- p(processed_dir, "pangenome_transposed.tsv")
pang_red_in   <- p(processed_dir, "reduced_pangenome_matrix.tsv")
train_ids_in  <- p(processed_dir, "train_ids.txt")
test_ids_in   <- p(processed_dir, "test_ids.txt")

if (!file_exists(meta_in))       stop("Missing input: ", meta_in)
if (!file_exists(pang_full_in))  stop("Missing input: ", pang_full_in)
if (!file_exists(pang_red_in))   stop("Missing input: ", pang_red_in)
if (!file_exists(train_ids_in))  stop("Missing input: ", train_ids_in)
if (!file_exists(test_ids_in))   stop("Missing input: ", test_ids_in)

# Parameters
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
metadata    <- read_tsv(meta_in, show_col_types = FALSE)
pang_full   <- read_tsv(pang_full_in, show_col_types = FALSE)
pang_red    <- read_tsv(pang_red_in,  show_col_types = FALSE)

train_ids <- read_lines(train_ids_in) |> str_trim()
train_ids <- train_ids[nzchar(train_ids)]
test_ids  <- read_lines(test_ids_in)  |> str_trim()
test_ids  <- test_ids[nzchar(test_ids)]

# Required columns
if (!("accession" %in% colnames(metadata)))  stop("metadata_with_busco.tsv must include column: accession")
if (!("accession" %in% colnames(pang_full))) stop("pangenome_transposed.tsv must include column: accession")
if (!("accession" %in% colnames(pang_red)))  stop("reduced_pangenome_matrix.tsv must include column: accession")

if (!("Proportal Ecotype" %in% colnames(metadata)))  stop("metadata_with_busco.tsv must include column: Proportal Ecotype")
if (!("depth_m" %in% colnames(metadata)))            stop("metadata_with_busco.tsv must include column: depth_m")
if (!("BUSCO_completeness" %in% colnames(metadata))) stop("metadata_with_busco.tsv must include column: BUSCO_completeness")

# Identify gene columns
full_gene_cols <- setdiff(colnames(pang_full), c("accession", "panta_id"))
red_gene_cols  <- setdiff(colnames(pang_red),  c("accession"))
if (length(full_gene_cols) == 0) stop("No gene columns detected in pangenome_transposed.tsv.")
if (length(red_gene_cols)  == 0) stop("No gene columns detected in reduced_pangenome_matrix.tsv.")

# Normalize ecotype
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

# Normalize ProPortal clade (e.g., ecotype subtypes like HLII)
metadata <- metadata %>%
  mutate(
    proportal_clade = case_when(
      `Proportal Clade` %in% c("unassigned", NA) ~ "Not Assigned",
      TRUE                                       ~ as.character(`Proportal Clade`)
    )
  )

# Clade palette 
proportal_clade_cols <- c(
  "HLI"          = "#D55E00",
  "HLII"         = "#E69F00",
  "HLVI"         = "#CC79A7",
  "LLI"          = "#0072B2",
  "LLII/III"     = "#009E73",
  "LLIV"         = "#004488",
  "Not Assigned" = "#4D4D4D"
)

table(metadata$proportal_clade, useNA = "ifany")

# UMAP helper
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
  
  as_tibble(um, .name_repair = "minimal") %>%
    setNames(c("UMAP1", "UMAP2")) %>%
    bind_cols(
      df_merged %>%
        select(accession, ecotype, proportal_clade, depth_m, BUSCO_completeness)
    ) %>%
    mutate(
      scope       = scope_label,
      depth_value = suppressWarnings(as.numeric(depth_m)),
      busco_value = suppressWarnings(as.numeric(BUSCO_completeness))
    )
}

save_umap_plots <- function(umap_df, scope_label, out_dir) {
  ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")
  
  p_eco <- ggplot(umap_df, aes(UMAP1, UMAP2, color = ecotype)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_manual(values = ecotype_cols, drop = FALSE) +
    labs(color = "Recorded ecotype", title = paste0("Data: ", scope_label)) +
    theme_minimal()
  save_all(p_eco, p(out_dir, paste0("umap_", scope_label, "_ecotype")))
  
  p_dep <- ggplot(umap_df, aes(UMAP1, UMAP2, color = depth_value)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_viridis_c(direction = -1, na.value = "gray70") +
    labs(color = "Depth of isolation\n(meters)", title = paste0("Data:", scope_label)) +
    theme_minimal()
  save_all(p_dep, p(out_dir, paste0("umap_", scope_label, "_depth")))
  
  p_bus <- ggplot(umap_df, aes(UMAP1, UMAP2, color = busco_value)) +
    geom_point(alpha = 0.75, size = 1.8) +
    scale_color_viridis_c(option = "plasma", direction = -1, na.value = "gray70") +
    labs(color = "BUSCO completeness\n(%)", title = paste0("Data: ", scope_label)) +
    theme_minimal()
  save_all(p_bus, p(out_dir, paste0("umap_", scope_label, "_busco")))
  
  # ProPortal clade overlay (only if present)
  if ("proportal_clade" %in% colnames(umap_df)) {
    p_clade <- ggplot(umap_df, aes(UMAP1, UMAP2, color = proportal_clade)) +
      geom_point(alpha = 0.75, size = 1.8) +
      scale_color_manual(values = proportal_clade_cols, drop = FALSE) +
      labs(color = "Ecotype clade", title = paste0("Data: ", scope_label)) +
      theme_minimal()
    
    save_all(
      p_clade,
      p(out_dir, paste0("umap_", scope_label, "_proportal_clade"))
    )
  }
}

# Full feature space UMAPs
merged_full  <- inner_join(metadata, pang_full, by = "accession")
if (nrow(merged_full) == 0) stop("After joining metadata + full pangenome, 0 rows remain. Check your accessions!")
merged_train <- merged_full %>% filter(accession %in% train_ids)
merged_test  <- merged_full %>% filter(accession %in% test_ids)
if (nrow(merged_train) == 0) stop("Training subset is empty after filtering by train_ids.txt.")
if (nrow(merged_test)  == 0) stop("Testing subset is empty after filtering by test_ids.txt.")

umap_full_df  <- make_umap_df(merged_full,  full_gene_cols, seed, "full")
umap_train_df <- make_umap_df(merged_train, full_gene_cols, seed, "train")
umap_test_df  <- make_umap_df(merged_test,  full_gene_cols, seed, "test")

write_tsv(umap_full_df,  p(plots_dir, "umap_coords_full.tsv"))
write_tsv(umap_train_df, p(plots_dir, "umap_coords_train.tsv"))
write_tsv(umap_test_df,  p(plots_dir, "umap_coords_test.tsv"))

save_umap_plots(umap_full_df,  "full",  plots_dir)
save_umap_plots(umap_train_df, "train", plots_dir)
save_umap_plots(umap_test_df,  "test",  plots_dir)

# Reduced feature space UMAPs
merged_full_reduced  <- inner_join(metadata, pang_red, by = "accession")
merged_train_reduced <- merged_full_reduced %>% filter(accession %in% train_ids)
merged_test_reduced  <- merged_full_reduced  %>% filter(accession %in% test_ids)

if (nrow(merged_full_reduced)  == 0) stop("Reduced join produced 0 rows for FULL.")
if (nrow(merged_train_reduced) == 0) stop("Reduced join produced 0 rows for TRAIN.")
if (nrow(merged_test_reduced)  == 0) stop("Reduced join produced 0 rows for TEST.")

umap_full_reduced_df  <- make_umap_df(merged_full_reduced,  red_gene_cols, seed, "full_reduced")
umap_train_reduced_df <- make_umap_df(merged_train_reduced, red_gene_cols, seed, "train_reduced")
umap_test_reduced_df  <- make_umap_df(merged_test_reduced,  red_gene_cols, seed, "test_reduced")

write_tsv(umap_full_reduced_df,  p(plots_dir, "umap_coords_full_reduced.tsv"))
write_tsv(umap_train_reduced_df, p(plots_dir, "umap_coords_train_reduced.tsv"))
write_tsv(umap_test_reduced_df,  p(plots_dir, "umap_coords_test_reduced.tsv"))

save_umap_plots(umap_full_reduced_df,  "full_reduced",  plots_dir)
save_umap_plots(umap_train_reduced_df, "train_reduced", plots_dir)
save_umap_plots(umap_test_reduced_df,  "test_reduced",  plots_dir)

# PCA feature space; PCs for UMAPs fetched from the saved model fits
load_pca_bundle <- function(pca_model_tag) {
  pca_model_dir <- p("results", "ecotype", pca_model_tag)
  
  final_fit_path <- p(pca_model_dir, "final_fit.rds")
  if (!file_exists(final_fit_path)) {
    rep_dirs <- list.files(pca_model_dir, pattern = "^rep_\\d{2}$", full.names = TRUE)
    cand <- file.path(rep_dirs, "final_fit.rds")
    cand <- cand[file_exists(cand)]
    if (length(cand) > 0) final_fit_path <- cand[[1]]
  }
  if (!file_exists(final_fit_path)) {
    stop("Missing PCA workflow: ", pca_model_dir, "/final_fit.rds")
  }
  
  final_fit_wf <- readr::read_rds(final_fit_path)
  
  feat_file <- p(pca_model_dir, "feature_columns_used.txt")
  if (!file_exists(feat_file)) {
    rep_feat <- file.path(dirname(final_fit_path), "feature_columns_used.txt")
    if (file_exists(rep_feat)) feat_file <- rep_feat
  }
  if (!file_exists(feat_file)) stop("Missing feature_columns_used.txt near PCA model: ", feat_file)
  
  gene_cols_used <- readLines(feat_file)
  gene_cols_used <- gene_cols_used[nzchar(gene_cols_used)]
  
  rec_trained <- workflows::extract_recipe(final_fit_wf, estimated = TRUE)
  if (is.null(rec_trained)) stop("Could not extract trained recipe with PCA from: ", final_fit_path)
  
  list(tag = pca_model_tag, rec = rec_trained, gene_cols_used = gene_cols_used)
}

bake_pca_scores_with <- function(rec_trained, df_merged, gene_cols_used) {
  miss <- setdiff(gene_cols_used, colnames(df_merged))
  if (length(miss) > 0) stop(
    "Predictors missing for PCA extraction: ",
    paste(head(miss, 12), collapse = ", "),
    if (length(miss) > 12) " ..."
  )
  
  new_dat <- df_merged %>% select(accession, ecotype, all_of(gene_cols_used))
  pcs <- recipes::bake(rec_trained, new_data = new_dat)
  pc_cols <- grep("^PC\\d+$|^PC0*\\d+$", colnames(pcs), value = TRUE)
  if (length(pc_cols) < 2) stop("No PC columns found. Did the PCA models finish?")
  
  list(scores = as.matrix(pcs[, pc_cols, drop = FALSE]),
       meta   = df_merged %>% select(accession, ecotype, depth_m, BUSCO_completeness))
}

make_umap_df_pcs_with <- function(rec_trained, df_merged, gene_cols_used, seed, scope_label) {
  baked <- bake_pca_scores_with(rec_trained, df_merged, gene_cols_used)
  set.seed(seed)
  um <- uwot::umap(
    baked$scores,
    n_neighbors = umap_n_neighbors,
    metric      = umap_metric,
    n_threads   = n_threads,
    verbose     = TRUE
  )
  as_tibble(um, .name_repair = "minimal") %>%
    setNames(c("UMAP1", "UMAP2")) %>%
    bind_cols(baked$meta) %>%
    mutate(
      scope       = scope_label,
      depth_value = suppressWarnings(as.numeric(depth_m)),
      busco_value = suppressWarnings(as.numeric(BUSCO_completeness))
    )
}

# Need both PCA sets (LR and RF)
pca_bundles <- list(
  lr = load_pca_bundle("lr_pca"),
  rf = load_pca_bundle("rf_pca")
)

# Compute and save PCA-UMAPs for each model
umap_pca_full  <- list()
umap_pca_train <- list()
umap_pca_test  <- list()

for (mdl in c("lr", "rf")) {
  bun <- pca_bundles[[mdl]]
  scope_tag <- paste0("pca_", mdl)
  
  umap_pca_full[[mdl]]  <- make_umap_df_pcs_with(bun$rec, merged_full_reduced,  bun$gene_cols_used, seed, paste0("full_",  scope_tag))
  umap_pca_train[[mdl]] <- make_umap_df_pcs_with(bun$rec, merged_train_reduced, bun$gene_cols_used, seed, paste0("train_", scope_tag))
  umap_pca_test[[mdl]]  <- make_umap_df_pcs_with(bun$rec, merged_test_reduced,  bun$gene_cols_used, seed, paste0("test_",  scope_tag))
  
  write_tsv(umap_pca_full[[mdl]],  p(plots_dir, paste0("umap_coords_full_",  scope_tag, ".tsv")))
  write_tsv(umap_pca_train[[mdl]], p(plots_dir, paste0("umap_coords_train_", scope_tag, ".tsv")))
  write_tsv(umap_pca_test[[mdl]],  p(plots_dir, paste0("umap_coords_test_",  scope_tag, ".tsv")))
  
  save_umap_plots(umap_pca_full[[mdl]],  paste0("full_",  scope_tag), plots_dir)
  save_umap_plots(umap_pca_train[[mdl]], paste0("train_", scope_tag), plots_dir)
  save_umap_plots(umap_pca_test[[mdl]],  paste0("test_",  scope_tag), plots_dir)
}

# Convenience for later plots (and schemes)
umap_test_pca_lr_df <- umap_pca_test$lr
umap_test_pca_rf_df <- umap_pca_test$rf

# Misclassification UMAPs using ecotype model outputs
ecotype_models_root <- p("results", "ecotype")
if (dir_exists(ecotype_models_root)) {
  model_dirs <- list.dirs(ecotype_models_root, full.names = TRUE, recursive = FALSE)
  model_dirs <- model_dirs[dir_exists(model_dirs)]
  
  make_predshape_plot_on <- function(tag, coords_df) {
    pred_path <- p("results", "ecotype", tag, "test_predictions.tsv")
    if (!file_exists(pred_path)) return(NULL)
    preds <- read_tsv(pred_path, show_col_types = FALSE)
    req_cols <- c("accession", "ecotype", ".pred_class")
    if (!all(req_cols %in% colnames(preds))) return(NULL)
    
    join_df <- coords_df %>%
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
    if (nrow(join_df) == 0) return(NULL)
    
    ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")
    pred_shapes  <- c("HL" = 16, "LL" = 17)
    
    ggplot(join_df, aes(UMAP1, UMAP2)) +
      geom_point(aes(color = ecotype_true, shape = ecotype_pred),
                 size = 2.0, alpha = 0.85) +
      scale_color_manual(values = ecotype_cols, drop = FALSE, name = "True ecotype") +
      scale_shape_manual(values = pred_shapes, drop = FALSE, name = "Predicted") +
      labs(title = paste0("Data:", tag, "\nColor = ground truth, shape = ML predicted: ", tag)) +
      theme_minimal()
  }
  
  # Choose correct UMAP coordinates per model tag
  for (md in model_dirs) {
    tag <- basename(md)
    feature <- sub("^[^_]+_", "", tag)        # "full", "reduced", or "pca"
    model_prefix <- sub("_.*$", "", tag)      # "lr" or "rf"
    
    coords_df <- switch(
      feature,
      "full"    = umap_test_df,
      "reduced" = umap_test_reduced_df,
      "pca"     = if (model_prefix == "lr") umap_test_pca_lr_df else umap_test_pca_rf_df,
      umap_test_df
    )
    
    p_predshape <- make_predshape_plot_on(tag, coords_df)
    if (is.null(p_predshape)) next
    
    save_all(p_predshape, p(plots_dir, paste0("umap_test_truecolor_predshape_", tag)))
  }
} else {
  message("Note: results/ecotype not found. Skipping misclassification overlays.")
}

message("Unsupervised UMAP complete.")
message("Wrote plots + coordinates to: ", plots_dir)


# Multipanel manuscript figure 3: A (lr_full), B (lr_pca), C (rf_pca)
make_predshape_plot <- function(tag, coords_df) {
  pred_path <- p("results", "ecotype", tag, "test_predictions.tsv")
  if (!file_exists(pred_path)) stop("Missing predictions for tag = ", tag, " at ", pred_path)
  preds <- read_tsv(pred_path, show_col_types = FALSE)
  req_cols <- c("accession", "ecotype", ".pred_class")
  if (!all(req_cols %in% colnames(preds))) stop("Predictions for tag = ", tag, " must include: ", paste(req_cols, collapse = ", "))
  
  join_df <- coords_df %>%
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
  if (nrow(join_df) == 0) stop("No matching accessions between UMAP test set and predictions for tag = ", tag)
  
  ecotype_cols <- c("HL" = "skyblue1", "LL" = "blue4")
  pred_shapes  <- c("HL" = 16, "LL" = 17)
  
  ggplot(join_df, aes(UMAP1, UMAP2)) +
    geom_point(aes(color = ecotype_true, shape = ecotype_pred),
               size = 2.0, alpha = 0.85) +
    scale_color_manual(values = ecotype_cols, drop = FALSE, name = "True ecotype") +
    scale_shape_manual(values = pred_shapes, drop = FALSE, name = "Predicted") +
    labs(title = NULL) + 
    theme_minimal() +
    theme(plot.title = element_blank()) 
}

plot_A <- make_predshape_plot("lr_full", umap_test_df)
plot_B <- make_predshape_plot("lr_pca",  umap_test_pca_lr_df)
plot_C <- make_predshape_plot("rf_pca",  umap_test_pca_rf_df)

plot_A <- cowplot::ggdraw(plot_A) + cowplot::draw_plot_label("A", x = 0.01, y = 0.99, hjust = 0, vjust = 1, size = 14)
plot_B <- cowplot::ggdraw(plot_B) + cowplot::draw_plot_label("B", x = 0.01, y = 0.99, hjust = 0, vjust = 1, size = 14)
plot_C <- cowplot::ggdraw(plot_C) + cowplot::draw_plot_label("C", x = 0.01, y = 0.99, hjust = 0, vjust = 1, size = 14)

top_row    <- plot_A
bottom_row <- cowplot::plot_grid(plot_B, plot_C, ncol = 2, rel_widths = c(1, 1))
multi_plt  <- cowplot::plot_grid(top_row, bottom_row, ncol = 1, rel_heights = c(1, 1))

save_all(multi_plt, p(plots_dir, "umap_test_truecolor_predshape_multipanel"), width = 9, height = 10, dpi = 600)

# Variant filename clarifying full vs. PCA
save_all(multi_plt, p(plots_dir, "umap_test_truecolor_predshape_multipanel_full_vs_pca"), width = 9, height = 10, dpi = 600)

# Depth regression two-panel UMAPs for manuscript figure 4

# Helper to select the correct test UMAP coordinates for a given (model, feature) pair
get_coords_for_depth <- function(model, feature) {
  stopifnot(model %in% c("lr","rf"))
  stopifnot(feature %in% c("full","reduced","pca"))
  if (feature == "full") {
    return(umap_test_df)
  } else if (feature == "reduced") {
    if (!exists("umap_test_reduced_df")) stop("Missing umap_test_reduced_df. Ensure reduced UMAP block ran.")
    return(umap_test_reduced_df)
  } else { # feature == "pca"
    if (model == "lr") {
      if (!exists("umap_test_pca_lr_df")) stop("Missing umap_test_pca_lr_df. Ensure PCA(LR) UMAP block ran.")
      return(umap_test_pca_lr_df)
    } else {
      if (!exists("umap_test_pca_rf_df")) stop("Missing umap_test_pca_rf_df. Ensure PCA(RF) UMAP block ran.")
      return(umap_test_pca_rf_df)
    }
  }
}

# Build and save the two-panel figure for a given model+feature
make_depth_pair_plot <- function(model = c("lr","rf"), feature = c("full","reduced","pca")) {
  model   <- match.arg(model)
  feature <- match.arg(feature)
  
  pred_path <- p("results", "depth_regression", paste0(model, "_", feature), "test_predictions.tsv")
  if (!file_exists(pred_path)) {
    stop("Missing predicted depth file: ", pred_path)
  }
  
  preds_depth <- readr::read_tsv(pred_path, show_col_types = FALSE)
  req_cols <- c("accession", "depth_m", "predicted_depth")
  if (!all(req_cols %in% colnames(preds_depth))) {
    stop("Depth predictions must include columns: ", paste(req_cols, collapse = ", "))
  }
  
  coords_df <- get_coords_for_depth(model, feature)
  
  depth_join <- coords_df %>%
    select(accession, UMAP1, UMAP2, depth_value) %>%
    inner_join(
      preds_depth %>%
        transmute(accession,
                  depth_recorded = suppressWarnings(as.numeric(depth_m)),
                  depth_pred     = suppressWarnings(as.numeric(predicted_depth))),
      by = "accession"
    )
  
  if (nrow(depth_join) == 0) {
    stop("No overlapping accessions between UMAP test coords and depth predictions at: ", pred_path)
  }
  
  # Shared plot limits
  lim_min <- suppressWarnings(min(depth_join$depth_recorded, depth_join$depth_pred, na.rm = TRUE))
  lim_max <- suppressWarnings(max(depth_join$depth_recorded, depth_join$depth_pred, na.rm = TRUE))
  if (!is.finite(lim_min) || !is.finite(lim_max)) {
    stop("Non-finite depth limits for: ", model, "_", feature)
  }
  
  # Panel A: true depth
  pA_core <- ggplot(depth_join, aes(UMAP1, UMAP2, color = depth_recorded)) +
    geom_point(alpha = 0.85, size = 1.8) +
    scale_color_viridis_c(direction = -1, na.value = "gray70",
                          limits = c(lim_min, lim_max)) +
    labs(
      title = NULL,
      color = "Recorded sampling\ndepth (m)"
    ) +
    guides(color = guide_colorbar(reverse = TRUE)) +
    theme_minimal()
  
  # Panel B: predicted depth
  pB_core <- ggplot(depth_join, aes(UMAP1, UMAP2, color = depth_pred)) +
    geom_point(alpha = 0.85, size = 1.8) +
    scale_color_viridis_c(direction = -1, na.value = "gray70",
                          limits = c(lim_min, lim_max)) +
    labs(
      title = NULL,
      color = "Predicted sampling\ndepth (m)"
    ) +
    guides(color = guide_colorbar(reverse = TRUE)) +
    theme_minimal()
  
  # Add panel tags and combine side-by-side
  pA <- cowplot::ggdraw(pA_core) + cowplot::draw_plot_label("A", x = 0.01, y = 0.99,
                                                            hjust = 0, vjust = 1, size = 14)
  pB <- cowplot::ggdraw(pB_core) + cowplot::draw_plot_label("B", x = 0.01, y = 0.99,
                                                            hjust = 0, vjust = 1, size = 14)
  depth_pair <- cowplot::plot_grid(pA, pB, ncol = 2, rel_widths = c(1, 1))
  
  out_stem <- p(plots_dir, paste0("umap_test_depth_true_vs_pred_", model, "_", feature))
  save_all(depth_pair, out_stem, width = 10, height = 5.5, dpi = 600)
  
  invisible(TRUE)
}

# Run for all combinations
for (mdl in c("lr","rf")) {
  for (feat in c("full","reduced","pca")) {
    make_depth_pair_plot(mdl, feat)
  }
}