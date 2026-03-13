# 14_plot_ecotype_performance.R
# Purpose:
#   Plot predictive performance of the ecotype models (MCC).
#   Produces bar plots of ecotype models by Matthews correlation coefficient (mean +/- SD),
#   label shuffled model MCC, and a combined plot with "real" model performance
#   and the label shuffled mean (solid) and SD (dashed) lines to provide comparison
#   against a randomized model.
#
# Inputs (from 09_ecotype_supervised_learning.R):
#   Real labels (Non-permuted):
#     results/ecotype/<model>_<feature>/test_metrics_by_resample.tsv
#   Permuted, shuffled labels:
#     results/ecotype_perm_per_repeat/<model>_<feature>/test_metrics_by_resample_all_repeats.tsv
#
# Outputs:
#   plots/ecotype_mcc_barplot_real.(png, pdf, svg)
#   plots/ecotype_mcc_barplot_perm.(png, pdf, svg)
#   plots/ecotype_mcc_barplot_real_with_perm_reference.(png, pdf, svg)
#   + the TSVs with the data used for each plot

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(here)
})

# ggplot config

# Bar geometry
dodge_width <- 0.7   # spacing between model bars inside each Feature_Space group
bar_width   <- 0.6   # how thick each bar is
cap_width   <- 0.20  # how wide the error bar caps are

# Shuffled model/permuted lines
perm_lwd_mean <- 0.35  # stroke thickness for perm mean
perm_lwd_sd   <- 0.25  # stroke thickness for perm +/- SD

# Set repo paths via here()
p <- function(...) here::here(...)

plots_dir   <- p("plots")
results_dir <- p("results")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# Labels and ordering in the plots
models   <- c("rf", "lr")
features <- c("full", "reduced", "pca")

# Capitalizing PCA
to_FSpace <- function(x) {
  x2 <- stringr::str_to_title(x)
  ifelse(x2 == "Pca", "PCA", x2)
}
feature_levels <- c("Full", "Reduced", "PCA")
model_map  <- c(rf = "Random forest", lr = "Logistic regression")
model_fill <- c("Random forest" = "seagreen", "Logistic regression" = "gray40")

format_mcc_df <- function(df) {
  df %>%
    mutate(
      Feature_Space = factor(Feature_Space, levels = feature_levels),
      Model         = factor(Model, levels = c("Random forest", "Logistic regression"))
    ) %>%
    arrange(Feature_Space, Model)
}

# Function for reading in resample summaries
read_ecotype_resample_summary <- function(root_dir, model, feature) {
  path <- p(root_dir, paste0(model, "_", feature), "test_metrics_by_resample_all_repeats.tsv")
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df) || !all(c(".metric", "mean", "sd", "n") %in% colnames(df))) return(NULL)
  df %>%
    dplyr::filter(.metric == "mcc") %>%
    dplyr::transmute(
      Model         = model_map[[model]],
      Feature_Space = to_FSpace(feature),
      Mean_MCC      = as.numeric(mean),
      SD_MCC        = as.numeric(sd),
      n             = as.integer(n),
      source_path   = path
    )
}

# Function for reading in per-resample MCC values
# Filter to .metric == "mcc" and take MCC from .estimate.
read_ecotype_resample_values <- function(root_dir, model, feature) {
  path <- p(root_dir, paste0(model, "_", feature), "test_metrics_by_resample.tsv")
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df)) return(NULL)
  if (!all(c(".metric", ".estimate", "resample_id") %in% names(df))) return(NULL)
  
  df %>%
    dplyr::filter(.metric == "mcc") %>%
    dplyr::transmute(
      Model         = model_map[[model]],
      Feature_Space = to_FSpace(feature),
      MCC           = as.numeric(.estimate),
      resample_id   = as.character(resample_id),
      source_path   = path
    )
}

# Function for reading in per-resample MCC values (real, single run)
# Filter to .metric == "mcc" and take MCC from .estimate.
read_ecotype_resample_values_real <- function(root_dir, model, feature) {
  empty <- tibble(Model=character(), Feature_Space=character(), MCC=numeric(),
                  resample_id=character(), source_path=character())
  path <- p(root_dir, paste0(model, "_", feature), "test_metrics_by_resample.tsv")
  if (!file.exists(path)) return(empty)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) empty)
  if (nrow(df) == 0 || !all(c(".metric", ".estimate", "resample_id") %in% names(df))) return(empty)
  
  df %>%
    dplyr::filter(.metric == "mcc") %>%
    dplyr::transmute(
      Model         = model_map[[model]],
      Feature_Space = to_FSpace(feature),
      MCC           = as.numeric(.estimate),
      resample_id   = as.character(resample_id),
      source_path   = path
    )
}

# Function for reading in per-resample MCC values (PERMUTED per-repeat, combined)
# Filter to .metric == "mcc" and take MCC from .estimate.
read_ecotype_resample_values_perm_perrepeat <- function(root_dir, model, feature) {
  empty <- tibble(Model=character(), Feature_Space=character(), MCC=numeric(),
                  resample_id=character(), source_path=character())
  path <- p(root_dir, paste0(model, "_", feature), "test_metrics_by_resample_all_repeats.tsv")
  if (!file.exists(path)) return(empty)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) empty)
  if (nrow(df) == 0 || !all(c(".metric", ".estimate", "resample_id") %in% names(df))) return(empty)
  
  # Filter to MCC first, then build res_id (now lengths match)
  df_mcc <- df %>% dplyr::filter(.metric == "mcc")
  
  if (nrow(df_mcc) == 0) return(empty)
  
  res_id <- if ("rep_id" %in% names(df_mcc)) {
    paste0(df_mcc$resample_id, "_rep", df_mcc$rep_id)
  } else {
    df_mcc$resample_id
  }
  
  dplyr::transmute(
    df_mcc,
    Model         = model_map[[model]],
    Feature_Space = to_FSpace(feature),
    MCC           = as.numeric(.estimate),
    resample_id   = as.character(res_id),
    source_path   = path
  )
}

# Collect MCC values with mean and SD (for original and label shuffled models)
root_real <- p(results_dir, "ecotype")
root_perm <- p(results_dir, "ecotype_perm_per_repeat")

if (!dir.exists(root_real)) stop("Missing real model dir: ", root_real)
if (!dir.exists(root_perm)) stop("Missing repeated shuffled model dir: ", root_perm)

# Collect per-resample MCC values (for original and label shuffled models)
mcc_real <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_ecotype_resample_values_real(root_real, m, .x))) %>%
  format_mcc_df()

mcc_perm <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_ecotype_resample_values_perm_perrepeat(root_perm, m, .x))) %>%
  format_mcc_df()

mcc_real <- mcc_real %>% dplyr::mutate(MCC = pmin(pmax(MCC, -1), 1))
mcc_perm <- mcc_perm %>% dplyr::mutate(MCC = pmin(pmax(MCC, -1), 1))

# Write provenance of the data used in plotting
readr::write_tsv(mcc_real, p(plots_dir, "ecotype_mcc_real_for_plot.tsv"))
readr::write_tsv(mcc_perm, p(plots_dir, "ecotype_mcc_perm_for_plot.tsv"))

# Vanilla model MCC boxes (per-resample distribution)
if (nrow(mcc_real) > 0) {
  ylim_real <- range(mcc_real$MCC, na.rm = TRUE)
  pad_real  <- max(0.01, diff(ylim_real) * 0.04)
  
  p_mcc_real <- ggplot(
    mcc_real,
    aes(x = Feature_Space, y = MCC, fill = Model)   # <- group removed
  ) +
    geom_boxplot(
      position = position_dodge2(width = dodge_width, preserve = "single"),
      width = bar_width,
      color = "black",
      alpha = 1.0,
      outlier.shape = 21, outlier.size = 0.9, outlier.stroke = 0.2,
      outlier.fill = "white",
      na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Matthews correlation coefficient") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom") +
    coord_cartesian(
      ylim = c(max(-1, ylim_real[1] - 0.0), min(1, ylim_real[2] + pad_real)),
      expand = FALSE
    )
  
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real.png"), p_mcc_real, width = 4.2, height = 5.0, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real.pdf"),  p_mcc_real, width = 4.2, height = 5.0)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real.svg"),  p_mcc_real, width = 4.2, height = 5.0)
} else {
  message("WARNING! No per-resample ecotype MCC (real) found. Ensure per-resample outputs exist.")
}

# Label shuffled/permuted MCC boxes (per-resample distribution)
if (nrow(mcc_perm) > 0) {
  ylim_perm <- range(mcc_perm$MCC, na.rm = TRUE)
  pad_perm  <- max(0.01, diff(ylim_perm) * 0.04)
  
  p_mcc_perm <- ggplot(
    mcc_perm,
    aes(x = Feature_Space, y = MCC, fill = Model)   # <- group removed
  ) +
    geom_boxplot(
      position = position_dodge2(width = dodge_width, preserve = "single"),
      width = bar_width,
      color = "black",
      alpha = 0.28,
      outlier.shape = 21, outlier.size = 0.9, outlier.stroke = 0.2,
      outlier.fill = "white",
      na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Matthews correlation coefficient") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom") +
    coord_cartesian(
      ylim = c(max(-1, ylim_perm[1] - 0.0), min(1, ylim_perm[2] + pad_perm)),
      expand = FALSE
    )
  
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_perm.png"), p_mcc_perm, width = 4.2, height = 5.0, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_perm.pdf"),  p_mcc_perm, width = 4.2, height = 5.0)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_perm.svg"),  p_mcc_perm, width = 4.2, height = 5.0)
} else {
  message("WARNING! No per-resample ecotype MCC (permuted) found. Ensure per-resample outputs exist.")
}


# Real models with shuffled baselines (side-by-side boxplots within each Feature_Space)
if (nrow(mcc_real) > 0 && nrow(mcc_perm) > 0) {
  # One row per resample; add Dataset and create nested x groups (Feature_Space × Dataset)
  combo <- dplyr::bind_rows(
    mcc_real %>% dplyr::mutate(Dataset = "Real"),
    mcc_perm %>% dplyr::mutate(Dataset = "Shuffled")
  ) %>%
    dplyr::mutate(
      Dataset       = factor(Dataset, levels = c("Real", "Shuffled")),
      Feature_Space = factor(Feature_Space, levels = feature_levels),
      Model         = factor(Model, levels = c("Random forest", "Logistic regression")),
      xgrp          = interaction(Feature_Space, Dataset, lex.order = TRUE, drop = TRUE)
    ) %>%
    dplyr::arrange(Feature_Space, Dataset, Model)
  
  # Build two-line tick labels: e.g., "Full\nReal", "Full\nShuffled", ...
  x_labels <- setNames(
    object = as.character(
      unlist(lapply(feature_levels, function(f) paste0(f, "\n", c("Real", "Shuffled"))))
    ),
    nm = levels(combo$xgrp)
  )
  
  p_combo <- ggplot(
    combo,
    aes(x = xgrp, y = MCC)
  ) +
    geom_boxplot(
      aes(fill = Model, alpha = Dataset),   # fill by Model; alpha by Dataset
      color = "black",                      # black outlines for ALL
      position = position_dodge2(width = dodge_width, preserve = "single"),
      width = bar_width,
      outlier.shape = 21, outlier.size = 0.9, outlier.stroke = 0.2,
      outlier.fill = "white",
      na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    scale_alpha_manual(values = c("Real" = 1.0, "Shuffled" = 0.28), guide = "none") +
    scale_x_discrete(labels = x_labels) +
    labs(
      x = "Feature space",
      y = "Matthews correlation coefficient",
      fill = "Model"
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  readr::write_tsv(combo, p(plots_dir, "ecotype_mcc_boxplot_real_vs_perm_data.tsv"))
  
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real_vs_perm.png"), p_combo, width = 4.8, height = 5.8, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real_vs_perm.pdf"),  p_combo, width = 4.8, height = 5.8)
  ggsave(p(plots_dir, "ecotype_mcc_boxplot_real_vs_perm.svg"),  p_combo, width = 4.8, height = 5.8)
} else {
  message("WARNING! Missing one of (real, permuted) per-resample MCCs. Combined plot skipped.")
}

message("Ecotype MCC plots saved under: ", plots_dir)
