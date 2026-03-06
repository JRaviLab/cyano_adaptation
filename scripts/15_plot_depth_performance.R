# 15_plot_depth_performance.R
# Purpose:
#   Plot performance of different depth models (RMSE).
#   Produces bar plots of depth models by root mean squared error (mean +/- SD),
#   label shuffled model RMSE, and a combined plot with "real" model performance
#   and the label shuffled mean (solid) and SD (dashed) lines to provide comparison
#   against a randomized model.
#
# Inputs (from 10_depth_supervised_learning.R):
#   Real labels (Non-permuted):
#     results/depth_regression/<model>_<feature>/test_metrics_by_resample_summary.tsv
#   Permuted, shuffled labels:
#     results/depth_regression_perm/<model>_<feature>/test_metrics_by_resample_summary.tsv
#
# Outputs:
#   plots/depth_rmse_barplot_real.(png, pdf, svg)
#   plots/depth_rmse_barplot_perm.(png, pdf, svg)
#   plots/depth_rmse_barplot_real_with_perm_reference.(png, pdf, svg)
#   + TSVs with the data used for each plot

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
dodge_width <- 0.7      # spacing between model bars inside each Feature_Space group
bar_width   <- 0.6      # how thick each bar is
cap_width   <- 0.20     # how wide the error bar caps are

# Shuffled model/permuted lines
perm_line_width_same_as_bar <- FALSE  # TRUE -> line width == bar_width; FALSE -> use perm_line_width
perm_line_width <- 0.5    # fraction of the category spacing; <= bar_width to keep lines inside bars
perm_lwd_mean   <- 0.35   # stroke thickness for perm mean (solid)
perm_lwd_sd     <- 0.25   # stroke thickness for perm ± SD (dashed)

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
model_map  <- c(rf = "Random forest", lr = "Elastic net (glmnet)")
model_fill <- c("Random forest" = "seagreen", "Elastic net (glmnet)" = "gray40")

format_rmse_df <- function(df) {
  df %>%
    mutate(
      Feature_Space = factor(Feature_Space, levels = feature_levels),
      Model = factor(Model, levels = c("Random forest", "Elastic net (glmnet)"))
    ) %>%
    arrange(Feature_Space, Model)
}

# Function for reading in resample summaries
read_depth_resample_summary <- function(root_dir, model, feature) {
  path <- file.path(root_dir, paste0(model, "_", feature), "test_metrics_by_resample_summary.tsv")
  if (!file.exists(path)) return(NULL)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) NULL)
  if (is.null(df) || !all(c(".metric", "mean", "sd", "n") %in% colnames(df))) return(NULL)
  df %>%
    dplyr::filter(.metric == "rmse") %>%
    dplyr::transmute(
      Model         = model_map[[model]],
      Feature_Space = to_FSpace(feature),
      Mean_RMSE     = as.numeric(mean),
      SD_RMSE       = as.numeric(sd),
      n             = as.integer(n),
      source_path   = path
    )
}

# Collect RMSE values with mean and SD (for original and label shuffled models)
root_real <- file.path(results_dir, "depth_regression")
root_perm <- file.path(results_dir, "depth_regression_perm")

rmse_real <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_depth_resample_summary(root_real, m, .x))) %>%
  format_rmse_df()
rmse_perm <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_depth_resample_summary(root_perm, m, .x))) %>%
  format_rmse_df()

# Write provenance of the data used in plotting
readr::write_tsv(rmse_real, file.path(plots_dir, "depth_rmse_real_for_plot.tsv"))
readr::write_tsv(rmse_perm, file.path(plots_dir, "depth_rmse_perm_for_plot.tsv"))

# (A) Original model RMSE bars (mean +/- SD)
if (nrow(rmse_real) > 0) {
  p_rmse_real <- ggplot(rmse_real, aes(x = Feature_Space, y = Mean_RMSE, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_RMSE - SD_RMSE, ymax = Mean_RMSE + SD_RMSE),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Root mean square error (meters)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real.png"), p_rmse_real, width = 4.2, height = 5.0, dpi = 600)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real.pdf"),  p_rmse_real, width = 4.2, height = 5.0)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real.svg"),  p_rmse_real, width = 4.2, height = 5.0)
} else {
  message("WARNING! No depth RMSE summaries found. Ensure models completed successfully.")
}

# (B) Label shuffled/permuted RMSE bars (mean +/- SD)
if (nrow(rmse_perm) > 0) {
  p_rmse_perm <- ggplot(rmse_perm, aes(x = Feature_Space, y = Mean_RMSE, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_RMSE - SD_RMSE, ymax = Mean_RMSE + SD_RMSE),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Root mean square error (meters)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  ggsave(file.path(plots_dir, "depth_rmse_barplot_perm.png"), p_rmse_perm, width = 4.2, height = 5.0, dpi = 600)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_perm.pdf"),  p_rmse_perm, width = 4.2, height = 5.0)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_perm.svg"),  p_rmse_perm, width = 4.2, height = 5.0)
} else {
  message("WARNING! No shuffled depth RMSE summaries found. Ensure models completed successfully.")
}

# (C) Combined: Original models + shuffled baselines over each bar
if (nrow(rmse_real) > 0 && nrow(rmse_perm) > 0) {
  # One row per bar
  perm_ref <- rmse_perm %>%
    dplyr::group_by(Model, Feature_Space) %>%
    dplyr::summarise(
      perm_mean = mean(Mean_RMSE, na.rm = TRUE),
      perm_sd   = mean(SD_RMSE,   na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    # Ensure levels are identical to avoid shenanigans
    dplyr::mutate(
      Feature_Space = factor(Feature_Space, levels = levels(rmse_real$Feature_Space)),
      Model         = factor(Model,         levels = levels(rmse_real$Model))
    ) %>%
    dplyr::arrange(Feature_Space, Model)
  
  # Plot the base model bars
  p_base <- ggplot(rmse_real, aes(x = Feature_Space, y = Mean_RMSE, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_RMSE - SD_RMSE, ymax = Mean_RMSE + SD_RMSE),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Root mean square error (meters)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  # To throw lines on top, first extract widths of bars from the built plot
  gb <- ggplot_build(p_base)
  bar_span <- tibble::as_tibble(gb$data[[1]]) %>%
    dplyr::transmute(xmin, xmax) %>%
    dplyr::mutate(rowid = dplyr::row_number())
  
  # rmse_real is the data ggplot used.
  key_real <- rmse_real %>%
    dplyr::mutate(rowid = dplyr::row_number()) %>%
    dplyr::select(Feature_Space, Model, rowid)
  
  # Since we know bar widths (xmin and xmax)
  bar_pos <- key_real %>%
    dplyr::left_join(bar_span, by = "rowid") %>%
    dplyr::select(Feature_Space, Model, xmin, xmax)
  
  # Join shuffled data to the bar widths so they line up nicely
  overlay_df <- perm_ref %>%
    dplyr::left_join(bar_pos, by = c("Feature_Space", "Model"))
  
  # Add some tasteful opacity
  line_colors <- c(
    "Random forest"        = grDevices::adjustcolor(model_fill[["Random forest"]],        alpha.f = 0.25),
    "Elastic net (glmnet)" = grDevices::adjustcolor(model_fill[["Elastic net (glmnet)"]], alpha.f = 0.25)
  )
  
  # Stroke thickness
  perm_lwd_mean <- 0.35
  perm_lwd_sd   <- 0.25
  
  # Final figure: base bars + shuffled segments per bar
  p_combo <- p_base +
    # Mean (solid)
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean, yend = perm_mean, color = Model),
      linewidth = perm_lwd_mean, lineend = "butt", inherit.aes = FALSE
    ) +
    # Plus SD (dashed line)
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean + perm_sd, yend = perm_mean + perm_sd, color = Model),
      linewidth = perm_lwd_sd, linetype = "dashed", lineend = "butt", inherit.aes = FALSE
    ) +
    # And minus SD (dashed)
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean - perm_sd, yend = perm_mean - perm_sd, color = Model),
      linewidth = perm_lwd_sd, linetype = "dashed", lineend = "butt", inherit.aes = FALSE
    ) +
    scale_color_manual(values = line_colors, guide = "none")
    )
  
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real_with_perm_reference.png"), p_combo, width = 4.8, height = 5.8, dpi = 600)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real_with_perm_reference.pdf"),  p_combo, width = 4.8, height = 5.8)
  ggsave(file.path(plots_dir, "depth_rmse_barplot_real_with_perm_reference.svg"),  p_combo, width = 4.8, height = 5.8)
} else {
  message("WARNING! Some RMSE summaries missing. Ensure models completed successfully.")
}

message("Depth RMSE plots saved under: ", plots_dir)
