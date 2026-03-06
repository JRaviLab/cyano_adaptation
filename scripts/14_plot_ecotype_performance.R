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
#     results/ecotype/<model>_<feature>/test_metrics_by_resample_summary.tsv
#   Permuted, shuffled labels:
#     results/ecotype_perm/<model>_<feature>/test_metrics_by_resample_summary.tsv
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
  path <- p(root_dir, paste0(model, "_", feature), "test_metrics_by_resample_summary.tsv")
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

# Collect MCC values with mean and SD (for original and label shuffled models)
root_real <- p(results_dir, "ecotype")
root_perm <- p(results_dir, "ecotype_perm")

mcc_real <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_ecotype_resample_summary(root_real, m, .x))) %>%
  format_mcc_df()
mcc_perm <- purrr::map_dfr(models, function(m) purrr::map_dfr(features, ~ read_ecotype_resample_summary(root_perm, m, .x))) %>%
  format_mcc_df()

# Write provenance of the data used in plotting
readr::write_tsv(mcc_real, p(plots_dir, "ecotype_mcc_real_for_plot.tsv"))
readr::write_tsv(mcc_perm, p(plots_dir, "ecotype_mcc_perm_for_plot.tsv"))

# Vanilla model MCC bars (mean +/- SD)
if (nrow(mcc_real) > 0) {
  p_mcc_real <- ggplot(mcc_real, aes(x = Feature_Space, y = Mean_MCC, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_MCC - SD_MCC, ymax = Mean_MCC + SD_MCC),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Matthews correlation coefficient") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real.png"), p_mcc_real, width = 4.2, height = 5.0, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real.pdf"),  p_mcc_real, width = 4.2, height = 5.0)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real.svg"),  p_mcc_real, width = 4.2, height = 5.0)
} else {
  message("WARNING! No ecotype MCC summaries found. Ensure models completed successfully.")
}

# Label shuffled/permuted MCC bars (mean +/- SD)
if (nrow(mcc_perm) > 0) {
  p_mcc_perm <- ggplot(mcc_perm, aes(x = Feature_Space, y = Mean_MCC, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_MCC - SD_MCC, ymax = Mean_MCC + SD_MCC),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Matthews correlation coefficient") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  ggsave(p(plots_dir, "ecotype_mcc_barplot_perm.png"), p_mcc_perm, width = 4.2, height = 5.0, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_perm.pdf"),  p_mcc_perm, width = 4.2, height = 5.0)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_perm.svg"),  p_mcc_perm, width = 4.2, height = 5.0)
} else {
  message("WARNING! No shuffled ecotype MCC summaries found. Ensure models completed successfully.")
}

# Real models with shuffled baselines
if (nrow(mcc_real) > 0 && nrow(mcc_perm) > 0) {
  # One row per bar
  perm_ref <- mcc_perm %>%
    dplyr::group_by(Model, Feature_Space) %>%
    dplyr::summarise(
      perm_mean = mean(Mean_MCC, na.rm = TRUE),
      perm_sd   = mean(SD_MCC,   na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    # Ensure levels are identical to avoid shenanigans
    dplyr::mutate(
      Feature_Space = factor(Feature_Space, levels = levels(mcc_real$Feature_Space)),
      Model         = factor(Model,         levels = levels(mcc_real$Model))
    ) %>%
    dplyr::arrange(Feature_Space, Model)
  
  # Plot the base model bars
  p_base <- ggplot(mcc_real, aes(x = Feature_Space, y = Mean_MCC, fill = Model)) +
    geom_col(position = position_dodge(width = dodge_width), width = bar_width, na.rm = TRUE) +
    geom_errorbar(
      aes(ymin = Mean_MCC - SD_MCC, ymax = Mean_MCC + SD_MCC),
      position = position_dodge(width = dodge_width),
      width = cap_width, na.rm = TRUE
    ) +
    scale_fill_manual(values = model_fill) +
    labs(x = "Feature space", y = "Matthews correlation coefficient") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
  
  # To throw lines on top, first extract widths of bars from the built plot
  gb <- ggplot_build(p_base)
  bar_span <- tibble::as_tibble(gb$data[[1]]) %>%
    dplyr::transmute(xmin, xmax) %>%
    dplyr::mutate(rowid = dplyr::row_number())
  
  key_real <- mcc_real %>%
    dplyr::mutate(rowid = dplyr::row_number()) %>%
    dplyr::select(Feature_Space, Model, rowid)
  
  bar_pos <- key_real %>%
    dplyr::left_join(bar_span, by = "rowid") %>%
    dplyr::select(Feature_Space, Model, xmin, xmax)
  
  overlay_df <- perm_ref %>%
    dplyr::left_join(bar_pos, by = c("Feature_Space", "Model"))
  
  # Add some tasteful opacity
  line_colors <- c(
    "Random forest"        = grDevices::adjustcolor(model_fill[["Random forest"]],        alpha.f = 0.25),
    "Logistic regression"  = grDevices::adjustcolor(model_fill[["Logistic regression"]], alpha.f = 0.25)
  )
  
  # Final figure: base bars + shuffled segments per bar
  p_combo <- p_base +
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean, yend = perm_mean, color = Model),
      linewidth = perm_lwd_mean, lineend = "butt", inherit.aes = FALSE
    ) +
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean + perm_sd, yend = perm_mean + perm_sd, color = Model),
      linewidth = perm_lwd_sd, linetype = "dashed", lineend = "butt", inherit.aes = FALSE
    ) +
    geom_segment(
      data = overlay_df,
      aes(x = xmin, xend = xmax, y = perm_mean - perm_sd, yend = perm_mean - perm_sd, color = Model),
      linewidth = perm_lwd_sd, linetype = "dashed", lineend = "butt", inherit.aes = FALSE
    ) +
    scale_color_manual(values = line_colors, guide = "none") +
    labs(
      caption = "Solid: permuted mean MCC; Dashed: permuted mean ± SD (one per bar; exactly the bar width)"
    )
  
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real_with_perm_reference.png"), p_combo, width = 4.8, height = 5.8, dpi = 600)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real_with_perm_reference.pdf"),  p_combo, width = 4.8, height = 5.8)
  ggsave(p(plots_dir, "ecotype_mcc_barplot_real_with_perm_reference.svg"),  p_combo, width = 4.8, height = 5.8)
} else {
  message("WARNING! Some MCC summaries missing. Ensure models completed successfully.")
}

message("Ecotype MCC plots saved under: ", plots_dir)