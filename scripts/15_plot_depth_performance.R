# 15_plot_depth_performance.R
# Purpose:
#   Plot performance of different depth models (RMSE).
#   Produces boxplots of depth models by root mean squared error (per-resample),
#   label shuffled model RMSE (per-repeat combined), and a combined plot showing
#   Real vs Shuffled distributions side-by-side for each feature space.
#
# Inputs (from 10_depth_supervised_learning.R):
#   Real labels (Non-permuted):
#     results/depth_regression/<model>_<feature>/test_metrics_by_resample.tsv
#   Permuted, shuffled labels (per-repeat combined):
#     results/depth_regression_perm_per_repeat/<model>_<feature>/test_metrics_by_resample_all_repeats.tsv
#
# Outputs:
#   plots/depth_rmse_boxplot_real.(png, pdf, svg)
#   plots/depth_rmse_boxplot_perm.(png, pdf, svg)
#   plots/depth_rmse_boxplot_real_vs_perm.(png, pdf, svg)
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
dodge_width <- 0.7
bar_width   <- 0.6
cap_width   <- 0.20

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

format_rmse_df <- function(df) {
  df %>%
    mutate(
      Feature_Space = factor(Feature_Space, levels = feature_levels),
      Model         = factor(Model, levels = c("Random forest", "Logistic regression"))
    ) %>%
    arrange(Feature_Space, Model)
}

# Function for reading in per-resample RMSE values (REAL, single run)
# Filter to .metric == "rmse" and take RMSE from .estimate.
read_depth_resample_values_real <- function(root_dir, model, feature) {
  empty <- tibble(Model=character(), Feature_Space=character(), RMSE=numeric(),
                  resample_id=character(), source_path=character())
  path <- file.path(root_dir, paste0(model, "_", feature), "test_metrics_by_resample.tsv")
  if (!file.exists(path)) return(empty)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) empty)
  if (nrow(df) == 0 || !all(c(".metric", ".estimate", "resample_id") %in% names(df))) return(empty)
  
  df %>%
    dplyr::filter(.metric == "rmse") %>%
    dplyr::transmute(
      Model         = model_map[[model]],
      Feature_Space = to_FSpace(feature),
      RMSE          = as.numeric(.estimate),
      resample_id   = as.character(resample_id),
      source_path   = path
    )
}

# Function for reading in per-resample RMSE values (PERMUTED per-repeat, combined)
# Filter to .metric == "rmse" and take RMSE from .estimate.
read_depth_resample_values_perm_perrepeat <- function(root_dir, model, feature) {
  empty <- tibble(Model=character(), Feature_Space=character(), RMSE=numeric(),
                  resample_id=character(), source_path=character())
  path <- file.path(root_dir, paste0(model, "_", feature), "test_metrics_by_resample_all_repeats.tsv")
  if (!file.exists(path)) return(empty)
  df <- tryCatch(readr::read_tsv(path, show_col_types = FALSE), error = function(e) empty)
  if (nrow(df) == 0 || !all(c(".metric", ".estimate", "resample_id") %in% names(df))) return(empty)
  
  df_rmse <- df %>% dplyr::filter(.metric == "rmse")
  if (nrow(df_rmse) == 0) return(empty)
  
  res_id <- if ("rep_id" %in% names(df_rmse)) {
    paste0(df_rmse$resample_id, "_rep", df_rmse$rep_id)
  } else {
    df_rmse$resample_id
  }
  
  dplyr::transmute(
    df_rmse,
    Model         = model_map[[model]],
    Feature_Space = to_FSpace(feature),
    RMSE          = as.numeric(.estimate),
    resample_id   = as.character(res_id),
    source_path   = path
  )
}

# Roots (strict)
root_real <- file.path(results_dir, "depth_regression")
root_perm <- file.path(results_dir, "depth_regression_perm_per_repeat")

if (!dir.exists(root_real)) stop("Missing real depth dir: ", root_real)
if (!dir.exists(root_perm)) stop("Missing shuffled (per-repeat) depth dir: ", root_perm)

# Build per-resample tables
rmse_real <- purrr::map_dfr(models, function(m)
  purrr::map_dfr(features, ~ read_depth_resample_values_real(root_real, m, .x))
) %>%
  format_rmse_df()

rmse_perm <- purrr::map_dfr(models, function(m)
  purrr::map_dfr(features, ~ read_depth_resample_values_perm_perrepeat(root_perm, m, .x))
) %>%
  format_rmse_df()

if (nrow(rmse_real) == 0) stop("No REAL per-resample RMSE rows found under: ", root_real)
if (nrow(rmse_perm) == 0) stop("No SHUFFLED per-resample RMSE rows found under: ", root_perm,
                               "\nExpected files like: ", file.path(root_perm, "lr_full", "test_metrics_by_resample_all_repeats.tsv"))

# Write provenance of the data used in plotting
readr::write_tsv(rmse_real, file.path(plots_dir, "depth_rmse_real_for_plot.tsv"))
readr::write_tsv(rmse_perm, file.path(plots_dir, "depth_rmse_perm_for_plot.tsv"))

# (A) Real models: RMSE boxplots (per-resample distribution)
ylim_real <- range(rmse_real$RMSE, na.rm = TRUE)
pad_real  <- max(0.01, diff(ylim_real) * 0.04)

p_rmse_real <- ggplot(
  rmse_real,
  aes(x = Feature_Space, y = RMSE, fill = Model)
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
  labs(x = "Feature space", y = "Root mean square error (meters)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom") +
  coord_cartesian(
    ylim = c(max(0, ylim_real[1]), ylim_real[2] + pad_real),
    expand = FALSE
  )

ggsave(file.path(plots_dir, "depth_rmse_boxplot_real.png"), p_rmse_real, width = 4.2, height = 5.0, dpi = 600)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_real.pdf"),  p_rmse_real, width = 4.2, height = 5.0)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_real.svg"),  p_rmse_real, width = 4.2, height = 5.0)

# (B) Shuffled (per-repeat): RMSE boxplots (per-resample distribution)
ylim_perm <- range(rmse_perm$RMSE, na.rm = TRUE)
pad_perm  <- max(0.01, diff(ylim_perm) * 0.04)

p_rmse_perm <- ggplot(
  rmse_perm,
  aes(x = Feature_Space, y = RMSE, fill = Model)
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
  labs(x = "Feature space", y = "Root mean square error (meters)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom") +
  coord_cartesian(
    ylim = c(max(0, ylim_perm[1]), ylim_perm[2] + pad_perm),
    expand = FALSE
  )

ggsave(file.path(plots_dir, "depth_rmse_boxplot_perm.png"), p_rmse_perm, width = 4.2, height = 5.0, dpi = 600)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_perm.pdf"),  p_rmse_perm, width = 4.2, height = 5.0)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_perm.svg"),  p_rmse_perm, width = 4.2, height = 5.0)

# (C) Combined: Real vs Shuffled side-by-side within each Feature_Space
combo <- dplyr::bind_rows(
  rmse_real %>% dplyr::mutate(Dataset = "Real"),
  rmse_perm %>% dplyr::mutate(Dataset = "Shuffled")
) %>%
  dplyr::mutate(
    Dataset       = factor(Dataset, levels = c("Real", "Shuffled")),
    Feature_Space = factor(Feature_Space, levels = feature_levels),
    Model         = factor(Model, levels = c("Random forest", "Logistic regression")),
    xgrp          = interaction(Feature_Space, Dataset, lex.order = TRUE, drop = TRUE)
  ) %>%
  dplyr::arrange(Feature_Space, Dataset, Model)

x_labels <- setNames(
  object = as.character(
    unlist(lapply(feature_levels, function(f) paste0(f, "\n", c("Real", "Shuffled"))))
  ),
  nm = levels(combo$xgrp)
)

p_combo <- ggplot(
  combo,
  aes(x = xgrp, y = RMSE)
) +
  geom_boxplot(
    aes(fill = Model, alpha = Dataset),
    color = "black",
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
    y = "Root mean square error (meters)",
    fill = "Model"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

readr::write_tsv(combo, file.path(plots_dir, "depth_rmse_boxplot_real_vs_perm_data.tsv"))

ggsave(file.path(plots_dir, "depth_rmse_boxplot_real_vs_perm.png"), p_combo, width = 4.8, height = 5.8, dpi = 600)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_real_vs_perm.pdf"),  p_combo, width = 4.8, height = 5.8)
ggsave(file.path(plots_dir, "depth_rmse_boxplot_real_vs_perm.svg"),  p_combo, width = 4.8, height = 5.8)

message("Depth RMSE plots saved under: ", plots_dir)