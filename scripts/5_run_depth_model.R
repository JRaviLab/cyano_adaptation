### Run after rare gene filtering and reduced matrix generation
# Support your local library
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(furrr)
library(tidymodels)
library(ranger)
library(vip)
library(future)

# Paths on Alpine PL
setwd("/pl/active/jravilab/cyano/manuscript/")
library(here)
data_dir    <- here::here("data")
results_dir <- here::here("results")
plots_dir   <- here::here("plots")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(plots_dir,   showWarnings = FALSE, recursive = TRUE)

# Load upstream data from scripts 1 and 3
metadata  <- readr::read_tsv(file.path(data_dir, "metadata_with_busco.tsv"))
train_ids <- readr::read_lines(file.path(data_dir, "train_ids.txt"))
test_ids  <- readr::read_lines(file.path(data_dir, "test_ids.txt"))

# Reduced/PCA-ready inputs produced in prior script
reduced_matrix_path <- file.path(data_dir, "reduced_pangenome_matrix.tsv")
train_reduced_path  <- file.path(data_dir, "model_input_clean.tsv")
test_reduced_path   <- file.path(data_dir, "model_input_test_clean.tsv")

# Transposed full pangenome from prior script
pang_full_t    <- readr::read_tsv(file.path(data_dir, "pangenome_transposed.tsv"))
full_gene_cols <- setdiff(colnames(pang_full_t), "accession")

# Increasing RAM cap for modeling on our HPC cluster -- adjust as needed!
options(future.globals.maxSize = 20 * 1024^3)

# Function to run the depth regression models and prep metrics for plots
run_depth_model <- function(
    feature_space = c("full", "reduced", "pca"),
    model_type    = c("rf", "lr"),
    runs          = 10,
    rf_trees      = 1000,
    n_threads     = 16,
    top_k_genes   = 50
) {

  # Define the output directory structures (depth- namespaced to avoid collisions with ecotype)
  out_root <- file.path(results_dir, paste0("depth_", model_type, "_", feature_space), feature_space)
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  # Prepare data per feature space chosen
  if (feature_space == "full") {
    train_data <- inner_join(metadata %>% filter(accession %in% train_ids),
                             pang_full_t, by = "accession")
    test_data  <- inner_join(metadata %>% filter(accession %in% test_ids),
                             pang_full_t, by = "accession")
    gene_cols  <- setdiff(colnames(pang_full_t), "accession")
  } else {
    train_data <- readr::read_tsv(train_reduced_path)
    test_data  <- readr::read_tsv(test_reduced_path)
    gene_cols  <- setdiff(colnames(train_data),
                          c("accession", "ecotype", "depth_numeric", "depth_bin"))
  }

  all_metrics <- vector("list", runs)

  for (i in seq_len(runs)) {
    # Saving random seeds for all the runs conducted
    run_seed   <- as.integer(sample.int(1e6, 1))
    split_seed <- run_seed + 1L
    model_seed <- run_seed + 2L
    umap_seed  <- run_seed + 3L  # kept for parity (not used here)

    run_dir <- file.path(out_root, paste0("run_", sprintf("%02d", i)))
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

    # Parallel plan (works with ranger/RF, not with glmnet)
    if (model_type == "rf") {
      future::plan(multisession, workers = n_threads)
    } else {
      future::plan(sequential)
    }
    on.exit({
      future::plan(sequential)
    }, add = TRUE)

    # No class balancing here (regression)
    set.seed(split_seed)

    # Recipes
    if (feature_space == "pca") {
      recipe_base <- recipe(depth_numeric ~ ., data = train_data %>%
                              select(accession, depth_numeric, all_of(gene_cols))) %>%
        update_role(accession, new_role = "ID") %>%
        step_zv(all_predictors()) %>%
        step_normalize(all_predictors()) %>%
        step_pca(all_predictors(), num_comp = 50)
    } else {
      recipe_base <- recipe(depth_numeric ~ ., data = train_data %>%
                              select(accession, depth_numeric, all_of(gene_cols))) %>%
        update_role(accession, new_role = "ID") %>%
        step_zv(all_predictors())
    }

    # Model parameters
    if (model_type == "rf") {
      model_spec <- rand_forest(mtry = tune(), trees = rf_trees, min_n = tune()) %>%
        set_engine("ranger", num.threads = n_threads, importance = "impurity") %>%
        set_mode("regression")
    } else {
      model_spec <- linear_reg(penalty = tune(), mixture = tune()) %>%
        set_engine("glmnet") %>%
        set_mode("regression")
    }

    wf <- workflow() %>% add_recipe(recipe_base) %>% add_model(model_spec)

    set.seed(model_seed)
    res <- tune_grid(
      wf,
      resamples = vfold_cv(train_data, v = 5),
      grid = 20
    )

    best <- select_best(res, metric = "rmse")
    final_wf <- finalize_workflow(wf, best)
    depth_fit <- fit(final_wf, data = train_data)

    depth_preds <- predict(depth_fit, test_data) %>%
      bind_cols(test_data %>% select(accession, depth_numeric)) %>%
      rename(predicted_depth = .pred)

    write_tsv(depth_preds, file.path(run_dir, "depth_predictions.tsv"))

    depth_metrics <- metric_set(rmse, rsq)(depth_preds, truth = depth_numeric,
                                           estimate = predicted_depth)
    write_tsv(depth_metrics, file.path(run_dir, "depth_metrics.tsv"))
    all_metrics[[i]] <- depth_metrics %>% mutate(run = i)

    # VIP for feature importance, and PCA shenanigans to extract features from top PCs
    vip_obj <- vip(extract_fit_engine(depth_fit), num_features = 50)
    vip_df  <- vip_obj$data %>%
      select(Variable, Importance = Importance) %>%
      arrange(desc(Importance))

    # Save VIP (PanTA gene clusters normally, or top PC if PCA)
    readr::write_tsv(vip_df, file.path(run_dir, "vip_features.tsv"))
    ggsave(file.path(run_dir, "vip_plot.png"), plot = vip_obj,
           width = 8, height = 6, dpi = 300)

    # If you're doing PCA, find the best PC (VIP) and pull out the genes that make it up
    best_pc <- NA_character_
    if (feature_space == "pca") {
      rec_prep <- extract_recipe(depth_fit, estimated = TRUE)
      pca_step_index <- which(purrr::map_chr(rec_prep$steps, ~ class(.x)[1]) == "step_pca")
      if (length(pca_step_index) == 1) {
        # VIP rank for PCs only
        pc_vip <- vip_df %>%
          filter(grepl("^PC\\d+$", Variable)) %>%
          arrange(desc(Importance))
        readr::write_tsv(pc_vip, file.path(run_dir, "pc_vip.tsv"))

        if (nrow(pc_vip) > 0) {
          best_pc <- pc_vip$Variable[1]

          # PC loadings table
          pca_loadings <- tidy(rec_prep, number = pca_step_index) # columns: terms, value, component

          # Pull out the genes that make up that useful PC so we know what's driving performance
          best_pc_top <- pca_loadings %>%
            filter(component == best_pc) %>%
            arrange(desc(abs(value))) %>%
            slice_head(n = top_k_genes)
          readr::write_tsv(best_pc_top, file.path(run_dir, "best_pc_top_genes.tsv"))

          # And might as well pull out all the other PC genes too
          all_pcs_top <- pca_loadings %>%
            group_by(component) %>%
            slice_max(order_by = abs(value), n = top_k_genes, with_ties = FALSE) %>%
            ungroup()
          readr::write_tsv(all_pcs_top, file.path(run_dir, "all_pcs_top_genes.tsv"))
        }
      }
    }

    # Save our extra run metadata (seeds + PC)
    run_meta <- tibble(
      run         = i,
      feature_space = feature_space,
      model_type  = model_type,
      run_seed    = run_seed,
      split_seed  = split_seed,
      model_seed  = model_seed,
      umap_seed   = umap_seed,
      best_pc     = best_pc,
      timestamp   = as.character(Sys.time())
    )
    readr::write_tsv(run_meta, file.path(run_dir, "run_metadata.tsv"))
  }

  # After all the runs run, aggregate the metrics and such
  # Performance metrics
  aggregate_metrics <- bind_rows(all_metrics)
  readr::write_tsv(aggregate_metrics, file.path(out_root, "aggregate_metrics.tsv"))

  rmse_stats <- aggregate_metrics %>%
    filter(.metric == "rmse") %>%
    summarise(mean_rmse = mean(.estimate), sd_rmse = sd(.estimate))
  readr::write_tsv(rmse_stats, file.path(out_root, "rmse_summary.tsv"))

  rsq_stats <- aggregate_metrics %>%
    filter(.metric == "rsq") %>%
    summarise(mean_rsq = mean(.estimate), sd_rsq = sd(.estimate))
  readr::write_tsv(rsq_stats, file.path(out_root, "rsq_summary.tsv"))

  # VIP recurring
  vip_files <- list.files(out_root, pattern = "vip_features.tsv",
                          recursive = TRUE, full.names = TRUE)
  if (length(vip_files) > 0) {
    vip_all <- purrr::map_dfr(vip_files, readr::read_tsv, .id = "source")
    vip_summary <- vip_all %>%
      count(Variable, name = "frequency") %>%
      arrange(desc(frequency))
    readr::write_tsv(vip_summary, file.path(out_root, "vip_feature_frequency.tsv"))
  }

  # PCA aggregations
  if (feature_space == "pca") {
    # Best-PC genes across runs
    best_files <- list.files(out_root, pattern = "best_pc_top_genes.tsv",
                             recursive = TRUE, full.names = TRUE)
    if (length(best_files) > 0) {
      best_all <- purrr::map_dfr(best_files, readr::read_tsv, .id = "source")
      best_freq <- best_all %>%
        count(terms, name = "frequency") %>%
        arrange(desc(frequency)) %>%
        rename(Gene = terms)
      readr::write_tsv(best_freq, file.path(out_root, "best_pc_gene_frequency.tsv"))

      best_contrib <- best_all %>%
        group_by(terms) %>%
        summarise(
          mean_abs_contribution    = mean(abs(value)),
          mean_signed_contribution = mean(value),
          .groups = "drop"
        ) %>%
        rename(Gene = terms) %>%
        arrange(desc(mean_abs_contribution))
      readr::write_tsv(best_contrib, file.path(out_root, "best_pc_gene_contribution_summary.tsv"))
    }

    # All-PCs genes across runs (not really used at the moment but just in case)
    all_files <- list.files(out_root, pattern = "all_pcs_top_genes.tsv",
                            recursive = TRUE, full.names = TRUE)
    if (length(all_files) > 0) {
      all_all <- purrr::map_dfr(all_files, readr::read_tsv, .id = "source")
      all_freq <- all_all %>%
        count(terms, name = "frequency") %>%
        arrange(desc(frequency)) %>%
        rename(Gene = terms)
      readr::write_tsv(all_freq, file.path(out_root, "all_pcs_gene_frequency.tsv"))
    }
  }

  # Save all the run metadata across runs into one big file
  run_meta_files <- list.files(out_root, pattern = "run_metadata.tsv",
                               recursive = TRUE, full.names = TRUE)
  if (length(run_meta_files) > 0) {
    runs_meta <- purrr::map_dfr(run_meta_files, readr::read_tsv, .id = "source")
    readr::write_tsv(runs_meta, file.path(out_root, "runs_metadata.tsv"))
  }

  invisible(aggregate_metrics)
}

# Plots!
# Plot performance of different depth models
models   <- c("rf", "lr")
features <- c("full", "reduced", "pca")

# Collect RMSE values with mean and SD
rmse_df <- purrr::map_dfr(models, function(model) {
  purrr::map_dfr(features, function(feature) {
    metrics_path <- file.path(results_dir, paste0("depth_", model, "_", feature),
                              feature, "rmse_summary.tsv")
    if (file.exists(metrics_path)) {
      metrics <- readr::read_tsv(metrics_path, show_col_types = FALSE)
      tibble(
        Model         = model,
        Feature_Space = str_to_title(feature),
        Mean_RMSE     = metrics$mean_rmse,
        SD_RMSE       = metrics$sd_rmse
      )
    } else {
      tibble(
        Model         = model,
        Feature_Space = str_to_title(feature),
        Mean_RMSE     = NA_real_,
        SD_RMSE       = NA_real_
      )
    }
  })
})

# Map the shorthand model names to full labels for visualization + factor
rmse_df <- rmse_df %>%
  mutate(
    Model = recode(Model, rf = "Random forest", lr = "Elastic net (glmnet)"),
    Feature_Space = case_when(
      Feature_Space == "Pca" ~ "PCA",
      TRUE ~ Feature_Space
    ),
    Feature_Space = factor(Feature_Space, levels = c("Full", "Reduced", "PCA"))
  )

# Plot root mean square error with error bars for depth models
p_rmse <- ggplot(rmse_df, aes(x = Feature_Space, y = Mean_RMSE, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7), width = 0.6, na.rm = TRUE) +
  geom_errorbar(aes(ymin = Mean_RMSE - SD_RMSE, ymax = Mean_RMSE + SD_RMSE),
                position = position_dodge(width = 0.7), width = 0.2, na.rm = TRUE) +
  scale_fill_manual(values = c("Random forest" = "seagreen", "Elastic net (glmnet)" = "gray")) +
  labs(x = "Feature space", y = "Root mean square error (meters)") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(plots_dir, "rmse_comparison_barplot.png"), p_rmse, width = 4, height = 5, dpi = 600)
