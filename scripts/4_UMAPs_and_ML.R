### Run after rare gene filtering and reduced matrix generation

# Support your local library
library(readr)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ggplot2)
library(uwot)
library(furrr)
library(tidymodels)
library(ranger)
library(vip)
library(future)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)

# Paths
setwd("/pl/active/jravilab/cyano/manuscript/")
library(here)
data_dir    <- here::here("data")
results_dir <- here::here("results")
plots_dir   <- here::here("plots")

n_threads   <- 16        # UMAP CPUs

# Load upstream data from scripts 1 and 3
metadata  <- readr::read_tsv(file.path(data_dir, "metadata_with_busco.tsv"))
train_ids <- readr::read_lines(file.path(data_dir, "train_ids.txt"))
test_ids  <- readr::read_lines(file.path(data_dir, "test_ids.txt"))

# Reduced/PCA-ready inputs produced in prior script
reduced_matrix_path <- file.path(data_dir, "reduced_pangenome_matrix.tsv")
train_reduced_path  <- file.path(data_dir, "model_input_clean.tsv")
test_reduced_path   <- file.path(data_dir, "model_input_test_clean.tsv")

# Transposed full pangenome from prior script
pang_full_t <- readr::read_tsv(file.path(data_dir, "pangenome_transposed.tsv"))
full_gene_cols <- setdiff(colnames(pang_full_t), "accession")

### UMAPs of the full feature space before any modeling

# Merge the full matrix with metadata
merged_full <- dplyr::inner_join(metadata, pang_full_t, by = "accession")

# Build the full gene matrix (and hide all the non-gene stuff)
gene_matrix_full <- merged_full %>%
  dplyr::select(-accession, -gff_path, -ecotype,
                -depth, -depth_numeric, -BUSCO_completeness) %>%
  as.matrix()

# Seeds for UMAPs
global_umap_seed <- 1989L
train_umap_seed  <- 1989L

# Log the UMAP seeds for reproducibility (we love that stuff)
umap_seeds_log <- tibble(
  scope = c("full_dataset", "training_only"),
  seed  = c(global_umap_seed, train_umap_seed)
)
readr::write_tsv(umap_seeds_log, file.path(plots_dir, "umap_full_seeds.tsv"))

# Global UMAP
set.seed(global_umap_seed)
umap_full <- uwot::umap(
  gene_matrix_full,
  n_neighbors = 30, metric = "euclidean",
  n_threads = n_threads, verbose = TRUE
)
umap_full_df <- as_tibble(umap_full) %>%
  setNames(c("UMAP1", "UMAP2")) %>%
  bind_cols(merged_full %>% select(accession, ecotype,
                                   depth, depth_numeric, BUSCO_completeness))

p_ecotype <- ggplot(umap_full_df, aes(x = UMAP1, y = UMAP2, color = ecotype)) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = c("HL" = "skyblue1", "LL" = "blue4")) +
  labs(color = "Recorded ecotype") +
  theme_minimal()
ggsave(file.path(plots_dir, "umap_full_ecotype.png"),
       p_ecotype, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(plots_dir, "umap_full_ecotype.svg"),
       p_ecotype, width = 7, height = 5.5)

p_depth <- ggplot(umap_full_df, aes(x = UMAP1, y = UMAP2, color = depth_numeric)) +
  geom_point(alpha = 0.7) +
  scale_color_viridis_c(direction = -1) +
  labs(color = "Depth of isolation\n(meters)") +
  theme_minimal()
ggsave(file.path(plots_dir, "umap_full_depth.png"),
       p_depth, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(plots_dir, "umap_full_depth.svg"),
       p_depth, width = 7, height = 5.5)

p_busco <- ggplot(umap_full_df, aes(x = UMAP1, y = UMAP2, color = BUSCO_completeness)) +
  geom_point(alpha = 0.7) +
  scale_color_viridis_c(option = "plasma", direction = -1) +
  labs(color = "BUSCO completeness\n(%)") +
  theme_minimal()
ggsave(file.path(plots_dir, "umap_full_busco.png"),
       p_busco, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(plots_dir, "umap_full_busco.svg"),
       p_busco, width = 7, height = 5.5)

# UMAP on the full feature space of the training set only as compared to everything above
train_full <- merged_full %>% filter(accession %in% train_ids)
train_matrix_full <- train_full %>% select(all_of(full_gene_cols)) %>% as.matrix()

set.seed(train_umap_seed)
umap_train_full <- uwot::umap(
  train_matrix_full,
  n_neighbors = 30, metric = "euclidean",
  n_threads = n_threads, verbose = TRUE
)
umap_train_df <- as_tibble(umap_train_full) %>%
  setNames(c("UMAP1", "UMAP2")) %>%
  bind_cols(train_full %>% select(accession, ecotype, depth_numeric))

p_train_ecotype <- ggplot(umap_train_df, aes(x = UMAP1, y = UMAP2, color = ecotype)) +
  geom_point(alpha = 0.7) +
  scale_color_manual(values = c("HL" = "skyblue1", "LL" = "blue4")) +
  labs(color = "Recorded ecotype") +
  theme_minimal()
ggsave(file.path(plots_dir, "umap_train_full_ecotype.png"), p_train_ecotype, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(plots_dir, "umap_train_full_ecotype.svg"), p_train_ecotype, width = 7, height = 5.5)

p_train_depth <- ggplot(umap_train_df, aes(x = UMAP1, y = UMAP2, color = depth_numeric)) +
  geom_point(alpha = 0.7) +
  scale_color_viridis_c(direction = -1) +
  labs(color = "Depth of isolation\n(meters)") +
  theme_minimal()
ggsave(file.path(plots_dir, "umap_train_full_depth.png"), p_train_depth, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(plots_dir, "umap_train_full_depth.svg"), p_train_depth, width = 7, height = 5.5)

### Modeling (ecotype) with feature_space of either full, reduced, or pca
### Uses upstream matrices. To tweak those, bounce back to scripts 1 and 3

# Increasing RAM cap for modeling on our HPC cluster -- adjust as needed!
options(future.globals.maxSize = 20 * 1024^3)

# Ecotype function
run_ecotype_model <- function(
    feature_space = c("full", "reduced", "pca"),
    model_type    = c("rf", "lr"),
    runs          = 10,
    rf_trees      = 1000,
    n_threads     = n_threads,
    top_k_genes   = 50
) {
  feature_space <- match.arg(feature_space)
  model_type    <- match.arg(model_type)

  out_root <- file.path(results_dir, paste0(model_type, "_", feature_space), feature_space)
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

  future::plan(multisession, workers = n_threads)
  on.exit({
    future::plan(sequential)
  }, add = TRUE)

  all_metrics <- vector("list", runs)

  if (feature_space == "full") {
    train_data <- inner_join(metadata %>% filter(accession %in% train_ids), pang_full_t, by = "accession")
    test_data  <- inner_join(metadata %>% filter(accession %in% test_ids),  pang_full_t, by = "accession")
    gene_cols  <- setdiff(colnames(pang_full_t), "accession")
  } else {
    train_data <- readr::read_tsv(train_reduced_path)
    test_data  <- readr::read_tsv(test_reduced_path)
    gene_cols  <- setdiff(colnames(train_data), c("accession", "ecotype", "depth_numeric", "depth_bin"))
  }

  ctrl <- control_grid(parallel_over = "resamples", verbose = TRUE)

  for (i in seq_len(runs)) {
    run_seed   <- as.integer(sample.int(1e6, 1))
    split_seed <- run_seed + 1L
    model_seed <- run_seed + 2L
    umap_seed  <- run_seed + 3L

    run_dir <- file.path(out_root, paste0("run_", sprintf("%02d", i)))
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)

    set.seed(split_seed)
    eco_balanced <- train_data %>%
      group_by(ecotype) %>%
      sample_n(min(table(train_data$ecotype))) %>%
      ungroup()

    eco_split <- initial_split(eco_balanced, strata = ecotype)
    eco_train <- training(eco_split)
    eco_val   <- testing(eco_split)

    if (feature_space == "pca") {
      recipe_base <- recipe(ecotype ~ .,
                            data = eco_train %>% select(accession, ecotype, all_of(gene_cols))) %>%
        update_role(accession, new_role = "ID") %>%
        step_zv(all_predictors()) %>%
        step_normalize(all_predictors()) %>%
        step_pca(all_predictors(), num_comp = 50)
    } else {
      recipe_base <- recipe(ecotype ~ .,
                            data = eco_train %>% select(accession, ecotype, all_of(gene_cols))) %>%
        update_role(accession, new_role = "ID") %>%
        step_zv(all_predictors())
    }

    if (model_type == "rf") {
      model_spec <- rand_forest(mtry = tune(),
                                trees = as.integer(rf_trees), min_n = tune()) %>%
        set_engine("ranger", num.threads = as.integer(n_threads),
                   importance = "impurity") %>%
        set_mode("classification")
    } else {
      model_spec <- logistic_reg(penalty = tune(), mixture = tune()) %>%
        set_engine("glmnet") %>%
        set_mode("classification")
    }

    wf <- workflow() %>% add_recipe(recipe_base) %>% add_model(model_spec)

    set.seed(model_seed)
    res <- tune_grid(
      wf,
      resamples = vfold_cv(eco_train, v = 5, strata = ecotype),
      grid = 20,
      control = ctrl
    )

    best <- select_best(res, metric = "accuracy")
    final_wf <- finalize_workflow(wf, best)
    fit_obj  <- fit(final_wf, data = eco_train)

    preds <- predict(fit_obj, test_data, type = "class") %>%
      bind_cols(test_data %>% select(accession, ecotype)) %>%
      mutate(ecotype = factor(ecotype), .pred_class = factor(.pred_class))

    readr::write_tsv(preds, file.path(run_dir, "ecotype_predictions.tsv"))

    metrics <- bind_rows(
      metric_set(accuracy, f_meas, precision, recall)(preds, truth = ecotype, estimate = .pred_class),
      mcc(preds, truth = ecotype, estimate = .pred_class)
    )
    readr::write_tsv(metrics, file.path(run_dir, "ecotype_metrics.tsv"))
    all_metrics[[i]] <- metrics %>% mutate(run = i)

    lvl <- c("HL", "LL")
    preds <- preds %>%
      mutate(
        ecotype     = factor(ecotype, levels = lvl),
        .pred_class = factor(.pred_class, levels = lvl)
      )

    cm_test <- yardstick::conf_mat(preds, truth = ecotype, estimate = .pred_class)
    write_tsv(as_tibble(cm_test$table), file.path(run_dir, "confusion_matrix.tsv"))

    vip_obj <- vip(extract_fit_engine(fit_obj), num_features = 50)
    vip_df  <- vip_obj$data %>%
      select(Variable, Importance = Importance) %>%
      arrange(desc(Importance))
    readr::write_tsv(vip_df, file.path(run_dir, "vip_features.tsv"))
    ggsave(file.path(run_dir, "vip_plot.png"), plot = vip_obj, width = 8, height = 6, dpi = 300)

    if (model_type == "lr") {
      coef_df <- tidy(extract_fit_parsnip(fit_obj))
      vip_signed <- vip_df %>%
        left_join(coef_df %>% rename(Variable = term, Direction = estimate), by = "Variable")
      readr::write_tsv(vip_signed, file.path(run_dir, "vip_features_signed.tsv"))
    }

    best_pc <- NA_character_
    if (feature_space == "pca") {
      rec_prep <- extract_recipe(fit_obj, estimated = TRUE)
      pca_step_index <- which(purrr::map_chr(rec_prep$steps, ~ class(.x)[1]) == "step_pca")

      if (length(pca_step_index) == 1) {
        if (model_type == "lr") {
          coef_df <- tidy(extract_fit_parsnip(fit_obj))
          pc_vip <- coef_df %>%
            filter(grepl("^PC\\d+$", term)) %>%
            transmute(Variable = term, Importance = abs(estimate))
        } else {
          pc_vip <- vip_df %>%
            filter(grepl("^PC\\d+$", Variable)) %>%
            select(Variable, Importance)
        }

        pc_vip <- pc_vip %>%
          mutate(pc_num = as.integer(str_extract(Variable, "\\d+"))) %>%
          arrange(desc(Importance))

        readr::write_tsv(pc_vip %>% select(Variable, Importance), file.path(run_dir, "pc_vip.tsv"))

        if (nrow(pc_vip) > 0 && !all(is.na(pc_vip$pc_num))) {
          best_pc_num <- pc_vip$pc_num[1]
          pca_loadings <- tidy(rec_prep, number = pca_step_index)

          best_pc_top <- pca_loadings %>%
            mutate(pc_num = as.integer(str_extract(component, "\\d+"))) %>%
            filter(pc_num == best_pc_num) %>%
            arrange(desc(abs(value))) %>%
            slice_head(n = top_k_genes)
          readr::write_tsv(best_pc_top, file.path(run_dir, "best_pc_top_genes.tsv"))

          all_pcs_top <- pca_loadings %>%
            group_by(component) %>%
            slice_max(order_by = abs(value), n = top_k_genes, with_ties = FALSE) %>%
            ungroup()
          readr::write_tsv(all_pcs_top, file.path(run_dir, "all_pcs_top_genes.tsv"))

          best_pc <- paste0("PC", best_pc_num)
        }
      }
    }

    rec_prep <- extract_recipe(fit_obj, estimated = TRUE)
    test_baked <- bake(rec_prep, new_data = test_data, composition = "data.frame")
    predictor_cols <- setdiff(colnames(test_baked), c("ecotype", "accession"))
    gene_mat <- as.matrix(test_baked[, predictor_cols, drop = FALSE])

    set.seed(umap_seed)
    umap_res <- uwot::umap(gene_mat, n_neighbors = 30, metric = "euclidean",
                           n_threads = n_threads, verbose = TRUE)

    test_merged <- inner_join(test_data, preds %>% select(accession, .pred_class),
                              by = "accession")
    umap_df <- as_tibble(umap_res) %>%
      setNames(c("UMAP1", "UMAP2")) %>%
      bind_cols(test_merged %>% select(accession, ecotype, depth_numeric, .pred_class))

    p_pred <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = ecotype, shape = .pred_class)) +
      geom_point(alpha = 0.8, size = 2.5) +
      scale_color_manual(values = c("HL" = "skyblue1", "LL" = "blue4")) +
      theme_minimal()
    ggsave(file.path(run_dir, "umap_by_prediction.png"),
           p_pred, width = 7, height = 5.5, dpi = 300)

    p_dep <- ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = depth_numeric)) +
      geom_point(alpha = 0.8, size = 2.5) +
      scale_color_viridis_c(direction = -1) +
      theme_minimal()
    ggsave(file.path(run_dir, "umap_by_depth.png"), p_dep, width = 7, height = 5.5, dpi = 300)

    run_meta <- tibble(
      run = i,
      feature_space = feature_space,
      model_type = model_type,
      run_seed = run_seed,
      split_seed = split_seed,
      model_seed = model_seed,
      umap_seed = umap_seed,
      best_pc = best_pc,
      timestamp = as.character(Sys.time())
    )
    readr::write_tsv(run_meta, file.path(run_dir, "run_metadata.tsv"))
  }

  aggregate_metrics <- bind_rows(all_metrics)
  readr::write_tsv(aggregate_metrics, file.path(out_root, "aggregate_metrics.tsv"))

  mcc_stats <- aggregate_metrics %>%
    filter(.metric == "mcc") %>%
    summarise(mean_mcc = mean(.estimate), sd_mcc = sd(.estimate))
  readr::write_tsv(mcc_stats, file.path(out_root, "mcc_summary.tsv"))

  vip_files <- list.files(out_root, pattern = "vip_features.tsv",
                          recursive = TRUE, full.names = TRUE)
  vip_all <- purrr::map_dfr(vip_files, readr::read_tsv, .id = "source")
  vip_summary <- vip_all %>%
    count(Variable, name = "frequency") %>%
    arrange(desc(frequency))
  readr::write_tsv(vip_summary, file.path(out_root, "vip_feature_frequency.tsv"))

  if (feature_space == "pca") {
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

  run_meta_files <- list.files(out_root, pattern = "run_metadata.tsv",
                               recursive = TRUE, full.names = TRUE)
  if (length(run_meta_files) > 0) {
    runs_meta <- purrr::map_dfr(run_meta_files, readr::read_tsv, .id = "source")
    readr::write_tsv(runs_meta, file.path(out_root, "runs_metadata.tsv"))
  }

  invisible(aggregate_metrics)
}

# How to run this stuff:
# RF
run_ecotype_model(feature_space = "full", model_type = "rf", runs = 10,
                  rf_trees = 1000, n_threads = 16, top_k_genes = 50)
run_ecotype_model(feature_space = "pca", model_type = "rf", runs = 10,
                  rf_trees = 1000, n_threads = 16, top_k_genes = 50)
# LR
run_ecotype_model(feature_space = "full", model_type = "lr", runs = 10,
                  n_threads = 16, top_k_genes = 50)
run_ecotype_model(feature_space = "reduced", model_type = "lr", runs = 10,
                  n_threads = 16, top_k_genes = 50)
# PCA
run_ecotype_model(feature_space = "pca", model_type = "lr", runs = 10)

##
### Plots!
##

# MCC ecotype comparison barplot
models <- c("rf", "lr")
features <- c("full", "reduced", "pca")

mcc_df <- purrr::map_dfr(models, function(model) {
  purrr::map_dfr(features, function(feature) {
    metrics_path <- file.path(results_dir, paste0(model, "_", feature), feature, "mcc_summary.tsv")
    if (file.exists(metrics_path)) {
      metrics <- readr::read_tsv(metrics_path, show_col_types = FALSE)
      tibble(
        Model        = model,
        FeatureSpace = str_to_title(feature),
        Mean_MCC     = metrics$mean_mcc,
        SD_MCC       = metrics$sd_mcc
      )
    } else {
      tibble(Model = model, FeatureSpace = str_to_title(feature), Mean_MCC = NA_real_, SD_MCC = NA_real_)
    }
  })
})

mcc_df <- mcc_df %>%
  mutate(
    Model = recode(Model, rf = "Random forest", lr = "Logistic regression"),
    FeatureSpace = case_when(FeatureSpace == "Pca" ~ "PCA", TRUE ~ FeatureSpace),
    FeatureSpace = factor(FeatureSpace, levels = c("Full", "Reduced", "PCA"))
  )

p_mcc <- ggplot(mcc_df, aes(x = FeatureSpace, y = Mean_MCC, fill = Model)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.7),
           width = 0.6, na.rm = TRUE) +
  geom_errorbar(aes(ymin = Mean_MCC - SD_MCC, ymax = Mean_MCC + SD_MCC),
                position = position_dodge(width = 0.7), width = 0.2, na.rm = TRUE) +
  scale_fill_manual(values = c("Random forest" = "seagreen", "Logistic regression" = "gray")) +
  labs(x = "Feature Space", y = "Matthews correlation coefficient") +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(file.path(plots_dir, "ecotype_mcc_comparison_barplot.png"),
       p_mcc, width = 4, height = 5, dpi = 600)
ggsave(file.path(plots_dir, "ecotype_mcc_comparison_barplot.svg"),
       p_mcc, width = 4, height = 5, dpi = 600)

### FastANI heatmap with metadata annotations

# FastANI produces a pairwise compairson file that we're using here
ani_pairs <- readr::read_tsv(file.path(data_dir, "FastANI_435"), col_names = FALSE) %>%
  setNames(c("query_path", "ref_path", "ani", "fragments", "total_fragments")) %>%
  mutate(
    query_id = str_extract(query_path, "GCA_\\d+(\\.\\d+)?"),
    ref_id   = str_extract(ref_path,   "GCA_\\d+(\\.\\d+)?")
  )

# We need to parse that file into a matrix of pairwise comparisons
ani_matrix <- ani_pairs %>%
  select(query_id, ref_id, ani) %>%
  pivot_wider(names_from = ref_id, values_from = ani) %>%
  column_to_rownames("query_id") %>%
  as.matrix()

# Self comparisons across the diagonal
diag(ani_matrix) <- 100
ani_matrix[is.na(ani_matrix)] <- 0

metadata_aligned <- metadata %>%
  mutate(accession = str_extract(accession, "GCA_\\d+(\\.\\d+)?")) %>%
  filter(accession %in% rownames(ani_matrix)) %>%
  distinct(accession, .keep_all = TRUE) %>%
  arrange(match(accession, rownames(ani_matrix)))

ani_matrix <- ani_matrix[metadata_aligned$accession, metadata_aligned$accession]

metadata_sorted <- metadata_aligned %>% arrange(ecotype, depth_numeric)
sorted_ids <- metadata_sorted$accession
ani_matrix_sorted <- ani_matrix[sorted_ids, sorted_ids]

ecotype_colors <- c("HL" = "skyblue1", "LL" = "blue4")
col_anno <- HeatmapAnnotation(
  Ecotype = metadata_sorted$ecotype,
  col = list(Ecotype = ecotype_colors),
  which = "column"
)

depth_breaks <- seq(min(metadata_sorted$depth_numeric, na.rm = TRUE),
                    max(metadata_sorted$depth_numeric, na.rm = TRUE),
                    length.out = 5)
depth_colors <- viridis(5, direction = -1)
depth_anno <- HeatmapAnnotation(
  Depth = metadata_sorted$depth_numeric,
  col = list(Depth = colorRamp2(depth_breaks, depth_colors)),
  which = "row"
)

hm <- Heatmap(
  ani_matrix_sorted,
  name = "ANI",
  col = colorRamp2(c(74, 85, 100), c("white", "gray50", "gray15")),
  show_row_names = FALSE, show_column_names = FALSE,
  top_annotation = col_anno, left_annotation = depth_anno,
  cluster_rows = FALSE, cluster_columns = FALSE
)

# Not "grammar of graphics" compliant so saving is a little funky
png(file.path(plots_dir, "fastani_with_metadata.png"),
    width = 4500, height = 4000, res = 600)
draw(hm)
dev.off()
