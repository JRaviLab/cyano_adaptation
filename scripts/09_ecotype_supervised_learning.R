# 09_ecotype_supervised_learning.R
# Purpose:
#   Supervised ecotype modeling (HL vs. LL) using pangenome presence/absence features.
#   Models: Random Forest (ranger) and logistic regression (glmnet)
#   Feature spaces: full, reduced, PCA-on-reduced (PCA only applied on reduced space)
#
# Resampling:
#   5-fold CV with 10 repeats for tuning, yielding 50 resamples total
#
# Notes:
#   - Predictors come from pangenome matrices (not model_input TSVs), so metadata cols are ignored.
#   - Exports CV metrics, per-resample test metrics, VIP stability, PCA loadings, and simple plots.
#   - Uses here::here() for all paths.
#   - For permute_labels=TRUE, shuffled label results are saved into separate dirs.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(tidymodels)
  library(vip)
  library(ggplot2)
  library(tidyr)
  library(here)
  library(doFuture)
  library(future)
})

# Adjustable parameters
## n_workers sets the parallel workers for resampling and is set lower to avoid 
## memory issues with multiple very large models trying to run.
seed        <- 2026L
n_threads   <- 48L
n_workers   <- as.integer(Sys.getenv("ECO_WORKERS", "2"))
rf_trees    <- 1000L

# 5 fold CV + 10 resamplings
v_folds     <- 5L
v_repeats   <- 10L

# Tuning grid space
grid_size   <- 20L

# Simple plot of feature importance for top model
make_vip_pdf    <- TRUE

# How many features per PC, and how many top genes are we recording
pca_ncomp       <- 50L
top_k_genes     <- 50L
vip_consensus_k <- 50L

# What if we shuffle the labels to produce  a randomized baseline to compare against?
## ECO_PERMUTE toggles permutation, and ECO_PERMUTE_MODE controls the strategy.
## - none       = no permutation: default if ECO_PERMUTE=FALSE, leaves labels alone)
## - global     = just a single shuffle for the whole run: all resamples use the one shuffle
## - per_repeat = shuffle once per CV repeat: run 5-fold, reshuffle, repeat
permute_labels   <- isTRUE(as.logical(Sys.getenv("ECO_PERMUTE", "FALSE")))
permute_strategy <- tolower(Sys.getenv("ECO_PERMUTE_MODE", if (permute_labels) "global" else "none"))
permute_strategy <- match.arg(permute_strategy, c("none", "global", "per_repeat"))

# Set repo paths via here()
p <- function(...) here::here(...)

processed_dir <- p("data", "processed")
pang_full_in  <- p(processed_dir, "pangenome_transposed.tsv")
pang_red_in   <- p(processed_dir, "reduced_pangenome_matrix.tsv")
train_in      <- p(processed_dir, "model_input_train.tsv")
test_in       <- p(processed_dir, "model_input_test.tsv")

# What are we naming the output? Depends on the shuffle strategy chosen above
results_root <- p(
  "results",
  if (!permute_labels || permute_strategy == "none") {
    "ecotype"
  } else if (permute_strategy == "global") {
    "ecotype_perm_global"
  } else {
    "ecotype_perm_per_repeat"
  }
)
if (!dir.exists(results_root)) dir.create(results_root, recursive = TRUE, showWarnings = FALSE)

file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir  <- function(path) { if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }

if (!file_exists(train_in))     stop("Missing input: ", train_in)
if (!file_exists(test_in))      stop("Missing input: ", test_in)
if (!file_exists(pang_full_in)) stop("Missing input: ", pang_full_in)
if (!file_exists(pang_red_in))  stop("Missing input: ", pang_red_in)

# Utility functions
standardize_ecotype <- function(x) {
  x <- as.character(x)
  stringr::str_extract(x, "(HL|LL)")
}

plot_cv_variation <- function(tbl, metric_name, out_pdf) {
  g <- tbl %>%
    dplyr::filter(.metric == metric_name, !is.na(.estimate)) %>%
    ggplot(aes(x = .metric, y = .estimate)) +
    geom_violin(fill = "#cfe8ff", color = "#2b6cb0", alpha = 0.6, width = 0.9) +
    geom_boxplot(width = 0.2, outlier.shape = NA) +
    geom_jitter(width = 0.05, height = 0, alpha = 0.4, size = 1) +
    theme_minimal(base_size = 12) +
    labs(x = NULL, y = metric_name, title = paste0("Resample variation: ", metric_name)) +
    coord_cartesian(ylim = c(0, 1))
  ggsave(out_pdf, g, width = 5, height = 4, device = grDevices::pdf)
}

normalize_pc_label <- function(x) {
  x <- as.character(x)
  sub("^PC0+", "PC", x)
}

# Prevent BLAS/OpenMP oversubscription inside each worker on the HPC
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

# When running models on HPC, dramatically increase memory limits
## Please don't do this on your Chromebook
options(future.globals.maxSize = 60 * 1024^3)

# Parallel planning
use_parallel <- TRUE
if (isTRUE(use_parallel) &&
    requireNamespace("future", quietly = TRUE) &&
    requireNamespace("doFuture", quietly = TRUE)) {

  n_workers <- as.integer(min(n_workers, n_threads))
  if (.Platform$OS.type == "unix") {
    future::plan(future::multicore, workers = n_workers)
  } else {
    future::plan(future::multisession, workers = n_workers)
  }
  doFuture::registerDoFuture()
  on.exit({ future::plan(future::sequential) }, add = TRUE)

} else {
  message("Note: doFuture/future not available (or disabled). Running sequentially.")
}

# Load data
train_tbl <- readr::read_tsv(train_in, show_col_types = FALSE)
test_tbl  <- readr::read_tsv(test_in,  show_col_types = FALSE)

req_cols <- c("accession", "ecotype")
if (!all(req_cols %in% colnames(train_tbl))) stop("model_input_train.tsv must include: ", paste(req_cols, collapse = ", "))
if (!all(req_cols %in% colnames(test_tbl)))  stop("model_input_test.tsv must include: ",  paste(req_cols, collapse = ", "))

lvl <- c("HL", "LL")
train_tbl <- train_tbl %>%
  mutate(ecotype = standardize_ecotype(ecotype),
         ecotype = factor(ecotype, levels = lvl))
test_tbl <- test_tbl %>%
  mutate(ecotype = standardize_ecotype(ecotype),
         ecotype = factor(ecotype, levels = lvl))

bad_train <- train_tbl %>% filter(is.na(ecotype))
bad_test  <- test_tbl  %>% filter(is.na(ecotype))
if (nrow(bad_train) > 0) {
  readr::write_tsv(bad_train %>% select(accession, ecotype), p("data", "processed", "bad_ecotype_rows_train_ml.tsv"))
  stop("Some training data could not be ecotype mapped. See: data/processed/bad_ecotype_rows_train_ml.tsv")
}
if (nrow(bad_test) > 0) {
  readr::write_tsv(bad_test %>% select(accession, ecotype), p("data", "processed", "bad_ecotype_rows_test_ml.tsv"))
  stop("Some testing data could not be ecotype mapped. See: data/processed/bad_ecotype_rows_test_ml.tsv")
}

# Ensuring proper training/testing separation and class balance
acc_overlap <- intersect(train_tbl$accession, test_tbl$accession)
if (length(acc_overlap) > 0) {
  stop("WARNING! Some entries overlap in train and test: ", length(acc_overlap),
       " (See: , ", paste(head(acc_overlap, 5), collapse = ", "), " ...)")
}
readr::write_tsv(train_tbl %>% count(ecotype, name = "n"), file = file.path(results_root, "class_balance_train.tsv"))
readr::write_tsv(test_tbl  %>% count(ecotype, name = "n"), file = file.path(results_root, "class_balance_test.tsv"))

# Pangenome matrices
pang_full <- readr::read_tsv(pang_full_in, show_col_types = FALSE)
pang_red  <- readr::read_tsv(pang_red_in,  show_col_types = FALSE)
if (!("accession" %in% colnames(pang_full))) stop("pangenome_transposed.tsv must include accession column.")
if (!("accession" %in% colnames(pang_red)))  stop("reduced_pangenome_matrix.tsv must include accession column.")

full_gene_cols <- setdiff(colnames(pang_full), c("accession", "panta_id"))
red_gene_cols  <- setdiff(colnames(pang_red),  c("accession"))
if (length(full_gene_cols) == 0) stop("No gene columns found in pangenome_transposed.tsv after excluding accession/panta_id.")
if (length(red_gene_cols) == 0)  stop("No gene columns found in reduced_pangenome_matrix.tsv after excluding accession.")

# Throw fit in case metadata sneaks in through some future permutation of this script
forbidden_cols <- c("ecotype","depth","depth_m","depth_bin","set","split","label","study","project","cruise","batch")
if (length(intersect(full_gene_cols, forbidden_cols)) > 0) {
  stop("Forbidden columns in full predictors: ", paste(intersect(full_gene_cols, forbidden_cols), collapse = ", "))
}
if (length(intersect(red_gene_cols, forbidden_cols)) > 0) {
  stop("Forbidden columns in reduced predictors: ", paste(intersect(red_gene_cols, forbidden_cols), collapse = ", "))
}

# Build feature spaces for different model types
make_feature_data <- function(feature_space = c("full", "reduced", "pca")) {
  feature_space <- match.arg(feature_space)

  if (feature_space == "full") {
    train_x <- inner_join(train_tbl %>% select(accession, ecotype),
                          pang_full %>% select(accession, all_of(full_gene_cols)),
                          by = "accession")
    test_x  <- inner_join(test_tbl  %>% select(accession, ecotype),
                          pang_full %>% select(accession, all_of(full_gene_cols)),
                          by = "accession")
    gene_cols <- full_gene_cols
  } else {
    train_x <- inner_join(train_tbl %>% select(accession, ecotype),
                          pang_red %>% select(accession, all_of(red_gene_cols)),
                          by = "accession")
    test_x  <- inner_join(test_tbl  %>% select(accession, ecotype),
                          pang_red %>% select(accession, all_of(red_gene_cols)),
                          by = "accession")
    gene_cols <- red_gene_cols
  }

  if (nrow(train_x) == 0) stop("Feature join failed for feature_space: ", feature_space, ". Check if accessions are correct.")
  if (nrow(test_x)  == 0) stop("Feature join failed for feature_space: ", feature_space, ". Check if accessions are correct.")

  train_x <- train_x %>%
    mutate(across(all_of(gene_cols), ~ suppressWarnings(as.numeric(.))),
           across(all_of(gene_cols), ~ ifelse(is.na(.), 0, .)))
  test_x  <- test_x %>%
    mutate(across(all_of(gene_cols), ~ suppressWarnings(as.numeric(.))),
           across(all_of(gene_cols), ~ ifelse(is.na(.), 0, .)))

  # Order predictor names
  if (!identical(colnames(select(train_x, all_of(gene_cols))),
                 colnames(select(test_x,  all_of(gene_cols))))) {
    stop("The predictor columns do not align for feature_space: ", feature_space)
  }

  list(train = train_x, test = test_x, gene_cols = gene_cols)
}

make_recipe <- function(train_df, gene_cols, feature_space = c("full", "reduced", "pca")) {
  feature_space <- match.arg(feature_space)

  rec <- recipe(ecotype ~ ., data = train_df %>% select(accession, ecotype, all_of(gene_cols))) %>%
    update_role(accession, new_role = "ID")

  # Downsample for class balance
  if (TRUE) {
    if (!requireNamespace("themis", quietly = TRUE)) {
      stop("Downsampling requires the themis package. Check that it's installed!")
    }
    rec <- rec %>% themis::step_downsample(ecotype)
  }

  rec <- rec %>% step_zv(all_predictors())

  # PCA is a unique situation
  if (feature_space == "pca") {
    rec <- rec %>%
      step_normalize(all_predictors()) %>%
      step_pca(all_predictors(), num_comp = as.integer(pca_ncomp))
  }

  rec
}

make_model_spec <- function(model_type = c("rf", "lr"), rf_trees = 1000L, n_threads = 1L) {
  model_type <- match.arg(model_type)
  if (model_type == "rf") {
    rlang::inject(
      rand_forest(mtry = tune(), trees = !!as.integer(rf_trees), min_n = tune())
    ) %>%
      set_engine("ranger", num.threads = as.integer(n_threads), importance = "impurity") %>%
      set_mode("classification")
  } else {
    logistic_reg(penalty = tune(), mixture = tune()) %>%
      set_engine("glmnet") %>%
      set_mode("classification")
  }
}

# PCA is once again a unique situation
get_pca_loadings <- function(fit_wf) {
  rec <- extract_recipe(fit_wf, estimated = TRUE)
  idx <- which(purrr::map_chr(rec$steps, ~ class(.x)[1]) == "step_pca")
  if (length(idx) != 1) return(NULL)
  tidy(rec, number = idx)
}

# Save a bundle of metrics
ml_metrics <- metric_set(accuracy, mcc, f_meas, precision, recall)

# Shuffle the labels with a fixed seed (no replacement, preserves class counts)
shuffle_ecotype <- function(df, seed_val) {
  set.seed(as.integer(seed_val))
  df %>% mutate(ecotype = sample(ecotype, size = n(), replace = FALSE))
}

# Run a single model config based on all the stuff above
run_ecotype <- function(feature_space = c("full", "reduced", "pca"),
                        model_type    = c("rf", "lr")) {
  feature_space <- match.arg(feature_space)
  model_type    <- match.arg(model_type)

  out_dir <- file.path(results_root, paste0(model_type, "_", feature_space))
  ensure_dir(out_dir)

  dat          <- make_feature_data(feature_space)
  base_train_x <- dat$train
  test_x       <- dat$test
  gene_cols    <- dat$gene_cols

  writeLines(gene_cols, con = file.path(out_dir, "feature_columns_used.txt"))

  # Empty lists to fill up across any permutation repeats
  agg_cv_metrics                 <- list()
  agg_cv_metrics_per_resample    <- list()
  agg_assessment_metrics_by_res  <- list()
  agg_test_predictions_by_res    <- list()
  agg_test_metrics_by_res        <- list()
  agg_vip_by_resample            <- list()
  agg_pca_loadings_by_resample   <- list()
  agg_best_pc_by_resample        <- list()
  agg_pca_top_genes_by_pc_res    <- list()
  agg_best_pc_top_genes_by_res   <- list()
  agg_vip_audit                  <- list()

  # Decide how we're setting up repeats and folds
  repeats_to_run <- if (permute_labels && permute_strategy == "per_repeat") v_repeats else 1L
  # If we're not doing per_repeat, just run a single pass
  repeat_index_vec <- seq_len(repeats_to_run)

  # For the global permutation, cook up one shuffled training set up front
  if (permute_labels && permute_strategy == "global") {
    message("Randomizing training labels one time (global permutation ON).")
    base_train_x <- shuffle_ecotype(base_train_x, seed + 123L)
  }

  for (r in repeat_index_vec) {
    # Per-repeat output subdir
    rep_dir <- if (permute_labels && permute_strategy == "per_repeat") {
      ensure_dir(file.path(out_dir, sprintf("rep_%02d", r)))
    } else {
      out_dir
    }

    # Per-repeat training set
    if (permute_labels && permute_strategy == "per_repeat") {
      message("Per-repeat label shuffle: repeat ", r, " of ", v_repeats)
      train_x <- shuffle_ecotype(base_train_x, seed + 1000L * r)
    } else {
      train_x <- base_train_x
    }
    
    # Save the training labels used in this repeat for reproducibility
    lab_path <- if (permute_labels && permute_strategy == "per_repeat") {
      file.path(rep_dir, "train_labels_used.tsv")
    } else if (permute_labels && permute_strategy == "global" && r == 1) {
      file.path(out_dir, "train_labels_used.tsv")
    } else {
      NULL
    }
    if (!is.null(lab_path)) {
      readr::write_tsv(train_x %>% dplyr::select(accession, ecotype), lab_path)
    }

    # Build our resamples:
    # - per_repeat: we run a single 5-fold block (repeats=1)
    # - otherwise : we run 5x10 resamples in one go
    set.seed(seed + r)
    folds <- vfold_cv(
      train_x,
      v       = v_folds,
      repeats = if (permute_labels && permute_strategy == "per_repeat") 1L else v_repeats,
      strata  = ecotype
    )

    # Format our resample IDs
    ## When repeats>1, rsample adds id2 as the repeat tag
    resample_ids <- if ("id2" %in% colnames(folds)) paste0(folds$id, "_", folds$id2) else folds$id

    # Defining the recipe, spec, and workflow
    rec  <- make_recipe(train_x, gene_cols, feature_space)
    spec <- make_model_spec(model_type, rf_trees = rf_trees, n_threads = 1L)
    wf   <- workflow() %>% add_recipe(rec) %>% add_model(spec)

    # Not saving everything to keep outputs manageably small
    ctrl <- control_grid(
      save_pred     = FALSE,
      save_workflow = FALSE,
      extract       = function(x) NULL,
      parallel_over = "resamples",
      verbose       = TRUE
    )
    
    # Printing what's going on in the machine
    message("Running tune_grid: ", model_type, " + ", feature_space,
            if (permute_labels && permute_strategy == "per_repeat") paste0(" | repeat=", r) else "",
            " | resamples = ", nrow(folds),
            " | tune grid size = ", grid_size,
            " | # predictors = ", length(gene_cols),
            " | workers = ", n_workers,
            " | permute_mode = ", permute_strategy,
            " | started at = ", as.character(Sys.time()))

    set.seed(seed + 1L + r)
    tuned <- tune_grid(
      wf,
      resamples = folds,
      grid      = grid_size,
      metrics   = ml_metrics,
      control   = ctrl
    )

    message("Finished tune_grid: ", model_type, " + ", feature_space,
            if (permute_labels && permute_strategy == "per_repeat") paste0(" | repeat=", r) else "",
            " | finished at = ", as.character(Sys.time()))

    # Keep the small stuff that we actually use, including logging failures with clues as to why
    cv_metrics <- tryCatch(
      collect_metrics(tuned),
      error = function(e) {
        notes_file <- file.path(rep_dir, "tune_notes.txt")
        writeLines(capture.output(tune::show_notes(tuned)), notes_file)
        stop("WARNING! All models failed. Check notes at: ", notes_file)
      }
    )
    # Tag repeat for aggregation and write per-repeat file
    cv_metrics <- cv_metrics %>% mutate(rep_id = r)
    readr::write_tsv(cv_metrics, file.path(rep_dir, "cv_metrics.tsv"))
    agg_cv_metrics[[length(agg_cv_metrics) + 1L]] <- cv_metrics

    # MCC is the preferred selection metric
    best <- select_best(tuned, metric = "mcc")
    readr::write_tsv(best, file.path(rep_dir, "best_params.tsv"))
    
    # Save the per-resample CV metrics for the best config
    best_cfg <- tryCatch(tune::show_best(tuned, metric = "mcc", n = 1)$.config, error = function(e) NA_character_)
    if (!is.na(best_cfg)) {
      cv_metrics_per_resample <- tuned %>%
        collect_metrics(summarize = FALSE) %>%
        dplyr::filter(.config == best_cfg) %>%
        dplyr::select(id, dplyr::any_of("id2"), .metric, .estimate, .config) %>%
        dplyr::mutate(rep_id = r)
      readr::write_tsv(cv_metrics_per_resample, file.path(rep_dir, "cv_metrics_per_resample.tsv"))
      agg_cv_metrics_per_resample[[length(agg_cv_metrics_per_resample) + 1L]] <- cv_metrics_per_resample

      suppressWarnings({
        plot_cv_variation(cv_metrics_per_resample, "accuracy", file.path(rep_dir, "cv_variation_accuracy.pdf"))
        plot_cv_variation(cv_metrics_per_resample, "mcc",      file.path(rep_dir, "cv_variation_mcc.pdf"))
      })
    }

    # Finalize workflow and fit on the full training set of this repeat
    final_wf  <- finalize_workflow(wf, best)
    final_fit <- fit(final_wf, data = train_x)
    readr::write_rds(final_fit, file.path(rep_dir, "final_fit.rds"))

    # Test predictions/metrics for this repeat
    test_pred_class <- predict(final_fit, test_x, type = "class")
    test_pred_prob  <- predict(final_fit, test_x, type = "prob")
    preds_test <- bind_cols(
      test_x %>% select(accession, ecotype),
      test_pred_class,
      test_pred_prob
    ) %>%
      mutate(
        ecotype    = factor(ecotype, levels = lvl),
        .pred_class = factor(.pred_class, levels = lvl)
      )
    readr::write_tsv(preds_test, file.path(rep_dir, "test_predictions.tsv"))

    test_metrics <- ml_metrics(preds_test, truth = ecotype, estimate = .pred_class) %>%
      mutate(rep_id = r)
    readr::write_tsv(test_metrics, file.path(rep_dir, "test_metrics.tsv"))

    cm <- conf_mat(preds_test, truth = ecotype, estimate = .pred_class)
    readr::write_tsv(as_tibble(cm$table), file.path(rep_dir, "test_confusion_matrix.tsv"))

    # Gather metrics on train-fold holdouts with the finished workflow
    resample_ids_cur <- if ("id2" %in% colnames(folds)) paste0(folds$id, "_", folds$id2) else folds$id
    assessment_metrics_by_resample <- purrr::map2_dfr(
      folds$splits, resample_ids_cur,
      function(split_obj, rid) {
        fit_wf   <- fit(final_wf, data = rsample::analysis(split_obj))
        assess   <- rsample::assessment(split_obj)
        pred_cls <- predict(fit_wf, assess, type = "class")
        out      <- dplyr::bind_cols(assess %>% dplyr::select(ecotype), pred_cls)
        ml_metrics(out, truth = ecotype, estimate = .pred_class) %>%
          dplyr::mutate(resample_id = rid, rep_id = r)
      }
    )
    readr::write_tsv(assessment_metrics_by_resample, file.path(rep_dir, "assessment_metrics_by_resample.tsv"))
    if (nrow(assessment_metrics_by_resample) > 0) {
      amr_tidy <- assessment_metrics_by_resample %>%
        dplyr::select(.metric, .estimate, resample_id, rep_id)
      suppressWarnings({
        plot_cv_variation(amr_tidy, "accuracy", file.path(rep_dir, "assessment_variation_accuracy.pdf"))
        plot_cv_variation(amr_tidy, "mcc",      file.path(rep_dir, "assessment_variation_mcc.pdf"))
      })
    }
    agg_assessment_metrics_by_res[[length(agg_assessment_metrics_by_res) + 1L]] <- assessment_metrics_by_resample

    # Fit per resample (analysis) to derive test predictions/metrics by resample for this repeat
    fitted_by_resample <- purrr::map(folds$splits, function(s) fit(final_wf, data = rsample::analysis(s)))

    test_predictions_by_resample <- purrr::map2_dfr(
      fitted_by_resample, resample_ids_cur,
      function(wf_fit, rid) {
        pred_class <- predict(wf_fit, test_x, type = "class")
        pred_prob  <- predict(wf_fit, test_x, type = "prob")
        dplyr::bind_cols(
          tibble(resample_id = rid, rep_id = r),
          test_x %>% dplyr::select(accession, ecotype),
          pred_class,
          pred_prob
        )
      }
    )
    readr::write_tsv(test_predictions_by_resample, file.path(rep_dir, "test_predictions_by_resample.tsv"))
    agg_test_predictions_by_res[[length(agg_test_predictions_by_res) + 1L]] <- test_predictions_by_resample

    test_metrics_by_resample <- purrr::map_dfr(
      split(test_predictions_by_resample, test_predictions_by_resample$resample_id),
      function(df) {
        rid <- unique(df$resample_id)
        ml_metrics(df, truth = ecotype, estimate = .pred_class) %>%
          dplyr::mutate(resample_id = rid, rep_id = r)
      }
    )
    readr::write_tsv(test_metrics_by_resample, file.path(rep_dir, "test_metrics_by_resample.tsv"))
    agg_test_metrics_by_res[[length(agg_test_metrics_by_res) + 1L]] <- test_metrics_by_resample

    test_metrics_summary <- test_metrics_by_resample %>%
      dplyr::group_by(.metric) %>%
      dplyr::summarize(
        n      = dplyr::n(),
        mean   = mean(.estimate, na.rm = TRUE),
        sd     = sd(.estimate, na.rm = TRUE),
        median = median(.estimate, na.rm = TRUE),
        p05    = quantile(.estimate, 0.05, na.rm = TRUE),
        p95    = quantile(.estimate, 0.95, na.rm = TRUE),
        .groups = "drop"
      )
    readr::write_tsv(test_metrics_summary, file.path(rep_dir, "test_metrics_by_resample_summary.tsv"))

    suppressWarnings({
      plot_cv_variation(test_metrics_by_resample, "accuracy", file.path(rep_dir, "test_variation_accuracy.pdf"))
      plot_cv_variation(test_metrics_by_resample, "mcc",      file.path(rep_dir, "test_variation_mcc.pdf"))
    })

    # VIP for the final fit to get those delicious top features
    if (model_type == "rf") {
      vip_plot <- vip::vip(extract_fit_engine(final_fit), num_features = 50)
      vip_df   <- vip_plot$data %>% select(Variable, Importance) %>% arrange(desc(Importance))
      readr::write_tsv(vip_df, file.path(rep_dir, "vip_features_final_fit.tsv"))
      if (isTRUE(make_vip_pdf)) {
        ggsave(file.path(rep_dir, "vip_plot_final_fit.pdf"), vip_plot, width = 8, height = 6, device = grDevices::pdf)
      }
    
      # VIP ecotype prevalence audit (RF only; skip for PCA feature space)
      if (feature_space != "pca" && nrow(vip_df) > 0) {
        audit_top <- min(50L, nrow(vip_df))
        vars <- intersect(vip_df$Variable[seq_len(audit_top)], gene_cols)
    
        if (length(vars) > 0) {
          prev_tbl <- function(df, vars) {
            df %>%
              dplyr::select(ecotype, dplyr::all_of(vars)) %>%
              tidyr::pivot_longer(cols = -ecotype, names_to = "gene", values_to = "val") %>%
              dplyr::mutate(val = suppressWarnings(as.numeric(val)),
                            val = ifelse(is.na(val), 0, val)) %>%
              dplyr::group_by(gene, ecotype) %>%
              dplyr::summarize(prevalence = mean(val > 0), .groups = "drop")
          }
    
          train_prev <- prev_tbl(train_x, vars) %>% dplyr::mutate(split = "train")
          test_prev  <- prev_tbl(test_x,  vars) %>% dplyr::mutate(split = "test")
    
          audit_out <- dplyr::bind_rows(train_prev, test_prev) %>%
            tidyr::pivot_wider(names_from = c(split, ecotype), values_from = prevalence)
    
          # Per-repeat (or single-run) output
          readr::write_tsv(audit_out, file.path(rep_dir, "vip_top_feature_ecotype_prevalence.tsv"))
    
          # Keep for combined all-repeats summary
          audit_out_rep <- audit_out %>%
            dplyr::mutate(rep_id = r, .before = 1)
          agg_vip_audit[[length(agg_vip_audit) + 1L]] <- audit_out_rep
        }
      }
    
      # VIP by resample (top 50) with repeat tagging
      vip_by_resample <- purrr::map2_dfr(
        fitted_by_resample, resample_ids_cur,
        function(wf_fit, rid) {
          eng <- extract_fit_engine(wf_fit)
          v   <- vip::vip(eng, num_features = 50)
          v$data %>% dplyr::select(Variable, Importance) %>%
            dplyr::arrange(dplyr::desc(Importance)) %>%
            dplyr::mutate(resample_id = rid, rep_id = r)
        }
      )
       } else {
  coef_df <- broom::tidy(extract_fit_parsnip(final_fit)) %>%
    dplyr::filter(term != "(Intercept)") %>%
    dplyr::mutate(Importance = abs(estimate)) %>%
    dplyr::arrange(dplyr::desc(Importance))
  readr::write_tsv(coef_df %>% dplyr::select(Variable = term, Direction = estimate, Importance),
                   file.path(rep_dir, "vip_features_signed_final_fit.tsv"))
  readr::write_tsv(coef_df %>% dplyr::select(Variable = term, Importance),
                   file.path(rep_dir, "vip_features_final_fit.tsv"))
  if (isTRUE(make_vip_pdf)) {
    vip_plot <- ggplot(coef_df %>% dplyr::slice_head(n = 50),
                       aes(x = reorder(term, Importance), y = Importance)) +
      geom_col() + coord_flip() + theme_minimal() +
      labs(x = NULL, y = "Abs(coef)", title = "Top coefficients (LR)")
    ggsave(file.path(rep_dir, "vip_plot_final_fit.pdf"), vip_plot, width = 8, height = 6, device = grDevices::pdf)
  }

  # VIP ecotype prevalence audit for LR (skip for PCA)
  if (feature_space != "pca" && nrow(coef_df) > 0) {
    audit_top <- min(50L, nrow(coef_df))
    vars <- intersect(coef_df$term[seq_len(audit_top)], gene_cols)

    if (length(vars) > 0) {
      prev_tbl <- function(df, vars) {
        df %>%
          dplyr::select(ecotype, dplyr::all_of(vars)) %>%
          tidyr::pivot_longer(cols = -ecotype, names_to = "gene", values_to = "val") %>%
          dplyr::mutate(val = suppressWarnings(as.numeric(val)),
                        val = ifelse(is.na(val), 0, val)) %>%
          dplyr::group_by(gene, ecotype) %>%
          dplyr::summarize(prevalence = mean(val > 0), .groups = "drop")
      }

      train_prev <- prev_tbl(train_x, vars) %>% dplyr::mutate(split = "train")
      test_prev  <- prev_tbl(test_x,  vars) %>% dplyr::mutate(split = "test")

      audit_out <- dplyr::bind_rows(train_prev, test_prev) %>%
        tidyr::pivot_wider(names_from = c(split, ecotype), values_from = prevalence)

      # Per-repeat (or single-run) output
      readr::write_tsv(audit_out, file.path(rep_dir, "vip_top_feature_ecotype_prevalence.tsv"))

      # Keep for combined all-repeats summary
      audit_out_rep <- audit_out %>%
        dplyr::mutate(rep_id = r, .before = 1)
      agg_vip_audit[[length(agg_vip_audit) + 1L]] <- audit_out_rep
    }
  }

  # VIP by resample (top 50) with repeat tagging
  vip_by_resample <- purrr::map2_dfr(
    fitted_by_resample, resample_ids_cur,
    function(wf_fit, rid) {
      co <- broom::tidy(extract_fit_parsnip(wf_fit)) %>%
        dplyr::filter(term != "(Intercept)") %>%
        dplyr::mutate(Importance = abs(estimate)) %>%
        dplyr::arrange(dplyr::desc(Importance)) %>%
        dplyr::transmute(Variable = term, Importance, resample_id = rid, rep_id = r) %>%
        dplyr::slice_head(n = 50)
    }
  )
}
    readr::write_tsv(vip_by_resample, file.path(rep_dir, "vip_by_resample.tsv"))
    agg_vip_by_resample[[length(agg_vip_by_resample) + 1L]] <- vip_by_resample

    # VIP overlap vs. performance and PCA extras
    vip_frequency <- vip_by_resample %>%
      count(Variable, name = "frequency") %>%
      arrange(desc(frequency))
    readr::write_tsv(vip_frequency, file.path(rep_dir, "vip_feature_frequency.tsv"))

    consensus_k   <- min(vip_consensus_k, nrow(vip_frequency))
    consensus_set <- vip_frequency %>% dplyr::slice_head(n = consensus_k) %>% dplyr::pull(Variable)

    vip_overlap_by_resample <- vip_by_resample %>%
      dplyr::group_by(resample_id) %>%
      dplyr::summarize(overlap_consensus = sum(Variable %in% consensus_set), .groups = "drop")

    test_mcc <- test_metrics_by_resample %>% dplyr::filter(.metric == "mcc") %>% dplyr::select(resample_id, test_mcc = .estimate)
    test_acc <- test_metrics_by_resample %>% dplyr::filter(.metric == "accuracy") %>% dplyr::select(resample_id, test_accuracy = .estimate)

    vip_perf <- vip_overlap_by_resample %>%
      dplyr::left_join(test_mcc, by = "resample_id") %>%
      dplyr::left_join(test_acc, by = "resample_id")
    readr::write_tsv(vip_perf, file.path(rep_dir, "vip_overlap_vs_test_performance.tsv"))

    corr_lines <- c(
      paste0("Consensus K: ", consensus_k),
      paste0("n resamples: ", nrow(vip_perf))
    )
    if (all(!is.na(vip_perf$test_mcc)) && length(unique(vip_perf$overlap_consensus)) > 1) {
      ct_mcc <- suppressWarnings(stats::cor.test(vip_perf$overlap_consensus, vip_perf$test_mcc, method = "pearson"))
      corr_lines <- c(corr_lines, sprintf("Pearson r (overlap vs test MCC): %.4f, p=%.3g", unname(ct_mcc$estimate), ct_mcc$p.value))
    }
    if (all(!is.na(vip_perf$test_accuracy)) && length(unique(vip_perf$overlap_consensus)) > 1) {
      ct_acc <- suppressWarnings(stats::cor.test(vip_perf$overlap_consensus, vip_perf$test_accuracy, method = "pearson"))
      corr_lines <- c(corr_lines, sprintf("Pearson r (overlap vs. test accuracy): %.4f, p=%.3g", unname(ct_acc$estimate), ct_acc$p.value))
    }
    writeLines(corr_lines, file.path(rep_dir, "vip_overlap_correlation.txt"))

    g1 <- ggplot(vip_perf, aes(x = overlap_consensus, y = test_mcc)) +
      geom_point(alpha = 0.7, color = "#2b6cb0") +
      geom_smooth(method = "lm", se = TRUE, color = "#2b6cb0") +
      theme_minimal(base_size = 12) +
      labs(x = paste0("Overlap with top ", consensus_k, " VIPs"), y = "MCC")
    ggsave(file.path(rep_dir, "test_mcc_vs_vip_consensus_overlap.pdf"), g1, width = 6, height = 4, device = grDevices::pdf)

    g2 <- ggplot(vip_perf, aes(x = overlap_consensus, y = test_accuracy)) +
      geom_point(alpha = 0.7, color = "#2f855a") +
      geom_smooth(method = "lm", se = TRUE, color = "#2f855a") +
      theme_minimal(base_size = 12) +
      labs(x = paste0("Overlap with top ", consensus_k, " VIPs"), y = "Accuracy")
    ggsave(file.path(rep_dir, "test_accuracy_vs_vip_consensus_overlap.pdf"), g2, width = 6, height = 4, device = grDevices::pdf)

    # PCA-specific outputs (repeat-scoped)
    if (feature_space == "pca") {
      get_load <- function(wf_fit) get_pca_loadings(wf_fit)
      loadings_by_resample <- purrr::map2_dfr(
        fitted_by_resample, resample_ids_cur,
        function(wf_fit, rid) {
          ld <- get_load(wf_fit)
          if (is.null(ld)) return(NULL)
          ld %>% mutate(resample_id = rid, rep_id = r)
        }
      )
      readr::write_tsv(loadings_by_resample, file.path(rep_dir, "pca_loadings_by_resample.tsv"))
      agg_pca_loadings_by_resample[[length(agg_pca_loadings_by_resample) + 1L]] <- loadings_by_resample

      loadings_by_resample <- loadings_by_resample %>% mutate(component_norm = normalize_pc_label(component))

      vip_by_resample_pc <- vip_by_resample %>%
        dplyr::filter(grepl("^PC\\d+$|^PC0\\d+$", Variable)) %>%
        dplyr::mutate(Variable_norm = normalize_pc_label(Variable))

      best_pc_by_resample <- vip_by_resample_pc %>%
        dplyr::group_by(resample_id, rep_id) %>%
        dplyr::slice_max(order_by = Importance, n = 1, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::transmute(resample_id, rep_id, best_pc = Variable_norm)
      readr::write_tsv(best_pc_by_resample, file.path(rep_dir, "best_pc_by_resample.tsv"))
      agg_best_pc_by_resample[[length(agg_best_pc_by_resample) + 1L]] <- best_pc_by_resample

      top_by_pc_resample <- loadings_by_resample %>%
        dplyr::group_by(resample_id, rep_id, component_norm) %>%
        dplyr::slice_max(order_by = abs(value), n = top_k_genes, with_ties = FALSE) %>%
        dplyr::ungroup()
      readr::write_tsv(top_by_pc_resample, file.path(rep_dir, "pca_top_genes_by_pc_resample.tsv"))
      agg_pca_top_genes_by_pc_res[[length(agg_pca_top_genes_by_pc_res) + 1L]] <- top_by_pc_resample

      best_pc_gene_tbl <- best_pc_by_resample %>%
        dplyr::left_join(top_by_pc_resample, by = c("resample_id", "rep_id", "best_pc" = "component_norm"))
      readr::write_tsv(best_pc_gene_tbl, file.path(rep_dir, "best_pc_top_genes_by_resample.tsv"))
      agg_best_pc_top_genes_by_res[[length(agg_best_pc_top_genes_by_res) + 1L]] <- best_pc_gene_tbl

      best_pc_gene_frequency <- best_pc_gene_tbl %>%
        dplyr::count(best_pc, terms, name = "frequency") %>%
        dplyr::arrange(best_pc, dplyr::desc(frequency)) %>%
        dplyr::rename(Gene = terms)
      readr::write_tsv(best_pc_gene_frequency, file.path(rep_dir, "best_pc_gene_frequency.tsv"))

      pca_gene_freq_by_pc <- top_by_pc_resample %>%
        dplyr::count(component_norm, terms, name = "frequency") %>%
        dplyr::arrange(component_norm, dplyr::desc(frequency)) %>%
        dplyr::rename(PC = component_norm, Gene = terms)
      readr::write_tsv(pca_gene_freq_by_pc, file.path(rep_dir, "pca_gene_frequency_by_pc.tsv"))
    }

    # Gather all the metadata and then some (including across repeats and folds)
    run_meta <- tibble(
      timestamp       = as.character(Sys.time()),
      seed            = seed,
      model_type      = model_type,
      feature_space   = feature_space,
      v_folds         = v_folds,
      v_repeats       = if (permute_labels && permute_strategy == "per_repeat") 1L else v_repeats,
      grid_size       = grid_size,
      rf_trees        = rf_trees,
      n_threads       = n_threads,
      n_workers       = n_workers,
      pca_ncomp       = pca_ncomp,
      top_k_genes     = top_k_genes,
      vip_consensus_k = vip_consensus_k,
      permute_labels  = permute_labels,
      permute_strategy= permute_strategy,
      rep_id          = r,
      results_root    = results_root
    )
    readr::write_tsv(run_meta, file.path(rep_dir, "run_metadata.tsv"))
    writeLines(capture.output(sessionInfo()), file.path(rep_dir, "session_info.txt"))
  } # end repeat loop

  # Make some combined summaries across all the repeats
  if (permute_labels && permute_strategy == "per_repeat") {
    # Bind and write combined tables at parent out_dir
    bind_write <- function(lst, path) {
      if (length(lst) == 0) return(invisible(NULL))
      df <- dplyr::bind_rows(lst)
      readr::write_tsv(df, file.path(out_dir, path))
      df
    }
    
    cv_metrics_all              <- bind_write(agg_cv_metrics, "cv_metrics_all_repeats.tsv")
    cv_metrics_resample_all     <- bind_write(agg_cv_metrics_per_resample, "cv_metrics_per_resample_all_repeats.tsv")
    assess_metrics_all          <- bind_write(agg_assessment_metrics_by_res, "assessment_metrics_by_resample_all_repeats.tsv")
    test_preds_resample_all     <- bind_write(agg_test_predictions_by_res, "test_predictions_by_resample_all_repeats.tsv")
    test_metrics_resample_all   <- bind_write(agg_test_metrics_by_res, "test_metrics_by_resample_all_repeats.tsv")
    vip_by_resample_all         <- bind_write(agg_vip_by_resample, "vip_by_resample_all_repeats.tsv")
    vip_audit_all               <- bind_write(agg_vip_audit, "vip_top_feature_ecotype_prevalence_all_repeats.tsv")

    if (!is.null(test_metrics_resample_all) && nrow(test_metrics_resample_all) > 0) {
      # Combined summary stats across repeats
      test_metrics_summary_all <- test_metrics_resample_all %>%
        dplyr::group_by(.metric) %>%
        dplyr::summarize(
          n      = dplyr::n(),
          mean   = mean(.estimate, na.rm = TRUE),
          sd     = sd(.estimate, na.rm = TRUE),
          median = median(.estimate, na.rm = TRUE),
          p05    = quantile(.estimate, 0.05, na.rm = TRUE),
          p95    = quantile(.estimate, 0.95, na.rm = TRUE),
          .groups = "drop"
        )
      readr::write_tsv(test_metrics_summary_all, file.path(out_dir, "test_metrics_by_resample_all_repeats_summary.tsv"))
      
      if (!is.null(cv_metrics_resample_all) && nrow(cv_metrics_resample_all) > 0) {
  suppressWarnings({
    plot_cv_variation(cv_metrics_resample_all, "accuracy",
                      file.path(out_dir, "cv_variation_accuracy_all_repeats.pdf"))
    plot_cv_variation(cv_metrics_resample_all, "mcc",
                      file.path(out_dir, "cv_variation_mcc_all_repeats.pdf"))
  })
}

      # Combined plots showing randomized baseline variation
      suppressWarnings({
        plot_cv_variation(test_metrics_resample_all, "accuracy", file.path(out_dir, "test_variation_accuracy_all_repeats.pdf"))
        plot_cv_variation(test_metrics_resample_all, "mcc",      file.path(out_dir, "test_variation_mcc_all_repeats.pdf"))
      })
    }

    if (feature_space == "pca") {
      bind_write(agg_pca_loadings_by_resample, "pca_loadings_by_resample_all_repeats.tsv")
      bind_write(agg_best_pc_by_resample,      "best_pc_by_resample_all_repeats.tsv")
      bind_write(agg_best_pc_top_genes_by_res, "best_pc_top_genes_by_resample_all_repeats.tsv")
      bind_write(agg_pca_top_genes_by_pc_res,  "pca_top_genes_by_pc_resample_all_repeats.tsv")
    }
  }

  message("Completed: ", model_type, " + ", feature_space,
          " | permute_mode = ", permute_strategy)
  invisible(TRUE)
}

# What to actually run!
configs <- tidyr::crossing(
  feature_space = c("full", "reduced", "pca"),
  model_type    = c("lr", "rf")
)

purrr::pwalk(configs, function(feature_space, model_type) {
  tryCatch(
    run_ecotype(feature_space = feature_space, model_type = model_type),
    error = function(e) {
      msg <- paste0("FAILED: ", model_type, " + ", feature_space, "\n", conditionMessage(e), "\n")
      writeLines(msg, file.path(results_root, paste0("FAILED_", model_type, "_", feature_space, ".log")))
      message(msg)
      invisible(FALSE)
    }
  )
})

message("All ecotype ML runs complete. Wrote results under: ", results_root)
