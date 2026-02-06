# 01_fetch_and_filter_metadata.R
# Purpose:
# Prochlorococcus metadata is exported from the JGI ProPortal genomes list.
# This database is deprecated as of January 2026, but the original metadata.tsv
# is provided in `/inst/extdata/metadata.tsv`. These data were curated from:
# https://img.jgi.doe.gov/cgi-bin/proportal/main.cgi?section=ProPortal&page=genomeList&class=prochlorococcus
#
# This script will keep rows with NCBI Accession IDs (needed to fetch that genome),
# keep rows with ProPortal ecotype/light data (needed for modeling labels), and
# identify and remove duplicate genomes. Its output includes a 1) filtered
# metadata table, 2) an accession list for NCBI Datasets, and 3) a simple summary/log.
#
# In the second code chunk, we use NCBI Datasets to fetch metadata for our genomes
# of interest. These metadata include depth of isolation information, which we then
# parse and connect per-genome for modeling purposes downstream.
#
# If you are using the data provided in this repository, the following scripts
# will assume it is at `/inst/extdata/metadata.tsv` and `/inst/extdata/ncbi_metadata.tsv`
# but if you are downloading your own data from ProPortal, please specify where it's saved.
#
# If you are using NCBI Datasets CLI to download fresh NCBI metadata rather than
# using the data included in the repository, then it will require a Docker or 
# Apptainer container to run. This does REQUIRE that you have Docker or Apptainer 
# available on your system PATH. Even if you do use the preloaded metadata for this
# step, Docker or Apptainer will be required for subsequent analysis!
#
# Note: 
# To enable fresh downloading of NCBI metadata, set `refresh_ncbi <- TRUE`.
# Docker OR Apptainer must be available on system PATH for refresh and subsequent steps.

# Wherever the script is invoked from, this will set 1 level higher (repo root) as wd
args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
script_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
repo_root  <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
setwd(repo_root)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(jsonlite)
})

# Helper functions to ensure directories and files properly exist
dir_exists <- function(path) {
  out <- dir.exists(path)
  out[is.na(out)] <- FALSE
  out
}

file_exists <- function(path) {
  out <- file.exists(path)
  out[is.na(out)] <- FALSE
  out
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

# Paths
infile  <- "inst/extdata/metadata.tsv"  # Default location for bundled metadata
out_dir <- "data/processed"             # Default outpath for rest of workflow

# Create the output directory
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Create the output file paths in that new directory
out_meta <- file.path(out_dir, "prochloro_light.tsv")
out_acc  <- file.path(out_dir, "prochloro_light_accessions.txt")
out_sum  <- file.path(out_dir, "prochloro_metadata_summary.json")

# Making sure the input metadata is actually in its specified home
if (!file_exists(infile)) {
  stop(
    "Input file not found: ", infile, "\n",
    "The ProPortal metadata file should be in `/inst/extdata/metadata.tsv` by default. \n",
    "If it is not there, it can be pulled from the repository."
  )
}

# Read in our metadata
prochloro <- read_tsv(infile, show_col_types = FALSE)

# We need these columns, so if there aren't there, throw a flag and warn that something's amiss
required_cols <- c("NCBI Assembly Accession", "Genome Name / Sample Name", "Proportal Ecotype")
missing_cols <- setdiff(required_cols, colnames(prochloro))
if (length(missing_cols) > 0) {
  stop("Some required columns are missing in the input TSV! These are: ", paste(missing_cols, collapse = ", "))
}

# First filter step: Every row needs an NCBI Assembly so we can actually use it
ncbi_prochloro <- prochloro %>%
  filter(!is.na(`NCBI Assembly Accession`), `NCBI Assembly Accession` != "")

# Identify duplicated accessions
dup_accessions <- ncbi_prochloro %>%
  count(`NCBI Assembly Accession`) %>%
  filter(n > 1) %>%
  pull(`NCBI Assembly Accession`)

# Any duplicate culprits go into dup_rows
dup_rows <- ncbi_prochloro %>%
  filter(`NCBI Assembly Accession` %in% dup_accessions)

# Convert the Public Release Date col to Date class
if (!inherits(ncbi_prochloro$`Public Release Date`, "Date")) {
  ncbi_prochloro <- ncbi_prochloro %>%
    mutate(`Public Release Date` = as.Date(`Public Release Date`))
}

# Deduplicate by keeping the most recent Public Release Date
## We're operating under the assumption that newer = better, so if you're bringing
## new data into this workflow (as opposed to the Jan 2026 ProPortal set), then
## consider checking any removed duplicates to ensure you actually want them removed!
ncbi_prochloro_dedup <- ncbi_prochloro %>%
  arrange(`NCBI Assembly Accession`, desc(`Public Release Date`)) %>%
  distinct(`NCBI Assembly Accession`, .keep_all = TRUE)

# Second filter step: Ensure we have ecotype data for modeling
light_prochloro <- ncbi_prochloro_dedup %>%
  filter(!is.na(`Proportal Ecotype`), `Proportal Ecotype` != "")

# Save the filtered output files for our remaining subset of genomes
write_tsv(light_prochloro, out_meta)

# Keep our saved output accessions in the same order as the metadata table
write_lines(light_prochloro$`NCBI Assembly Accession`, out_acc)

# Summary JSON for logging
summary_list <- list(
  input_file = infile,
  output_metadata = out_meta,
  output_accessions = out_acc,
  n_total_rows = nrow(prochloro),
  n_with_ncbi_accession = nrow(ncbi_prochloro),
  n_duplicate_accessions = length(dup_accessions),
  n_duplicate_rows = nrow(dup_rows),
  n_after_dedup = nrow(ncbi_prochloro_dedup),
  n_with_ecotype = nrow(light_prochloro),
  duplicate_accessions = dup_accessions
)

writeLines(toJSON(summary_list, pretty = TRUE, auto_unbox = TRUE), out_sum)

message("Initial data filtering completed.")
message("Wrote metadata to ", out_meta)
message("Wrote accessions to ", out_acc)

# NCBI metadata pull + depth normalization
## This part utilizes Docker or Apptainer containers, so ensure they are available
## on your system! Downstream scripts will also heavily rely on these software

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tidyr)
})

# User-configurable settings
refresh_ncbi <- TRUE                      # TRUE = re-download NCBI metadata
engine       <- "auto"                     # "auto", "docker", "apptainer"
image        <- "staphb/ncbi-datasets:latest"

# Inputs/outputs
ncbi_out_tsv <- "inst/extdata/ncbi_metadata.tsv"     # bundled in repo, can refresh
ncbi_log     <- file.path(out_dir, "ncbi_metadata_download.log")

depth_raw_out    <- file.path(out_dir, "ncbi_depth_raw_values.tsv")
depth_by_acc_out <- file.path(out_dir, "ncbi_depth_by_accession.tsv")
merged_out       <- file.path(out_dir, "prochloro_light_with_depth.tsv")

# Container helpers
`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x
repo_root <- getwd()

detect_engine <- function(choice = c("auto","docker","apptainer")) {
  choice <- match.arg(choice)
  if (choice %in% c("docker","apptainer")) return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer).")
}

# Apple Silicon note:
## Pin linux/amd64 on arm64 hosts so the image runs consistently.
host_arch <- tolower(Sys.info()[["machine"]] %||% "")
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

run_cmd <- function(cmd_vec, log_file, stdout_file = NULL) {
  exe <- cmd_vec[1]
  args <- cmd_vec[-1]
  
  cat(sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")),
      file = log_file, append = TRUE)
  
  if (!is.null(stdout_file)) {
    status <- system2(exe, args = args, stdout = stdout_file, stderr = log_file, wait = TRUE)
  } else {
    status <- system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
  }
  status
}

docker_base <- function(image, repo_root, docker_platform = NULL) {
  base <- c("docker", "run", "--rm",
            "-v", paste0(repo_root, ":/work"),
            "-w", "/work")
  if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
  c(base, image)
}

apptainer_base <- function(image, repo_root) {
  c("apptainer", "exec",
    "--bind", paste0(repo_root, ":/work"),
    "--pwd", "/work",
    paste0("docker://", image))
}

# NCBI metadata refresh
engine <- detect_engine(engine)

if (isTRUE(refresh_ncbi)) {
  message("Refreshing NCBI metadata with the NCBI Datasets CLI (containerized, 2-step).")
  
  # We rely on the accession list produced above
  if (!file_exists(out_acc)) {
    stop("Accessions file not found: ", out_acc,
         "\nRun the DOE filtering portion of this script first.")
  }
  
  # Ensure output directory exists
  ensure_dir(dirname(ncbi_out_tsv))
  
  # Save JSON Lines output next to the TSV for dataformat command
  ncbi_jsonl <- sub("\\.tsv$", ".jsonl", ncbi_out_tsv)
  if (identical(ncbi_jsonl, ncbi_out_tsv)) ncbi_jsonl <- paste0(ncbi_out_tsv, ".jsonl")
  
  # NCBI datasets summary to JSON lines
  cmd1 <- if (engine == "docker") {
    c(docker_base(image, repo_root, docker_platform),
      "datasets", "summary", "genome", "accession",
      "--inputfile", out_acc,
      "--as-json-lines")
  } else {
    c(apptainer_base(image, repo_root),
      "datasets", "summary", "genome", "accession",
      "--inputfile", file.path("/work", out_acc),
      "--as-json-lines")
  }
  
  st1 <- run_cmd(cmd1, ncbi_log, stdout_file = ncbi_jsonl)
  if (!is.numeric(st1) || st1 != 0 || !file_exists(ncbi_jsonl)) {
    stop("datasets summary failed (JSONL not created). Check log: ", ncbi_log)
  }
  
  # NCBI dataformat TSV from JSON lines
  cmd2 <- if (engine == "docker") {
    c(docker_base(image, repo_root, docker_platform),
      "dataformat", "tsv", "genome",
      "--inputfile", ncbi_jsonl)
  } else {
    c(apptainer_base(image, repo_root),
      "dataformat", "tsv", "genome",
      "--inputfile", file.path("/work", ncbi_jsonl))
  }
  
  st2 <- run_cmd(cmd2, ncbi_log, stdout_file = ncbi_out_tsv)
  if (!is.numeric(st2) || st2 != 0 || !file_exists(ncbi_out_tsv)) {
    stop("dataformat conversion failed (TSV not created). Check log: ", ncbi_log)
  }
  
  message("NCBI metadata refresh completed.")
  message("Wrote JSONL to ", ncbi_jsonl)
  message("Wrote TSV  to ", ncbi_out_tsv)
}

if (!file_exists(ncbi_out_tsv)) {
  stop("NCBI metadata TSV not found: ", ncbi_out_tsv,
       "\nThis should be included in the repo at inst/extdata/ncbi_metadata.tsv, or set refresh_ncbi <- TRUE.")
}

# NCBI metadata fetching for depth of isolation extraction
find_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) NULL else hit[1]
}

# Basic ruleset for previously observed examples:
# - surface = 0m
# - photic zone = NA
# - ranges = NA
# - "Inc 130" and similar = NA
# - values with units = parse
# - values without units = assume meters
parse_depth <- function(x) {
  x0 <- as.character(x)
  if (is.na(x0) || !nzchar(trimws(x0))) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "missing"))
  }
  
  s <- tolower(trimws(x0))
  s <- str_replace_all(s, ",", "")
  s <- str_replace_all(s, "\\s+", " ")
  
  # missing data
  if (s %in% c("missing", "not collected", "not applicable", "na", "n/a")) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "missing_data"))
  }
  
  # qualitative edge cases with notes
  if (s == "surface") {
    return(tibble(depth_raw = x0, depth_m = 0, depth_note = "surface_assumed_0m"))
  }
  if (str_detect(s, "photic")) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "qualitative_photic_zone"))
  }
  
  # ranges return an NA value
  if (str_detect(s, "([0-9]*\\.?[0-9]+)\\s*[-–]\\s*([0-9]*\\.?[0-9]+)")) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "range_unhandled"))
  }
  
  # "Inc 130" style; unclear what Inc refers to, so ambiguous = NA
  if (str_detect(s, "^inc\\b")) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "inc_ambiguous"))
  }
  
  # Determine unit (meters desired)
  unit <- "m"
  if (str_detect(s, "\\b(ft|feet|foot)\\b")) unit <- "ft"
  if (str_detect(s, "\\b(cm|centimeter|centimetre)\\b")) unit <- "cm"
  if (str_detect(s, "\\b(km|kilometer|kilometre)\\b")) unit <- "km"
  if (str_detect(s, "\\b(m|meter|metre)\\b")) unit <- "m"
  
  conv <- switch(unit, m = 1, cm = 0.01, km = 1000, ft = 0.3048, 1)
  
  num <- suppressWarnings(as.numeric(str_extract(s, "[0-9]*\\.?[0-9]+")))
  if (is.na(num)) {
    return(tibble(depth_raw = x0, depth_m = NA_real_, depth_note = "no_numeric"))
  }
  
  val <- num * conv
  
  note <- paste0(
    "single;unit=", unit,
    if (!str_detect(s, "\\b(m|meter|metre|cm|km|ft|feet|foot)\\b")) ";assumed_m" else ""
  )
  
  tibble(depth_raw = x0, depth_m = val, depth_note = note)
}

# Read NCBI TSV
ncbi_tbl <- read_tsv(ncbi_out_tsv, show_col_types = FALSE)

acc_col <- find_col(ncbi_tbl, c("Assembly Accession", "accession", "Assembly accession"))
attr_name_col <- find_col(ncbi_tbl, c("Assembly BioSample Attribute Name", "BioSample Attribute Name"))
attr_val_col  <- find_col(ncbi_tbl, c("Assembly BioSample Attribute Value", "BioSample Attribute Value"))

if (is.null(acc_col) || is.null(attr_name_col) || is.null(attr_val_col)) {
  stop("Expected columns not found in NCBI TSV.\nNeed: Assembly Accession + Assembly BioSample Attribute Name + Assembly BioSample Attribute Value")
}

# Filter to DOE accessions
doe_acc <- light_prochloro$`NCBI Assembly Accession`

ncbi_depth <- ncbi_tbl %>%
  mutate(
    assembly_acc = as.character(.data[[acc_col]]),
    attr_name = tolower(trimws(as.character(.data[[attr_name_col]]))),
    attr_value = as.character(.data[[attr_val_col]])
  ) %>%
  filter(assembly_acc %in% doe_acc) %>%
  filter(attr_name == "depth")

# Raw depth unique values and counts
depth_raw_tbl <- ncbi_depth %>%
  mutate(depth_raw = trimws(attr_value)) %>%
  filter(!is.na(depth_raw), nzchar(depth_raw)) %>%
  count(depth_raw, sort = TRUE)

write_tsv(depth_raw_tbl, depth_raw_out)

# Parse depth values
## De-duplicate identical depth values per accession
depth_parsed <- ncbi_depth %>%
  mutate(depth_raw = trimws(attr_value)) %>%
  distinct(assembly_acc, depth_raw, .keep_all = TRUE) %>%
  mutate(parsed = purrr::map(depth_raw, ~ parse_depth(.x) %>% select(-depth_raw))) %>%
  tidyr::unnest_wider(parsed) %>%
  select(assembly_acc, depth_raw, depth_m, depth_note)

# Flag assemblies with conflicting depth values
depth_conflicts <- depth_parsed %>%
  group_by(assembly_acc) %>%
  summarise(
    n_unique_depth = n_distinct(depth_raw),
    depth_values = paste(sort(unique(depth_raw)), collapse = " | "),
    .groups = "drop"
  ) %>%
  filter(n_unique_depth > 1)

if (nrow(depth_conflicts) > 0) {
  write_tsv(depth_conflicts, file.path(out_dir, "ncbi_depth_conflicts.tsv"))
  stop(
    "Found assemblies with conflicting depth values (n_unique_depth > 1). ",
    "Wrote details to data/processed/ncbi_depth_conflicts.tsv"
  )
}

depth_by_acc <- depth_parsed %>%
  group_by(assembly_acc) %>%
  summarise(
    n_depth_records = n(),
    depth_raw_concat = paste(unique(depth_raw), collapse = " | "),
    depth_note_concat = paste(unique(depth_note), collapse = " | "),
    depth_m = unique(depth_m),
    .groups = "drop"
  )

write_tsv(depth_by_acc, depth_by_acc_out)

# Merge depth into DOE metadata
merged <- light_prochloro %>%
  left_join(depth_by_acc, by = c("NCBI Assembly Accession" = "assembly_acc"))

write_tsv(merged, merged_out)

message("NCBI depth extraction complete.")
message("Raw depth values:       ", depth_raw_out)
message("Depth by accession:     ", depth_by_acc_out)
message("Merged DOE+depth table: ", merged_out)
