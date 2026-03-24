# 19_run_panta_by_clade.R
# Purpose:
# Run PanTA pangenome construction separately for each ProPortal clade.
# This script consumes clade-specific GFF lists produced by
# `06_pangenome_data_prep.R` and writes PanTA outputs to per-clade directories.
#
# Inputs:
#   data/processed/combined_gff_paths_clade_<CLADE>.txt
#
# Outputs:
#   data/PanTA/clade_<CLADE>/
#   data/PanTA/logs/panta_run_clade_<CLADE>.log
#
# Notes:
#   - Does NOT run the full pangenome.
#   - Uses identical PanTA parameters as 07_run_panta.R for comparability.
#   - Each clade is run independently (failure in one does not stop others).
#
# Requirements:
#   Docker or Apptainer/Singularity available on PATH.

suppressPackageStartupMessages({
  library(jsonlite)
  library(here)
})

# User-configurable settings
engine     <- "auto"                 # "auto", "docker", or "apptainer"
image      <- "amromics/panta:latest"
threads    <- 30                      # threads passed to PanTA (-t)

# PanTA parameters
blast_method <- "diamond"
identity     <- 0.7
ld_cutoff    <- 0.7
al_cutoff    <- 0.0
as_cutoff    <- 0.0
evalue       <- 1e-06
dont_split   <- TRUE


# Set repo paths via here()
p <- function(...) here::here(...)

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
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x

# Input discovery
processed_dir <- p("data", "processed")
panta_root    <- p("data", "PanTA")
logdir        <- p(panta_root, "logs")

ensure_dir(panta_root)
ensure_dir(logdir)

clade_lists <- list.files(
  processed_dir,
  pattern = "^combined_gff_paths_clade_.*\\.txt$",
  full.names = TRUE
)

if (length(clade_lists) == 0) {
  stop(
    "No clade-specific GFF lists found in ", processed_dir, ".\n",
    "Please run `06_pangenome_data_prep.R` first."
  )
}

# Engine detection
is_linux <- function() {
  tolower(Sys.info()[["sysname"]] %||% "") == "linux"
}

safe_uid_gid <- function() {
  if (!is_linux()) return(NULL)
  if (!exists("Sys.getuid") || !exists("Sys.getgid")) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

detect_engine <- function(choice = c("auto", "docker", "apptainer")) {
  choice <- match.arg(choice)
  if (choice %in% c("docker", "apptainer")) return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer/Singularity).")
}

engine <- detect_engine(engine)

# Handle Apptainer image resolution
panta_sif <- Sys.getenv("PANTA_SIF", unset = "")
apptainer_image <- if (nzchar(panta_sif)) panta_sif else paste0("docker://", image)

apptainer_exe <- if (nzchar(Sys.which("apptainer"))) "apptainer" else
  if (nzchar(Sys.which("singularity"))) "singularity" else ""

if (engine == "apptainer" && !nzchar(apptainer_exe)) {
  stop("Apptainer/Singularity not found on PATH.")
}

# Handle Apple Silicon Docker emulation
host_arch <- tolower(Sys.info()[["machine"]] %||% "")
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

# Command builders
build_cmd <- function(engine, image, repo_root, args_vec) {

  uidgid <- safe_uid_gid()
  repo_root <- here::here()

  if (engine == "docker") {
    base <- c(
      "docker", "run", "--rm",
      "-v", paste0(repo_root, ":/work"),
      "-w", "/work"
    )
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)
    c(base, image, args_vec)

  } else {
    c(
      apptainer_exe, "run",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      apptainer_image,
      args_vec
    )
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cat(
    sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")),
    file = log_file,
    append = TRUE
  )
  system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
}

# Run PanTA per clade
for (gff_list_path in clade_lists) {

  clade_tag <- sub(
    "^combined_gff_paths_(.*)\\.txt$",
    "\\1",
    basename(gff_list_path)
  )

  message("Running PanTA for clade: ", clade_tag)

  gffs <- readLines(gff_list_path, warn = FALSE)
  gffs <- gffs[nzchar(gffs)]

  if (length(gffs) == 0) {
    warning("Skipping clade ", clade_tag, ": GFF list is empty.")
    next
  }

  out_dir <- panta_root
  out_sub <- paste0("clade_", clade_tag)
  out_in_container <- p("/work", out_dir, out_sub)
  ensure_dir(p(out_dir, out_sub))

  logf <- p(logdir, paste0("panta_run_clade_", clade_tag, ".log"))

  panta_args <- c(
    "panta", "main",
    "-g", gffs,
    "-o", out_in_container,
    "-b", blast_method,
    "-i", as.character(identity),
    "--LD", as.character(ld_cutoff),
    "--AL", as.character(al_cutoff),
    "--AS", as.character(as_cutoff),
    "-e", format(evalue, scientific = TRUE),
    "-t", as.character(threads)
  )

  if (isTRUE(dont_split)) {
    panta_args <- c(panta_args, "-s")
  }

  cmd <- build_cmd(engine, image, here::here(), panta_args)

  stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  cat(
    sprintf("[%s] Running PanTA for clade %s (%d GFFs)\n",
            stamp, clade_tag, length(gffs)),
    file = logf,
    append = TRUE
  )

  status <- run_cmd(cmd, logf)

  if (!is.numeric(status) || status != 0) {
    warning("PanTA failed for clade ", clade_tag, ". Check log: ", logf)
  } else {
    message("PanTA completed successfully for clade: ", clade_tag)
  }
}

message("All clade-specific PanTA runs complete!")
