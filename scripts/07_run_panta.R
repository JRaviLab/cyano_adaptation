# 07_run_panta.R
# Purpose:
# Run PanTA pangenome construction using containerized execution (Docker or Apptainer).
# This script consumes the stitched GFF list produced by `06_pangenome_data_prep.R` and
# writes PanTA outputs to a fixed results directory.
#
# Inputs:
#   data/processed/combined_gff_paths.txt
#
# Outputs:
#   data/PanTA/  (PanTA output directory)
#   data/PanTA/logs/panta_run.log
#   data/PanTA/logs/panta_run_summary.json
#
# Notes:
# Docker OR Apptainer must be available on system PATH.

suppressPackageStartupMessages({
  library(jsonlite)
})

# User-configurable settings
engine     <- "auto"                 # "auto", "docker", or "apptainer"
image      <- "amromics/panta:latest"
threads    <- 16                      # threads passed to PanTA (-t)
gff_list   <- "data/processed/combined_gff_paths.txt"
out_dir    <- "data/PanTA"

# PanTA parameters (match prior sbatch defaults)
blast_method <- "diamond"            # "diamond" or "blast"
identity     <- 0.7
ld_cutoff    <- 0.7
al_cutoff    <- 0.0
as_cutoff    <- 0.0
evalue       <- 1e-06
dont_split   <- TRUE                 # -s

# Paths/utilities
# Robust repo root (match scripts 01–06)
args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
script_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
repo_root  <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
setwd(repo_root)

p <- function(...) file.path(...)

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

`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x

# Logs
logdir <- p(out_dir, "logs")
ensure_dir(out_dir); ensure_dir(logdir)
logf   <- p(logdir, "panta_run.log")
sumf   <- p(logdir, "panta_run_summary.json")

# Basic checks
if (!file_exists(gff_list)) stop("GFF list not found: ", gff_list, " (Run `06_pangenome_data_prep.R` first.)")

gffs <- readLines(gff_list, warn = FALSE)
gffs <- gffs[nzchar(gffs)]

if (length(gffs) == 0) stop("GFF list is empty: ", gff_list)

missing_gffs <- gffs[!file.exists(gffs)]
if (length(missing_gffs) > 0) {
  writeLines(missing_gffs, con = p(logdir, "missing_gff_paths.txt"))
  stop("Some GFF paths listed in ", gff_list, " are missing on disk. ",
       "Wrote missing paths to ", p(logdir, "missing_gff_paths.txt"))
}

# Engine detection
is_linux <- function() tolower(Sys.info()[["sysname"]] %||% "") == "linux"

safe_uid_gid <- function() {
  if (!is_linux()) return(NULL)
  if (!exists("Sys.getuid") || !exists("Sys.getgid")) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

detect_engine <- function(choice = c("auto","docker","apptainer")) {
  choice <- match.arg(choice)
  if (choice %in% c("docker","apptainer")) return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer).")
}

engine <- detect_engine(engine)

# Prefer pre-converted SIF if available (faster on subsequent runs)
panta_sif <- Sys.getenv("PANTA_SIF", unset = "")
apptainer_image <- if (nzchar(panta_sif)) panta_sif else paste0("docker://", image)

# Define apptainer executable (apptainer vs. singularity naming)
apptainer_exe <- if (nzchar(Sys.which("apptainer"))) "apptainer" else if (nzchar(Sys.which("singularity"))) "singularity" else ""
if (engine == "apptainer" && !nzchar(apptainer_exe)) stop("Apptainer/Singularity not found on PATH.")

# Handle Mac Silicon through emulation
host_arch <- tolower(Sys.info()[["machine"]] %||% "")
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

# Build PanTA args
out_in_container <- p("/work", out_dir)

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

if (isTRUE(dont_split)) panta_args <- c(panta_args, "-s")

# Build container command
build_cmd <- function(engine, image, repo_root, args_vec) {
  uidgid <- safe_uid_gid()

  if (engine == "docker") {
    base <- c("docker", "run", "--rm",
              "-v", paste0(repo_root, ":/work"),
              "-w", "/work")
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)
    c(base, image, args_vec)
  } else {
    c(apptainer_exe, "run",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      apptainer_image,
      args_vec)
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cat(sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")),
      file = log_file, append = TRUE)
  system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
}

cmd <- build_cmd(engine, image, repo_root, panta_args)

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
cat(sprintf("[%s] Engine: %s | Image: %s | Threads: %d | GFFs: %d | Out: %s\n",
            stamp, engine, image, threads, length(gffs), out_dir),
    file = logf, append = TRUE)

status <- run_cmd(cmd, logf)

summary_list <- list(
  timestamp = stamp,
  engine = engine,
  image = image,
  threads = threads,
  gff_list_file = gff_list,
  n_gffs = length(gffs),
  out_dir = out_dir,
  status = status,
  blast_method = blast_method,
  identity = identity,
  LD = ld_cutoff,
  AL = al_cutoff,
  AS = as_cutoff,
  evalue = evalue,
  dont_split = dont_split,
  log_file = logf
)

# Write out a wee JSON summary
writeLines(jsonlite::toJSON(summary_list, pretty = TRUE, auto_unbox = TRUE), con = sumf)

if (!is.numeric(status) || status != 0) {
  stop("PanTA failed (status ", as.character(status), "). Check log: ", logf)
}

cat("PanTA complete. Proceed to downstream pangenome parsing.\n")
