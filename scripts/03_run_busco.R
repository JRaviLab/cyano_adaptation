# 03_run_busco.R
# Purpose:
# Run BUSCO on all downloaded genomes from `02_download_genomes.R`, using the
# cyanobacterial lineage set. This script uses Docker or Apptainer to run BUSCO
# without requiring a local install, and organizes outputs per accession. Input
# data are assumed to be organized under `data/genomes/fasta/<ACCESSION>/`.
#
# This script runs sequentially by default, but will automatically switch to
# Slurm array mode when SLURM_ARRAY_TASK_ID is set (one genome per task). We 
# provide a template Slurm batch script to run this as an array job on a cluster,
# but any job will need be to tailored to your specific HPC setup before running.
#
# It will produce 1) BUSCO results under `data/busco/<ACCESSION>/<GENOME_BASENAME>/`,
# and 2) simple run logs at `data/busco/logs/busco_run.log` in addition to the
# standard BUSCO logs found in each output directory.
#
# Notes:
# Docker OR Apptainer must be available on system PATH.
# Lineage set: cyanobacteriota_odb12
# The offline parameter is used for HPC Slurm job arrays to avoid dozens of concurrent
# jobs pinging BUSCO servers for data version info and getting rate limited. It 
# is not needed for sequential jobs or if you restrict HPC concurrency enough.

suppressPackageStartupMessages({
  library(tools)
})

# User-configurable settings
engine    <- "auto"                 # "auto", "docker", or "apptainer"
image     <- "ezlabgva/busco:v6.0.0_cv1"
lineage   <- "cyanobacteriota_odb12"
mode      <- "genome"               # BUSCO mode: "genome" or "protein"
threads   <- 8                      # overridden by SLURM_CPUS_PER_TASK in array mode
indir     <- "data/genomes/fasta"   # From 02_download_genomes.R
outroot   <- "data/busco"
force     <- TRUE                   # Force run and overwrite if TRUE
offline   <- TRUE                   # Prefetch dataset, then run offline for arrays

# Wherever the script is invoked from, set repo root as wd
args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
script_dir <- normalizePath(dirname(script_path), winslash = "/", mustWork = TRUE)
repo_root  <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)
setwd(repo_root)

# Paths/utilities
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

is_linux <- function() tolower(Sys.info()[["sysname"]] %||% "") == "linux"

host_arch <- tolower(Sys.info()[["machine"]])
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

safe_uid_gid <- function() {
  if (!is_linux()) return(NULL)
  has_uid <- exists("Sys.getuid") && is.function(Sys.getuid)
  has_gid <- exists("Sys.getgid") && is.function(Sys.getgid)
  if (!has_uid || !has_gid) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

# Prefer apptainer if present; else singularity
apptainer_exe <- if (nzchar(Sys.which("apptainer"))) {
  "apptainer"
} else if (nzchar(Sys.which("singularity"))) {
  "singularity"
} else {
  NA_character_
}

detect_engine <- function(choice = c("auto","docker","apptainer")) {
  choice <- match.arg(choice)
  if (choice == "docker" || choice == "apptainer") return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer).")
}

engine <- detect_engine(engine)

# Prefer a pre-converted SIF on HPC if provided
busco_sif <- Sys.getenv("BUSCO_SIF", unset = "")
apptainer_image <- if (nzchar(busco_sif)) busco_sif else paste0("docker://", image)

# Slurm array mode (one genome per task)
slurm_task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
slurm_job_id  <- Sys.getenv("SLURM_ARRAY_JOB_ID", unset = "")
array_mode    <- nzchar(slurm_task_id)

# In array mode, use allocated threads for BUSCO jobs
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA)))
if (array_mode && !is.na(slurm_cpus) && slurm_cpus > 0) {
  threads <- slurm_cpus
}

# Logs
logdir <- p(outroot, "logs")
ensure_dir(outroot); ensure_dir(logdir)

logf <- if (array_mode) {
  p(logdir, sprintf("busco_run_%s_%s.log", slurm_job_id, slurm_task_id))
} else {
  p(logdir, "busco_run.log")
}

# Wait helpers to prevent unfortunate infinite hangs in array mode
WAIT_MANIFEST_SEC <- suppressWarnings(as.integer(Sys.getenv("BUSCO_WAIT_MANIFEST_SEC", unset = "300")))   # 5 min
WAIT_LINEAGE_SEC  <- suppressWarnings(as.integer(Sys.getenv("BUSCO_WAIT_LINEAGE_SEC",  unset = "1800")))  # 30 min
WAIT_POLL_SEC     <- suppressWarnings(as.integer(Sys.getenv("BUSCO_WAIT_POLL_SEC",     unset = "10")))    # poll interval

wait_for_file <- function(path, seconds = 1800L, poll = 10L, what = "file") {
  t0 <- Sys.time()
  while (!file.exists(path)) {
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > seconds) {
      stop("Timed out waiting for ", what, ": ", path)
    }
    Sys.sleep(poll)
  }
  TRUE
}

wait_for_dir <- function(path, seconds = 7200L, poll = 30L, what = "dir") {
  t0 <- Sys.time()
  while (!dir.exists(path)) {
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > seconds) {
      stop("Timed out waiting for ", what, ": ", path)
    }
    Sys.sleep(poll)
  }
  TRUE
}

# Build container command
build_cmd <- function(engine, image, repo_root, input_fa, lineage, mode, threads, out_dir) {
  uidgid <- safe_uid_gid()

  if (engine == "docker") {
    base <- c("docker", "run", "--rm",
              "-v", paste0(repo_root, ":/work"),
              "-w", "/work")
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)

    cmd <- c(base,
      image,
      "busco",
      "-i", input_fa,
      "-l", lineage,
      "-m", mode,
      "-o", basename(out_dir),
      "--out_path", dirname(out_dir),
      "--cpu", as.character(threads),
      "--download_path", "/work/.busco_downloads"
    )

    if (isTRUE(offline)) {
      cmd <- c(cmd, "--offline")
    }

    return(cmd)
  } else {
    if (is.na(apptainer_exe)) stop("Apptainer/Singularity not found on PATH.")

    cmd <- c(apptainer_exe, "exec",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      apptainer_image,
      "busco",
      "-i", input_fa,
      "-l", lineage,
      "-m", mode,
      "-o", basename(out_dir),
      "--out_path", dirname(out_dir),
      "--cpu", as.character(threads),
      "--download_path", "/work/.busco_downloads"
    )

    if (isTRUE(offline)) {
      cmd <- c(cmd, "--offline")
    }

    return(cmd)
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cmd_str <- sprintf("==> %s %s", exe, paste(shQuote(args), collapse = " "))
  cat(cmd_str, "\n", file = log_file, append = TRUE)
  status <- system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
  status
}

# Input check
if (!dir_exists(indir)) stop("Input FASTA directory not found: ", indir, " (Run 02_download_genomes.R first.)")

acc_dirs <- list.dirs(indir, recursive = FALSE, full.names = TRUE)
acc_dirs <- acc_dirs[dir.exists(acc_dirs) & grepl("^GCA_|^GCF_", basename(acc_dirs))]
if (length(acc_dirs) == 0) stop("No accession directories found in: ", indir)

fa_patterns <- c("\\.fna(\\.gz)?$", "\\.fa(\\.gz)?$", "\\.fasta(\\.gz)?$")
list_fastas <- function(d) {
  files <- unlist(lapply(fa_patterns, function(pt) list.files(d, pattern = pt, full.names = TRUE, ignore.case = TRUE)),
                  use.names = FALSE)
  unique(files)
}

# Log header
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
cat(sprintf("[%s] Engine: %s | Image: %s | Lineage: %s | Mode: %s | Threads: %d\n",
            stamp, engine, image, lineage, mode, threads),
    file = logf, append = TRUE)

download_cache <- p(".busco_downloads")
ensure_dir(download_cache)

# Dataset gating in array mode: let task 1 populate the dataset; others wait
lineage_dir <- p(download_cache, "lineages", lineage)

# In array mode, have task 1 prefetch the lineage dataset once; others wait
prefetch_lineage <- function() {
  cmd <- if (engine == "docker") {
    base <- c("docker", "run", "--rm",
              "-v", paste0(repo_root, ":/work"),
              "-w", "/work")
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    uidgid <- safe_uid_gid()
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)

    c(base,
      image,
      "busco",
      "--download", lineage,
      "--download_path", "/work/.busco_downloads")
  } else {
    if (is.na(apptainer_exe)) stop("Apptainer/Singularity not found on PATH.")
    c(apptainer_exe, "exec",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      apptainer_image,
      "busco",
      "--download", lineage,
      "--download_path", "/work/.busco_downloads")
  }

  cat(sprintf("Prefetching BUSCO dataset '%s' into %s\n", lineage, download_cache),
      file = logf, append = TRUE)
  st <- run_cmd(cmd, logf)
  if (!is.numeric(st) || st != 0) {
    stop("BUSCO dataset prefetch failed (status ", as.character(st), "). Check log: ", logf)
  }
}

if (isTRUE(offline)) {
  if (array_mode) {
    idx <- suppressWarnings(as.integer(slurm_task_id))

    if (!dir.exists(lineage_dir) && !is.na(idx) && idx == 1) {
      prefetch_lineage()
    }

    if (!dir.exists(lineage_dir) && !is.na(idx) && idx != 1) {
      cat(sprintf("Waiting for BUSCO lineage dataset to appear at: %s\n", lineage_dir),
          file = logf, append = TRUE)
      wait_for_dir(lineage_dir, seconds = WAIT_LINEAGE_SEC, poll = max(10L, WAIT_POLL_SEC),
                   what = "BUSCO lineage dataset")
    }
  } else {
    # Non-array mode: prefetch once if missing, then proceed offline
    if (!dir.exists(lineage_dir)) prefetch_lineage()
  }

  if (!dir.exists(lineage_dir)) {
    stop("Offline mode requested but lineage dataset directory not found: ", lineage_dir)
  }
}

n_planned <- 0L
n_skipped <- 0L
n_done    <- 0L

# Build a stable manifest of FASTA files (one per task in array mode)
manifest <- p(outroot, "busco_manifest.txt")

write_manifest <- function(acc_dirs, manifest_path) {
  fas_all <- c()
  for (accdir in acc_dirs) {
    fas <- list_fastas(accdir)
    if (length(fas)) fas_all <- c(fas_all, fas)
  }
  fas_all <- sort(unique(fas_all))
  writeLines(fas_all, con = manifest_path, sep = "\n")
  fas_all
}

# Manifest gating for array mode: let task 1 create it; others wait (with timeout)
if (!file.exists(manifest) && array_mode) {
  idx <- suppressWarnings(as.integer(slurm_task_id))
  if (!is.na(idx) && idx != 1) {
    cat(sprintf("Waiting for manifest created by task 1: %s\n", manifest),
        file = logf, append = TRUE)
    wait_for_file(manifest, seconds = WAIT_MANIFEST_SEC, poll = WAIT_POLL_SEC, what = "BUSCO manifest")
  }
}

# Create/read manifest
if (!file.exists(manifest)) {
  cat(sprintf("Manifest not found; creating: %s\n", manifest), file = logf, append = TRUE)
  fas_all <- write_manifest(acc_dirs, manifest)
} else {
  fas_all <- readLines(manifest, warn = FALSE)
  fas_all <- fas_all[nzchar(fas_all)]
}

if (length(fas_all) == 0) stop("No FASTA files found for BUSCO manifest: ", manifest)

# Select FASTA(s) for this task
if (array_mode) {
  idx <- suppressWarnings(as.integer(slurm_task_id))
  if (is.na(idx) || idx < 1 || idx > length(fas_all)) {
    stop("SLURM_ARRAY_TASK_ID out of range: ", slurm_task_id, " (1..", length(fas_all), ")")
  }
  fas_to_process <- fas_all[idx]
} else {
  fas_to_process <- fas_all
}

# Simple loop to chew through all the genomes to be BUSCO analyzed
for (fa in fas_to_process) {

  acc <- basename(dirname(fa))  # data/genomes/fasta/<ACC>/<file>
  genome_base <- file_path_sans_ext(basename(fa))
  genome_base <- sub("\\.gz$", "", genome_base, ignore.case = TRUE)

  out_dir  <- p(outroot, acc, genome_base)
  run_name <- basename(out_dir)

  expected_txt  <- p(out_dir, paste0("short_summary.specific.", lineage, ".", run_name, ".txt"))
  expected_json <- p(out_dir, paste0("short_summary.specific.", lineage, ".", run_name, ".json"))

  if (!force && (file_exists(expected_txt) || file_exists(expected_json))) {
    n_skipped <- n_skipped + 1L
    cat(sprintf("Skipping existing BUSCO: %s (summary detected)\n", expected_txt),
        file = logf, append = TRUE)
    next
  }

  if (isTRUE(force) && dir_exists(out_dir)) {
    cat(sprintf("Force overwrite: removing existing out_dir: %s\n", out_dir),
        file = logf, append = TRUE)
    unlink(out_dir, recursive = TRUE, force = TRUE)
  }

  ensure_dir(dirname(out_dir))
  n_planned <- n_planned + 1L

  cmd <- build_cmd(engine, image, repo_root, fa, lineage, mode, threads, out_dir)

  if (isTRUE(force)) cmd <- c(cmd, "--force")

  status <- run_cmd(cmd, logf)

  if (!is.numeric(status) || status != 0) {
    cat(sprintf("BUSCO failed for %s (status %s)\n", fa, as.character(status)),
        file = logf, append = TRUE)
  } else {
    n_done <- n_done + 1L
  }
}

cat(sprintf("BUSCO complete. Planned: %d | Done: %d | Skipped(existing): %d\n", n_planned, n_done, n_skipped))
cat(sprintf("BUSCO complete. Planned: %d | Done: %d | Skipped(existing): %d\n", n_planned, n_done, n_skipped),
    file = logf, append = TRUE)
cat("Genome completeness estimates saved. Proceed to Bakta genome annotation.\n")
