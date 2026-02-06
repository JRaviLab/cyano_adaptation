# 04_run_bakta.R
# Purpose:
# Run Bakta annotations on all genomes organized by `02_download_genomes.R`,
# using Docker or Apptainer. Outputs are organized per accession and genome basename,
# matching the BUSCO outputs from `03_run_busco.R`.
#
# This script runs sequentially by default, but will automatically switch to
# Slurm array mode when SLURM_ARRAY_TASK_ID is set (one genome per task). We 
# provide a template Slurm batch script to run this as an array job on a cluster,
# but any job will need be to tailored to your specific HPC setup before running.
#
# It will produce 1) full Bakta outputs per genome, including .gff3 files needed
# for pangenome construction, and 2) simple logs per run.
#
# Notes:
# Docker OR Apptainer must be available on system PATH.
# The Bakta database is required for annotation. Download it from:
# https://zenodo.org/records/14916843/files/db.tar.xz

suppressPackageStartupMessages({
  library(tools)
})

# User-configurable settings
engine     <- "auto"                              # "auto", "docker", or "apptainer"
image      <- "oschwengers/bakta:v1.11.4"
indir      <- "data/genomes/fasta"                # From 02_download_genomes.R
outroot    <- "data/bakta"
threads    <- 8
genus      <- "Prochlorococcus"
species    <- "marinus"
force      <- FALSE                               # Force run and overwrite if TRUE
extra_args <- c("--compliant", "--verbose")       # Add "--debug" if you want very verbose logs

# Paths/utilities
# Wherever the script is invoked from, set repo root as wd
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
is_linux <- function() tolower(Sys.info()[["sysname"]] %||% "") == "linux"

# Apple Silicon note:
## Pin linux/amd64 on arm64 hosts so Docker images run consistently.
host_arch <- tolower(Sys.info()[["machine"]] %||% "")
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

safe_uid_gid <- function() {
  if (!is_linux()) return(NULL)
  has_uid <- exists("Sys.getuid") && is.function(Sys.getuid)
  has_gid <- exists("Sys.getgid") && is.function(Sys.getgid)
  if (!has_uid || !has_gid) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

detect_engine <- function(choice = c("auto","docker","apptainer")) {
  choice <- match.arg(choice)
  if (choice == "docker" || choice == "apptainer") return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer).")
}

engine <- detect_engine(engine)

# Slurm array mode (one genome per task)
slurm_task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")
slurm_job_id  <- Sys.getenv("SLURM_ARRAY_JOB_ID", unset = "")
array_mode    <- nzchar(slurm_task_id)

# In array mode, use allocated CPUs for Bakta threads
slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = NA)))
if (array_mode && !is.na(slurm_cpus) && slurm_cpus > 0) {
  threads <- slurm_cpus
}

# Logs
logdir <- p(outroot, "logs")
ensure_dir(outroot); ensure_dir(logdir)
if (array_mode) {
  logf <- p(logdir, sprintf("bakta_run_%s_%s.log", slurm_job_id, slurm_task_id))
} else {
  logf <- p(logdir, "bakta_run.log")
}

# Bakta database setup
bakta_db_dir <- file.path("inst", "extdata", "bakta_db")
ensure_dir(bakta_db_dir)

db_type       <- "full"  # or "light"
zenodo_record <- "14916843"
db_tar        <- if (db_type == "light") "db-light.tar.xz" else "db.tar.xz"
db_url        <- sprintf("https://zenodo.org/records/%s/files/%s", zenodo_record, db_tar)
expected_db_path <- file.path(bakta_db_dir, if (db_type == "light") "db-light" else "db")

download_big <- function(url, dest, tries = 30L, sleep_sec = 60L) {
  if (file.exists(dest)) {
    cat("Found existing partial download: ", dest, "\n", sep = "", file = logf, append = TRUE)
  }
  
  if (nzchar(Sys.which("curl"))) {
    for (i in seq_len(tries)) {
      if (i > 1L) cat(sprintf("Retry %d/%d after %ds...\n", i, tries, sleep_sec), file = logf, append = TRUE)
      
      args <- c(
        "-L", "-C", "-",
        "--retry", "10", "--retry-delay", "30",
        "--fail",
        "--connect-timeout", "30", "--max-time", "0",
        "-o", dest, url
      )
      
      status <- system2("curl", args = args)
      
      if (is.numeric(status) && status == 0) return(invisible(TRUE))
      
      if (is.numeric(status) && status == 18) {
        Sys.sleep(sleep_sec)
        next
      }
      
      stop("curl download failed (exit ", as.character(status), "): ", url)
    }
    
    stop("curl download did not complete after ", tries, " attempts: ", url)
  }
  
  if (nzchar(Sys.which("wget"))) {
    for (i in seq_len(tries)) {
      if (i > 1L) cat(sprintf("Retry %d/%d after %ds...\n", i, tries, sleep_sec), file = logf, append = TRUE)
      args <- c("-c", "-O", dest, url)
      status <- system2("wget", args = args)
      if (is.numeric(status) && status == 0) return(invisible(TRUE))
      Sys.sleep(sleep_sec)
    }
    stop("wget download did not complete after ", tries, " attempts: ", url)
  }
  
  options(timeout = 3600)
  utils::download.file(url, destfile = dest, mode = "wb", method = "libcurl")
  invisible(TRUE)
}

# In array mode, let task 1 download DB while other tasks wait
if (!dir.exists(expected_db_path) && array_mode) {
  idx <- suppressWarnings(as.integer(slurm_task_id))
  if (!is.na(idx) && idx != 1) {
    cat("Waiting for Bakta DB to be prepared by task 1...\n", file = logf, append = TRUE)
    while (!dir.exists(expected_db_path)) Sys.sleep(60)
  }
}

if (!dir.exists(expected_db_path)) {
  cat("Bakta DB not found at ", expected_db_path, "\n", sep = "", file = logf, append = TRUE)
  cat("Downloading from: ", db_url, "\n", sep = "", file = logf, append = TRUE)
  
  destfile <- file.path(bakta_db_dir, db_tar)
  
  download_big(db_url, destfile)
  
  cat("Extracting Bakta DB...\n", file = logf, append = TRUE)
  status <- system2("tar", args = c("-xJf", destfile, "-C", bakta_db_dir))
  if (!is.numeric(status) || status != 0) {
    stop("Failed to extract DB archive: ", destfile)
  }
  
  unlink(destfile)
  
  if (!dir.exists(expected_db_path)) {
    stop("Extraction completed but DB directory not found at: ", expected_db_path)
  }
  
  cat("Bakta DB ready at: ", expected_db_path, "\n", sep = "", file = logf, append = TRUE)
}

bakta_db <- normalizePath(expected_db_path, winslash = "/", mustWork = TRUE)
if (!dir_exists(bakta_db)) stop("Bakta DB path not found: ", bakta_db)

# Input check
if (!dir_exists(indir)) stop("Input FASTA directory not found: ", indir, " (Run 02_download_genomes.R first.)")

fa_patterns <- c("\\.fna(\\.gz)?$", "\\.fa(\\.gz)?$", "\\.fasta(\\.gz)?$")
list_fastas <- function(d) unique(unlist(lapply(fa_patterns, function(pt)
  list.files(d, pattern = pt, full.names = TRUE, ignore.case = TRUE)
), use.names = FALSE))

acc_dirs <- list.dirs(indir, recursive = FALSE, full.names = TRUE)
acc_dirs <- acc_dirs[dir.exists(acc_dirs) & grepl("^GCA_|^GCF_", basename(acc_dirs))]
if (length(acc_dirs) == 0) stop("No accession directories found in: ", indir)

# Manifest (stable ordering)
manifest <- p(outroot, "bakta_manifest.txt")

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

# Manifest gating for array mode
if (!file.exists(manifest) && array_mode) {
  idx <- suppressWarnings(as.integer(slurm_task_id))
  if (!is.na(idx) && idx != 1) {
    cat(sprintf("Waiting for manifest created by task 1: %s\n", manifest), file = logf, append = TRUE)
    while (!file.exists(manifest)) Sys.sleep(10)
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

if (length(fas_all) == 0) stop("No FASTA files found for Bakta manifest: ", manifest)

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

# Per-task temp directory (helps on HPC; harmless on desktop)
if (array_mode) {
  tmp_host <- p(outroot, "tmp", sprintf("task_%s_%s", slurm_job_id, slurm_task_id))
} else {
  tmp_host <- p(outroot, "tmp")
}
ensure_dir(tmp_host)

# Prefer pre-converted SIF on HPC if provided
bakta_sif <- Sys.getenv("BAKTA_SIF", unset = "")
apptainer_image <- if (nzchar(bakta_sif)) bakta_sif else paste0("docker://", image)

# Build a container command for one Bakta run
build_cmd <- function(engine, image, repo_root, input_fa, out_dir,
                      bakta_db, threads, genus, species, extra_args,
                      genome_base, tmp_host, apptainer_image) {
  
  uidgid <- safe_uid_gid()
  
  input_in_container <- file.path("/work", input_fa)
  out_in_container   <- file.path("/work", out_dir)
  
  bakta_args <- c(
    "--db", "/bakta_db",
    "--genus", genus,
    "--species", species,
    "--threads", as.character(threads),
    "--tmp-dir", "/tmp",
    "--output", out_in_container,
    "--prefix", genome_base
  )
  if (length(extra_args)) bakta_args <- c(bakta_args, extra_args)
  
  tmp_bind <- paste0(file.path(repo_root, tmp_host), ":/tmp")
  
  env_kv <- c(
    "TMPDIR=/tmp",
    "TMP=/tmp",
    "TEMP=/tmp",
    "TEMPDIR=/tmp",
    "LC_ALL=C",
    "LANG=C"
  )
  
  if (engine == "docker") {
    base <- c(
      "docker", "run", "--rm",
      "-v", paste0(repo_root, ":/work"),
      "-v", paste0(bakta_db, ":/bakta_db:ro"),
      "-v", tmp_bind,
      "-w", "/work"
    )
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)
    
    for (kv in env_kv) base <- c(base, "-e", kv)
    
    c(base, image, bakta_args, input_in_container)
    
  } else {
    base <- c(
      "apptainer", "run",
      "--bind", paste0(repo_root, ":/work"),
      "--bind", paste0(bakta_db, ":/bakta_db:ro"),
      "--bind", tmp_bind,
      "--pwd", "/work"
    )
    
    for (kv in env_kv) base <- c(base, "--env", kv)
    
    c(base, apptainer_image, bakta_args, input_in_container)
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cat(sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")),
      file = log_file, append = TRUE)
  system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
}

# Log header
stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
cat(sprintf("[%s] Engine: %s - Image: %s - DB: %s - Threads: %d - Genus: %s - Species: %s\n",
            stamp, engine, image, bakta_db, threads, genus, species),
    file = logf, append = TRUE)

# Main Bakta annotation loop
n_planned <- 0L; n_skipped <- 0L; n_done <- 0L

for (fa in fas_to_process) {
  acc <- basename(dirname(fa))
  
  genome_base <- file_path_sans_ext(basename(fa))
  genome_base <- sub("\\.gz$", "", genome_base, ignore.case = TRUE)
  
  
out_dir <- p(outroot, acc, genome_base)

expected_gff3 <- p(out_dir, paste0(genome_base, ".gff3"))
if (!force && file_exists(expected_gff3)) {
  n_skipped <- n_skipped + 1L
  cat(sprintf("Skipping existing Bakta: %s\n", expected_gff3), file = logf, append = TRUE)
  next
}

# For clean reruns, delete any stale output directory.
if (dir_exists(out_dir)) {
  cat(sprintf("Removing existing Bakta out_dir prior to run: %s\n", out_dir), file = logf, append = TRUE)
  unlink(out_dir, recursive = TRUE, force = TRUE)
}

# Create only the parent dir
ensure_dir(dirname(out_dir))

  
  n_planned <- n_planned + 1L
  
  cmd <- build_cmd(
    engine, image, repo_root,
    input_fa = fa,
    out_dir  = out_dir,
    bakta_db = bakta_db,
    threads  = threads,
    genus    = genus,
    species  = species,
    extra_args = c(extra_args, if (force) "--force" else NULL),
    genome_base = genome_base,
    tmp_host = tmp_host,
    apptainer_image = apptainer_image
  )
  
  status <- run_cmd(cmd, logf)
  if (!is.numeric(status) || status != 0) {
    cat(sprintf("Bakta failed for %s (status %s)\n", fa, as.character(status)),
        file = logf, append = TRUE)
  } else {
    n_done <- n_done + 1L
  }
}

if (!array_mode) {
  msg <- sprintf("Bakta complete. Planned: %d | Done: %d | Skipped(existing): %d\n",
                 n_planned, n_done, n_skipped)
  cat(msg, file = logf, append = TRUE)
  cat(msg)  # optional console echo
} else {
  cat(sprintf("Bakta array task complete. Done: %d | Skipped(existing): %d\n",
              n_done, n_skipped),
      file = logf, append = TRUE)
}