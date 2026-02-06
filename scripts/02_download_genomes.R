# 02_download_genomes.R
# Purpose:
# By using the `data/processed/prochloro_light_accessions.txt` accession list created
# by the script `01_fetch_and_filter_metadata.R`, we can download all the genomes
# with connected metadata from NCBI using the NCBI Datasets CLI. This script calls
# a Docker or Apptainer container to run Datasets without installation. However,
# it does REQUIRE you have Docker or Apptainer available on your system PATH.
# This script also unzips and organizes the downloaded FASTA sequences for analysis.
#
# This script will produce 1) the downloaded genome data, and 2) a download log.
#
# Note:
# Docker OR Apptainer must be available on system PATH.

suppressPackageStartupMessages({
  library(jsonlite)
})

# User-configurable settings
engine      <- "auto"                          # "auto", "docker", or "apptainer"
image       <- "staphb/ncbi-datasets:latest"   # container image for NCBI Datasets CLI
include_set <- "genome,seq-report"             # e.g., add "protein,gff3" if needed
accessions  <- "data/processed/prochloro_light_accessions.txt"
outdir      <- "data/genomes"
organize    <- TRUE                            # Organize FASTA directories per accession

# Define paths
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

logdir   <- p(outdir, "logs")
pkgdir   <- p(outdir, "raw_packages")
unzipdir <- p(outdir, "unpacked")
fastadir <- p(outdir, "fasta")
ensure_dir(outdir); ensure_dir(logdir); ensure_dir(pkgdir); ensure_dir(unzipdir); ensure_dir(fastadir)

stamp  <- format(Sys.time(), "%Y%m%d_%H%M%S")
outzip <- p(pkgdir, "ncbi_datasets_latest.zip")
logf   <- p(logdir, "datasets_download.log")


# Basic file checks
if (!file_exists(accessions)) stop("Accessions file not found: ", accessions, ". Please run `01_fetch_and_filter_metadata.R`")
if (length(readLines(accessions, warn = FALSE)) == 0) stop("Accessions file is empty: ", accessions, "Did `01_fetch_and_filter_metadata.R` complete successfully?")


# Which OS are we running? If Linux, flag
`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x
is_linux <- function() {
  tolower(Sys.info()[["sysname"]] %||% "") == "linux"
}

# Wacky Apple Silicon or other processor?
host_arch <- tolower(Sys.info()[["machine"]])
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

safe_uid_gid <- function() {
  # Use -u only on Linux when functions exist
  if (!is_linux()) return(NULL)
  has_uid <- exists("Sys.getuid") && is.function(Sys.getuid)
  has_gid <- exists("Sys.getgid") && is.function(Sys.getgid)
  if (!has_uid || !has_gid) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

# Which container software are we using? Try to auto-detect or the user can pick
detect_engine <- function(choice = c("auto","docker","apptainer")) {
  choice <- match.arg(choice)
  if (choice == "docker" || choice == "apptainer") return(choice)
  if (nzchar(Sys.which("docker"))) return("docker")
  if (nzchar(Sys.which("apptainer")) || nzchar(Sys.which("singularity"))) return("apptainer")
  stop("No container engine found on PATH (Docker or Apptainer).")
}


# Engine detection
engine <- detect_engine(engine)

# Helper to map host path into container-visible path
containerize_path <- function(path, engine) {
  # When using Apptainer, we mounted the repo at /work
  # So refer to files with /work/<relative> to avoid CWD ambiguity
  if (engine == "apptainer") {
    # If already absolute under /work, keep; else prefix with /work/
    if (grepl("^/work(/|$)", path)) return(path)
    return(file.path("/work", path))
  }
  path
}

# Build and run container command
build_cmd <- function(engine, image, repo_root, accessions, include_set, outzip) {
  uidgid <- safe_uid_gid()
  if (engine == "docker") {
    base <- c("docker", "run", "--rm",
              "-v", paste0(repo_root, ":/work"),
              "-w", "/work")
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    # Add -u only when meaningful (Linux platforms)
    if (!is.null(uidgid)) base <- c(base, "-u", uidgid)
    
    c(base,
      image,
      "datasets", "download", "genome", "accession",
      "--inputfile", accessions,
      "--include", include_set,
      "--no-progressbar",
      "--filename", outzip)
  } else {
    c("apptainer", "exec",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      paste0("docker://", image),
      "datasets", "download", "genome", "accession",
      "--inputfile", containerize_path(accessions, engine),
      "--include", include_set,
      "--no-progressbar",
      "--filename", containerize_path(outzip, engine))
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cat(sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")), file = log_file, append = TRUE)
  status <- system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
  status
}

cmd <- build_cmd(engine, image, repo_root, accessions, include_set, outzip)

# If we already downloaded stuff, no need to do it again
if (file_exists(outzip)) {
  cat("ZIP already exists, skipping download: ", outzip, "\n")
  cat("ZIP already exists, skipping download: ", outzip, "\n", file = logf, append = TRUE)
} else {
  cat("Engine: ", engine, "\n")
  cat("Image : ", image, "\n")
  cat("Include: ", include_set, "\n")
  cat("Output : ", outzip, "\n")
  status <- run_cmd(cmd, logf)
  if (!is.numeric(status) || status != 0 || !file_exists(outzip)) {
    stop("NCBI Datasets download failed. Check the log: ", logf)
  }
}

# NCBI Datasets dumps everything in a ZIP archive, so unzip for use
target_dir <- p(unzipdir, "ncbi_datasets_latest")
if (!dir_exists(target_dir)) {
  dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  cat("Unzipping to: ", target_dir, "\n")
  utils::unzip(zipfile = outzip, exdir = target_dir)
} else {
  cat("Genome data files already unzipped: ", target_dir, "\n")
}

# Organize FASTAs per accession (can be disabled with `organize = FALSE`)
list_immediate_dirs <- function(path) {
  all <- list.dirs(path, recursive = FALSE, full.names = TRUE)
  all[dir.exists(all)]
}

organize_summary <- list()
if (isTRUE(organize)) {
  data_root <- p(target_dir, "ncbi_dataset", "data")
  if (!dir_exists(data_root)) {
    warning("Expected directory not found: ", data_root)
  } else {
    acc_dirs <- list_immediate_dirs(data_root)
    acc_dirs <- acc_dirs[grepl("^GCA_|^GCF_", basename(acc_dirs))]

    copied_counts <- list()
    missing_counts <- list()

    safe_copy <- function(files, dest) {
      n <- 0L
      for (f in files) {
        tgt <- p(dest, basename(f))
        if (!file_exists(tgt)) {
          ok <- file.copy(f, tgt, overwrite = FALSE)
          if (isTRUE(ok)) n <- n + 1L
        }
      }
      n
    }

    for (accdir in acc_dirs) {
      acc  <- basename(accdir)
      dest <- p(fastadir, acc)
      ensure_dir(dest)

      fna  <- list.files(accdir, pattern = "\\.fna(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
      faa  <- list.files(accdir, pattern = "\\.faa(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
      rep  <- list.files(accdir, pattern = "assembly_report\\.txt$", full.names = TRUE, ignore.case = TRUE)
      gbff <- list.files(accdir, pattern = "\\.gbff(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
      gff3 <- list.files(accdir, pattern = "\\.gff3(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)

      n_fna  <- safe_copy(fna,  dest)
      n_faa  <- safe_copy(faa,  dest)
      n_rep  <- safe_copy(rep,  dest)
      n_gbff <- safe_copy(gbff, dest)
      n_gff3 <- safe_copy(gff3, dest)

      copied_counts[[acc]] <- list(fna = n_fna, faa = n_faa, assembly_report = n_rep, gbff = n_gbff, gff3 = n_gff3)

      missing <- c()
      if (length(fna) == 0) missing <- c(missing, "fna")
      if (length(rep) == 0) missing <- c(missing, "assembly_report")
      if (length(missing) > 0) missing_counts[[acc]] <- missing
    }

    organize_summary <- list(
      n_accessions_found = length(acc_dirs),
      copied_counts = copied_counts,
      missing_counts = missing_counts
    )
  }
}

# Summary/log of downloads
summary_list <- list(
  engine = engine,
  image = image,
  include = include_set,
  accessions_file = accessions,
  output_zip = outzip,
  unzip_target = target_dir,
  fasta_root = fastadir,
  organize = organize,
  organize_summary = organize_summary,
  log_file = logf,
  timestamp = stamp
)

writeLines(jsonlite::toJSON(summary_list, pretty = TRUE, auto_unbox = TRUE),
           p(outdir, "datasets_download_summary.json"))

cat("Download and organization complete. Proceed to BUSCO classification.\n")