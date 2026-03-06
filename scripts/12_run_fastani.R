# 12_run_fastani.R
# Purpose:
# Run FastANI (many-to-many) inside Docker or Apptainer/Singularity against all .fna
# genomes found under data/bakta/GCA_*/*/*.fna. Produces a pairwise TSV ready for
# downstream plotting.
#
# Requirements:
# - Docker OR Apptainer/Singularity available on PATH.
# - Container image: staphb/fastani:1.34-rgdv2
#
# Output:
# - data/fastani/genome_list.txt
# - data/fastani/fastani_pairs.tsv
# - data/fastani/logs/fastani_run.log
# - data/fastani/fastani_run_summary.json

suppressPackageStartupMessages({
  library(jsonlite)
  library(here)
})

# User-configurable settings
engine      <- "auto"                            # "auto", "docker", or "apptainer"
image       <- "staphb/fastani:1.34-rgdv2"    # container image
fna_glob    <- "data/bakta/GCA_*/*/*.fna"       # path pattern to find genomes
outdir      <- "data/fastani"
threads     <- 8
force       <- FALSE                             # re-run even if outputs exist?

# Set repo paths via here()
p <- function(...) here::here(...)

# Paths/utilities
dir_exists <- function(path) { out <- dir.exists(path); out[is.na(out)] <- FALSE; out }
file_exists <- function(path) { out <- file.exists(path); out[is.na(out)] <- FALSE; out }
ensure_dir <- function(path) { if (!dir_exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE); invisible(path) }
`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x
is_linux <- function() tolower(Sys.info()[["sysname"]] %||% "") == "linux"

# Apple Silicon -> pin linux/amd64
host_arch <- tolower(Sys.info()[["machine"]] %||% "")
docker_platform <- if (grepl("arm64|aarch64", host_arch)) "linux/amd64" else NULL

safe_uid_gid <- function() {
  if (!is_linux()) return(NULL)
  has_uid <- exists("Sys.getuid") && is.function(Sys.getuid)
  has_gid <- exists("Sys.getgid") && is.function(Sys.getgid)
  if (!has_uid || !has_gid) return(NULL)
  sprintf("%s:%s", Sys.getuid(), Sys.getgid())
}

# Prefer apptainer if present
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
  stop("No container engine found on PATH (Docker or Apptainer/Singularity).")
}

engine <- detect_engine(engine)

# User must define an integer for threads
threads <- threads %||% NA_integer_
if (is.character(threads)) {
  threads <- suppressWarnings(as.integer(threads))
}
if (is.na(threads) || threads < 1) {
  stop("Invalid thread count. Please set `threads` to a positive integer.")
}
t_n <- threads

# Output locations
ensure_dir(p(outdir)); ensure_dir(p(outdir, "logs"))
stamp         <- format(Sys.time(), "%Y%m%d_%H%M%S")
list_file     <- p(outdir, "genome_list.txt")
out_pairs_tsv <- p(outdir, "fastani_pairs.tsv")
logf          <- p(outdir, "logs", "fastani_run.log")

# Find genomes
fna_files <- Sys.glob(p(fna_glob))
fna_files <- fna_files[file.exists(fna_files)]
if (length(fna_files) < 2L) {
  stop("Found fewer than 2 genome FASTA files with pattern: ", fna_glob,
       "\nAt least 2 are required for many-to-many FastANI.")
}

# Write list file (container-visible paths under /work/...)
norm <- function(x) normalizePath(x, winslash = "/", mustWork = TRUE)
repo_root <- here::here()
repo_root_norm <- norm(repo_root)

rel_paths <- sub(paste0("^", gsub("([.^$|()*+?{}\\[\\]\\\\])", "\\\\\\1", repo_root_norm), "/"),
                 "", norm(fna_files))
container_paths <- file.path("/work", rel_paths)
writeLines(container_paths, con = list_file)

# Build container command
build_cmd <- function(engine, image, repo_root, list_file, out_pairs_tsv, threads) {
  uidgid <- safe_uid_gid()
  if (engine == "docker") {
    base <- c("docker", "run", "--rm",
              "-v", paste0(repo_root, ":/work"),
              "-w", "/work")
    if (!is.null(docker_platform)) base <- c(base, "--platform", docker_platform)
    if (!is.null(uidgid))          base <- c(base, "-u", uidgid)
    c(base,
      image,
      "fastANI",
      "--ql", file.path("/work", list_file),
      "--rl", file.path("/work", list_file),
      "-o",  file.path("/work", out_pairs_tsv),
      "-t",  as.character(threads))
  } else {
    if (is.na(apptainer_exe)) stop("Apptainer/Singularity not found on PATH.")
    c(apptainer_exe, "exec",
      "--bind", paste0(repo_root, ":/work"),
      "--pwd", "/work",
      paste0("docker://", image),
      "fastANI",
      "--ql", file.path("/work", list_file),
      "--rl", file.path("/work", list_file),
      "-o",  file.path("/work", out_pairs_tsv),
      "-t",  as.character(threads))
  }
}

run_cmd <- function(cmd_vec, log_file) {
  exe  <- cmd_vec[1]
  args <- cmd_vec[-1]
  cat(sprintf("==> %s %s\n", exe, paste(shQuote(args), collapse = " ")),
      file = log_file, append = TRUE)
  status <- system2(exe, args = args, stdout = log_file, stderr = log_file, wait = TRUE)
  status
}

cmd <- build_cmd(engine, image, repo_root, list_file, out_pairs_tsv, t_n)

# Skip if exists unless forced
if (file_exists(out_pairs_tsv) && isFALSE(force)) {
  cat("Output exists; skipping FastANI run (set force <- TRUE to re-run): ", out_pairs_tsv, "\n")
  cat("Skipping: output exists: ", out_pairs_tsv, "\n", file = logf, append = TRUE)
} else {
  cat("Engine : ", engine, "\n", sep = "")
  cat("Image  : ", image, "\n", sep = "")
  cat("Threads: ", t_n, "\n", sep = "")
  cat("List   : ", list_file, " (", length(fna_files), " genomes)\n", sep = "")
  cat("Output : ", out_pairs_tsv, "\n", sep = "")
  status <- run_cmd(cmd, logf)
  if (!is.numeric(status) || status != 0 || !file_exists(out_pairs_tsv)) {
    stop("FastANI run failed. Check the log: ", logf)
  }
}

# Summarize results
n_lines <- if (file_exists(out_pairs_tsv)) length(readLines(out_pairs_tsv, warn = FALSE)) else 0L

summary_list <- list(
  engine      = engine,
  image       = image,
  threads     = t_n,
  genome_list = list_file,
  n_genomes   = length(fna_files),
  output_tsv  = out_pairs_tsv,
  n_pairs     = n_lines,
  log_file    = logf,
  timestamp   = stamp
)

writeLines(jsonlite::toJSON(summary_list, pretty = TRUE, auto_unbox = TRUE),
           p(outdir, "fastani_run_summary.json"))

cat("FastANI many-to-many complete. TSV at: ", out_pairs_tsv, "\n", sep = "")