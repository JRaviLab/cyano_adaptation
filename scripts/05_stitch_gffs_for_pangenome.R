# 05_stitch_gffs_for_pangenome.R
# Purpose:
# PanTA and other pangenome generation software tend to prefer running with the
# older style of GFF files, where the GFF annotations and genomic FASTA sequence
# are both included. This script stitches together the modern GFFs created by
# Bakta (GFF annotations only) with the genomic FASTA sequence.
#
# Input (Bakta outputs):
#   data/bakta/<accession>/<genome_base>/<genome_base>.gff3 
#   data/bakta/<accession>/<genome_base>/<genome_base>.fna  
# Output:
#   data/Stitched_GFFs/<accession>__<genome_base>.gff (GFF + FASTA)

suppressPackageStartupMessages({
  library(tools)
})

# Paths/utilities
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

# Configuration details
bakta_dir <- p("data", "bakta")
out_dir   <- p("data", "Stitched_GFFs")
log_dir   <- p(out_dir, "logs")

# Concurrent jobs for multi-CPU (1 = sequential)
n_jobs <- suppressWarnings(as.integer(Sys.getenv("N_JOBS", unset = "4")))
if (is.na(n_jobs) || n_jobs < 1) n_jobs <- 1L

# Output extension "gff"
out_ext <- Sys.getenv("OUT_EXT", unset = "gff")

# Check/create output + log directories
ensure_dir(out_dir)
ensure_dir(log_dir)

# Logs!
copied_log   <- p(log_dir, "stitched.tsv")
missing_log  <- p(log_dir, "missing_pairs.tsv")
summary_log  <- p(log_dir, "summary.txt")
manifest_tsv <- p(out_dir, "stitched_manifest.tsv")

# Write headers
writeLines("accession\tgenome_base\tgff3\tfna\toutput", con = copied_log)
writeLines("accession\tgenome_base\treason", con = missing_log)

# Copy text file to an open connection to reduce the memory burden
open_text_con <- function(path, mode = "r") {
  file(path, open = mode)
}

copy_text_file <- function(src, out_con, chunk_n = 10000L) {
  in_con <- open_text_con(src, mode = "r")
  on.exit(close(in_con), add = TRUE)
  repeat {
    x <- readLines(in_con, n = chunk_n, warn = FALSE)
    if (length(x) == 0) break
    writeLines(x, out_con, sep = "\n")
  }
  invisible(TRUE)
}

# Expected layout: data/bakta/<accession>/<genome_base>/<genome_base>.fna
find_bakta_fna <- function(gff_path) {
  d <- dirname(gff_path)
  genome_base <- basename(d)

  fna_path <- p(d, paste0(genome_base, ".fna"))

  if (file_exists(fna_path) && file.info(fna_path)$size > 0) {
    return(list(ok = TRUE, path = fna_path, reason = NA_character_))
  }

  list(ok = FALSE, path = NA_character_, reason = "MISSING_FNA")
}

# Stitch one Bakta GFF3 path
stitch_one <- function(gff_path) {
  # Expect: data/bakta/<acc>/<genome_base>/<genome_base>.gff3
  genome_base <- basename(dirname(gff_path))
  acc <- basename(dirname(dirname(gff_path)))
  bakta_subdir <- dirname(gff_path)

  # Find FASTA in the same Bakta directory (Bakta-used input)
  fna_res <- find_bakta_fna(gff_path)
  if (!isTRUE(fna_res$ok)) {
    return(list(ok = FALSE, acc = acc, genome_base = genome_base,
                reason = fna_res$reason,
                gff3 = basename(gff_path), fna = NA_character_, out = NA_character_,
                bakta_dir = normalizePath(bakta_subdir, winslash = "/", mustWork = TRUE)))
  }
  fna_path <- fna_res$path

  # Output uses accession__genome_base to avoid collisions
  out_name <- paste0(acc, "__", genome_base, ".", out_ext)
  out <- p(out_dir, out_name)
  tmp <- paste0(out, ".tmp.", Sys.getpid())

  if (!file.exists(gff_path) || file.info(gff_path)$size == 0) {
    return(list(ok = FALSE, acc = acc, genome_base = genome_base, reason = "MISSING_GFF3",
                gff3 = basename(gff_path), fna = basename(fna_path), out = basename(out),
                bakta_dir = normalizePath(bakta_subdir, winslash = "/", mustWork = TRUE)))
  }
  if (!file.exists(fna_path) || file.info(fna_path)$size == 0) {
    return(list(ok = FALSE, acc = acc, genome_base = genome_base, reason = "MISSING_FNA",
                gff3 = basename(gff_path), fna = basename(fna_path), out = basename(out),
                bakta_dir = normalizePath(bakta_subdir, winslash = "/", mustWork = TRUE)))
  }

  out_con <- file(tmp, open = "w")
  on.exit({
    try(close(out_con), silent = TRUE)
    if (file.exists(tmp)) unlink(tmp)
  }, add = TRUE)

  # Copy GFF lines up to (but not including) any existing ##FASTA block
  ### This failsafe is really just if you're using genomes annotated by another process
  gff_con <- open_text_con(gff_path, mode = "r")
  on.exit(close(gff_con), add = TRUE)

  repeat {
    lines <- readLines(gff_con, n = 10000L, warn = FALSE)
    if (length(lines) == 0) break

    fasta_idx <- which(lines == "##FASTA")
    if (length(fasta_idx) > 0) {
      cut <- fasta_idx[1] - 1
      if (cut > 0) writeLines(lines[seq_len(cut)], out_con, sep = "\n")
      break
    } else {
      writeLines(lines, out_con, sep = "\n")
    }
  }

  # Ensure FASTA boundary
  writeLines("##FASTA", out_con)

  # Append FASTA (exact file used alongside Bakta output)
  copy_text_file(fna_path, out_con)

  close(out_con)
  out_con <- NULL

  # Move into place atomically
  ok_move <- file.rename(tmp, out)
  if (!isTRUE(ok_move) || !file.exists(out) || file.info(out)$size == 0) {
    return(list(ok = FALSE, acc = acc, genome_base = genome_base, reason = "RENAME_FAILED",
          gff3 = basename(gff_path), fna = basename(fna_path), out = basename(out),
          bakta_dir = normalizePath(bakta_subdir, winslash = "/", mustWork = TRUE)))
  }

    list(
        ok = TRUE,
        acc = acc,
        genome_base = genome_base,
        reason = NA_character_,
        gff3 = basename(gff_path),
        fna  = basename(fna_path),
        out  = basename(out),
        gff3_path = gff_path,
        fna_path  = fna_path,
        out_path  = out,
        bakta_dir = bakta_subdir
      )
}


# Find Bakta gff3 files recursively under data/bakta
gff_files <- list.files(bakta_dir, pattern = "_genomic\\.gff3$", full.names = TRUE, recursive = TRUE)

total <- length(gff_files)
cat(sprintf("Finding Bakta GFF3s in %s\n", bakta_dir))
cat(sprintf("Found %d candidate Bakta GFF3 files\n", total))

if (total == 0) {
  cat(sprintf("Double check your input directory! No .gff3 files found under %s.\n", bakta_dir))
  quit(save = "no", status = 0)
}

# Run (parallel if possible)
results <- NULL
if (.Platform$OS.type == "unix" && n_jobs > 1) {
  results <- parallel::mclapply(gff_files, stitch_one, mc.cores = n_jobs)
} else {
  results <- lapply(gff_files, stitch_one)
}

# Judge results and write logs
ok_res  <- Filter(function(x) isTRUE(x$ok), results)
bad_res <- Filter(function(x) !isTRUE(x$ok), results)

if (length(ok_res)) {
  ok_lines <- vapply(ok_res, function(r) {
    paste(r$acc, r$genome_base, r$gff3, r$fna, r$out, sep = "\t")
  }, character(1))
  cat(paste(ok_lines, collapse = "\n"), "\n", file = copied_log, append = TRUE, sep = "")
}

if (length(bad_res)) {
  bad_lines <- vapply(bad_res, function(r) {
    paste(r$acc, r$genome_base, r$reason, sep = "\t")
  }, character(1))
  cat(paste(bad_lines, collapse = "\n"), "\n", file = missing_log, append = TRUE, sep = "")
}

copied_count  <- length(ok_res)
missing_count <- length(bad_res)

# Write a manifest for downstream scripts
if (length(ok_res)) {
  manifest_lines <- c("accession\tgenome_base\tbakta_dir\tgff3_path\tfna_path\tstitched_gff_path")
  manifest_lines <- c(manifest_lines, vapply(ok_res, function(r) {
    paste(r$acc, r$genome_base, r$bakta_dir, r$gff3_path, r$fna_path, r$out_path, sep = "\t")
  }, character(1)))
  writeLines(manifest_lines, con = manifest_tsv)
} else {
  writeLines("accession\tgenome_base\tbakta_dir\tgff3_path\tfna_path\tstitched_gff_path", con = manifest_tsv)
}

# Summary
summary_txt <- c(
  "GFF stitching completed.",
  paste0("  Bakta dir:  ", bakta_dir),
  paste0("  Output dir: ", out_dir),
  paste0("  Stitched:   ", copied_count),
  paste0("  Missing:    ", missing_count),
  "  Logs:",
  paste0("    - ", copied_log),
  paste0("    - ", missing_log),
  paste0("  Please continue to 06_pangenome_data_prep.R")
)
writeLines(summary_txt, con = summary_log)
cat(paste(summary_txt, collapse = "\n"), "\n")