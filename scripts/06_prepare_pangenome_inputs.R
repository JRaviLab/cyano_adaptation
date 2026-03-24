# 06_pangenome_data_prep.R
# Purpose:
# Prepare 1) pangenome input files and 2) a unified metadata table for downstream modeling.
#
# Inputs:
# Filtered metadata with ecotype and depth (script 01):
#   data/processed/prochloro_light_with_depth.tsv
# BUSCO outputs (script 03):
#   data/busco/<ACCESSION>/<GENOME_BASE>/short_summary.specific.<LINEAGE>.<GENOME_BASE>.json
#   data/busco/<ACCESSION>/<GENOME_BASE>/short_summary.specific.<LINEAGE>.<GENOME_BASE>.txt
# Stitched GFF manifest (script 05):
#   data/Stitched_GFFs/stitched_manifest.tsv
#
# Outputs:
# Unified metadata with BUSCO completeness:
#   data/processed/metadata_with_busco.tsv
# Train/test accession ID lists (BUSCO completeness thresholds):
#   data/processed/train_ids.txt
#   data/processed/test_ids.txt
# Filtered metadata subsets:
#   data/processed/filtered_metadata_training.tsv
#   data/processed/filtered_metadata_testing.tsv
# PanTA input list (stitched GFFs):
#   data/processed/combined_gff_paths.txt
#
# Notes:
#   - Train set made of more complete genomes: BUSCO >= 75
#   - Test set made of more fragmented genomes: 25 <= BUSCO < 75

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(jsonlite)
  library(here)
})

# Paths (and helpers to handle vectors of filepaths being checked)
# Set repo paths via here()
p <- function(...) here::here(...)

dir_exists <- function(path) {
  # returns logical vector; NA = FALSE
  out <- file.info(path)$isdir
  out[is.na(out)] <- FALSE
  out
}
file_exists <- function(path) {
  # returns logical vector; NA = FALSE
  out <- file.exists(path)
  out[is.na(out)] <- FALSE
  out
}
ensure_dir  <- function(path) if (!dir_exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)

processed_dir <- p("data", "processed")
busco_root    <- p("data", "busco")
stitched_dir  <- p("data", "Stitched_GFFs")
ensure_dir(processed_dir)

meta_in <- p(processed_dir, "prochloro_light_with_depth.tsv")
if (!file_exists(meta_in)) {
  stop("Metadata input not found: ", meta_in, "\nPlease run `01_fetch_and_filter_metadata.R` first.")
}

manifest_in <- p(stitched_dir, "stitched_manifest.tsv")
if (!file_exists(manifest_in)) {
  stop("Stitched manifest not found: ", manifest_in, "\nPlease run `05_stitch_gffs_for_pangenome.R` first.")
}

if (!dir_exists(busco_root)) {
  stop("BUSCO directory not found: ", busco_root, "\nPlease run `03_run_busco.R` first.")
}

# Load metadata
metadata <- read_tsv(meta_in, show_col_types = FALSE)

if (!("NCBI Assembly Accession" %in% colnames(metadata))) {
  stop("Metadata table is missing required column: NCBI Assembly Accession")
}

# Load stitched manifest
manifest <- read_tsv(manifest_in, show_col_types = FALSE)

required_manifest_cols <- c("accession", "genome_base", "stitched_gff_path")
missing_manifest_cols <- setdiff(required_manifest_cols, colnames(manifest))
if (length(missing_manifest_cols) > 0) {
  stop("Stitched manifest is missing required columns: ", paste(missing_manifest_cols, collapse = ", "))
}

manifest <- manifest %>%
  mutate(
    accession = as.character(accession),
    genome_base = as.character(genome_base),
    stitched_gff_path = as.character(stitched_gff_path)
  )

# Accession normalization since some IDs may lack a version suffix
strip_version <- function(x) sub("\\.[0-9]+$", "", as.character(x))

# Normalize accessions using stitched manifest
metadata <- metadata %>%                                                  
  mutate(                                                                 
    accession_raw  = as.character(`NCBI Assembly Accession`),             
    accession_base = strip_version(accession_raw)                         
  )                                                                       

# Keep original strings for debugging
manifest <- manifest %>%                                                  
  mutate(                                                                 
    accession_raw  = as.character(accession),                             
    accession_base = strip_version(accession_raw)                         
  )                                                                       

# Build a base to full mapping from manifest
manifest_map <- manifest %>%                                              
  distinct(accession_base, accession_full = accession_raw)                

# If multiple full accessions share the same base, we cannot resolve
dup_base <- manifest_map %>%                                              
  count(accession_base) %>%                                               
  filter(n > 1) %>%                                                       
  pull(accession_base)                                                    

if (length(dup_base) > 0) {                                               
  write_tsv(                                                              
    manifest %>% filter(accession_base %in% dup_base) %>%                 
      select(accession_raw, accession_base, genome_base, stitched_gff_path), 
    p(processed_dir, "accession_base_duplicate_versions_in_manifest.tsv") 
  )                                                                       
  stop("Multiple versioned accessions share the same base accession! ",   
       "Wrote details to data/processed/accession_base_duplicate_versions_in_manifest.tsv") 
}                                                                         

# Map metadata to versioned accession when possible
metadata <- metadata %>%                                                  
  left_join(manifest_map, by = "accession_base") %>%                      
  mutate(                                                                 
    accession = dplyr::coalesce(accession_full, accession_raw)            
  )                                                                       

missing_map <- metadata %>% filter(is.na(accession) | !nzchar(accession)) 
if (nrow(missing_map) > 0) {                                              
  write_tsv(missing_map %>% select(accession_raw, accession_base),        
            p(processed_dir, "metadata_accession_mapping_failed.tsv"))    
  stop("Could not map some metadata accessions to a versioned accession. ", 
       "Wrote details to data/processed/metadata_accession_mapping_failed.tsv") 
}                                                                         

# One and only one genome per accession expected
dup_acc <- manifest %>%
  count(accession) %>%
  filter(n > 1) %>%
  pull(accession)

if (length(dup_acc) > 0) {
  write_tsv(
    manifest %>% filter(accession %in% dup_acc),
    p(processed_dir, "stitched_manifest_duplicate_accessions.tsv")
  )
  stop("Duplicate accessions detected in stitched manifest (expected 1 genome per accession). ",
       "Wrote details to data/processed/stitched_manifest_duplicate_accessions.tsv")
}

# All stitched GFFs must exist on disk; else, freak out
missing_paths <- manifest %>%
  mutate(
    stitched_gff_path = stringr::str_trim(stitched_gff_path),
    gff_ok = !is.na(stitched_gff_path) & stitched_gff_path != "" & file.exists(stitched_gff_path)
  ) %>%
  filter(!gff_ok)

if (nrow(missing_paths) > 0) {
  write_tsv(missing_paths, p(processed_dir, "stitched_manifest_missing_paths.tsv"))
  stop("Some stitched_gff_path entries are missing on disk. ",
       "Wrote details to data/processed/stitched_manifest_missing_paths.tsv")
}

# Lineage used in script 03
lineage <- "cyanobacteriota_odb12"

`%||%` <- function(x, y) if (is.null(x) || is.na(x) || length(x) == 0) y else x

# Extract BUSCO completeness (JSON is nice, but TXT is an okay fallback)
extract_busco_completeness <- function(accession, genome_base, lineage, busco_root) {
  
  json_path <- p(busco_root, accession, genome_base,
                 paste0("short_summary.specific.", lineage, ".", genome_base, ".json"))
  txt_path  <- p(busco_root, accession, genome_base,
                 paste0("short_summary.specific.", lineage, ".", genome_base, ".txt"))
  
  # JSON first because it is superior
  if (file_exists(json_path)) {
    x <- tryCatch(jsonlite::fromJSON(json_path), error = function(e) NULL)
    if (!is.null(x) && !is.null(x$results) && !is.null(x$results[["Complete percentage"]])) {
      return(suppressWarnings(as.numeric(x$results[["Complete percentage"]])))
    }
    # If JSON exists but somehow isn't sufficient (unimaginable), fall back to TXT
  }
  
  # Tragic TXT fallback (looking for the "C:xx.x%" line for completeness)
  if (file_exists(txt_path)) {
    lines <- readLines(txt_path, warn = FALSE)
    c_line <- lines[str_detect(lines, "^\\s*C:")][1] %||% NA_character_
    if (!is.na(c_line)) {
      val <- str_extract(c_line, "(?<=C:)\\d+\\.?\\d*")
      return(suppressWarnings(as.numeric(val)))
    }
  }
  
  NA_real_
}

# BUSCO table for each stitched genome
busco_tbl <- manifest %>%
  transmute(accession, genome_base) %>%
  mutate(BUSCO_completeness = mapply(
    FUN = extract_busco_completeness,
    accession = accession,
    genome_base = genome_base,
    MoreArgs = list(lineage = lineage, busco_root = busco_root),
    SIMPLIFY = TRUE
  )) %>%
  as_tibble()

# BUSCO must exist for all manifest entries
missing_busco <- busco_tbl %>%
  filter(is.na(BUSCO_completeness))

if (nrow(missing_busco) > 0) {
  write_tsv(missing_busco, p(processed_dir, "busco_missing_summaries.tsv"))
  stop("BUSCO completeness missing for some genomes. ",
       "Wrote details to data/processed/busco_missing_summaries.tsv")
}

# Join metadata to BUSCO by accession
metadata2 <- metadata %>%
  left_join(busco_tbl %>% select(accession, BUSCO_completeness), by = "accession")


# Metadata must have BUSCO for all rows
missing_meta_busco <- metadata2 %>%
  filter(is.na(BUSCO_completeness)) %>%
  select(accession)

if (nrow(missing_meta_busco) > 0) {
  write_tsv(missing_meta_busco, p(processed_dir, "metadata_missing_busco.tsv"))
  stop("Some metadata accessions are missing BUSCO completeness. ",
       "Wrote details to data/processed/metadata_missing_busco.tsv")
}

# Save full metadata with BUSCO
out_meta_busco <- p(processed_dir, "metadata_with_busco.tsv")
write_tsv(metadata2, out_meta_busco)

# Train/test ID lists
train_ids <- metadata2 %>%
  filter(BUSCO_completeness >= 75) %>%
  pull(accession)

test_ids <- metadata2 %>%
  filter(BUSCO_completeness >= 25, BUSCO_completeness < 75) %>%
  pull(accession)

write_lines(train_ids, p(processed_dir, "train_ids.txt"))
write_lines(test_ids,  p(processed_dir, "test_ids.txt"))

# Filtered metadata subsets
training_metadata <- metadata2 %>% filter(BUSCO_completeness >= 75)
testing_metadata  <- metadata2 %>% filter(BUSCO_completeness >= 25, BUSCO_completeness < 75)

write_tsv(training_metadata, p(processed_dir, "filtered_metadata_training.tsv"))
write_tsv(testing_metadata,  p(processed_dir, "filtered_metadata_testing.tsv"))

# PanTA input list (stitched GFF paths) for genomes with BUSCO >= 25
combined_ids <- metadata2 %>%
  filter(BUSCO_completeness >= 25) %>%
  pull(accession) %>%
  unique()

gff_paths <- manifest %>%
  filter(accession %in% combined_ids) %>%
  arrange(accession, genome_base) %>%
  pull(stitched_gff_path)

out_gff_list <- p(processed_dir, "combined_gff_paths.txt")
write_lines(gff_paths, out_gff_list)

# Clade-specific PanTA input lists

# Require ProPortal clade metadata
if (!("Proportal Clade" %in% colnames(metadata2))) {
  stop("metadata_with_busco.tsv must contain 'Proportal Clade' to build clade-specific pangenomes.")
}

# Normalize clade labels
metadata2 <- metadata2 %>%
  mutate(
    proportal_clade = case_when(
      `Proportal Clade` %in% c("unassigned", NA) ~ "Not_Assigned",
      TRUE ~ gsub("[^A-Za-z0-9]+", "_", as.character(`Proportal Clade`))
    )
  )

# Only genomes eligible for PanTA (BUSCO >= 25)
eligible <- metadata2 %>%
  filter(BUSCO_completeness >= 25) %>%
  select(accession, proportal_clade)

# Join to stitched GFFs
clade_gffs <- manifest %>%
  select(accession, stitched_gff_path) %>%
  inner_join(eligible, by = "accession")

# Write one GFF list per clade
clade_lists <- clade_gffs %>%
  group_by(proportal_clade) %>%
  summarise(
    n_genomes = n(),
    gff_paths = list(stitched_gff_path),
    .groups = "drop"
  )

min_genomes <- 3

for (i in seq_len(nrow(clade_lists))) {
  
  clade <- clade_lists$proportal_clade[i]
  gffs  <- unlist(clade_lists$gff_paths[i])
  n     <- clade_lists$n_genomes[i]
  
  if (n < min_genomes) {
    message("Skipping clade ", clade, ": only ", n, " genomes (min = ", min_genomes, ")")
    next
  }
  
  out_file <- p(
    processed_dir,
    paste0("combined_gff_paths_clade_", clade, ".txt")
  )
  
  write_lines(gffs, out_file)
  
  message("Wrote clade PanTA GFF list (n=", n, "): ", out_file)
}

message("Pangenome prep completed.")
message("Wrote metadata with BUSCO to ", out_meta_busco)
message("Wrote train IDs to ", p(processed_dir, "train_ids.txt"))
message("Wrote test IDs to ", p(processed_dir, "test_ids.txt"))
message("Wrote PanTA GFF list to ", out_gff_list)

