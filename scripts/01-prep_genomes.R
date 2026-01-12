### Run first to prepare data for pangenome generation and prepare metadata for downstream processing

library(tidyverse)
library(here)

# Paths
data_dir    <- here::here("data")
scripts_dir <- here::here("scripts")
results_dir <- here::here("results")
plots_dir   <- here::here("plots")
busco_dir   <- here::here("../PanTA_pangenome/BUSCO_results/")

# Load metadata
metadata <- read_tsv(file.path(scripts_dir, "accession_IDs_and_metadata.tsv")) %>%
  mutate(depth_numeric = parse_number(depth))

# Function to extract BUSCO completeness
extract_busco_completeness <- function(accession) {
  potential_paths <- c(
    file.path(busco_dir, accession, paste0("short_summary.specific.prochlorococcus_odb12.", accession, ".txt")),
    file.path(busco_dir, paste0(accession, ".1"), paste0("short_summary.specific.prochlorococcus_odb12.", paste0(accession, ".1"), ".txt"))
  )
  for (path in potential_paths) {
    if (file.exists(path)) {
      lines <- readLines(path)
      completeness_line <- lines[grepl("^\\s*C:", lines)]
      completeness <- str_extract(completeness_line, "(?<=C:)\\d+\\.\\d+")
      return(as.numeric(completeness))
    }
  }
  warning("BUSCO summary file not found for ", accession)
  return(NA)
}
  summary_path <- file.path(busco_dir, accession,
    paste0("short_summary.specific.prochlorococcus_odb12.", accession, ".txt"))
  if (file.exists(summary_path)) {
    lines <- readLines(summary_path)
    completeness_line <- lines[grepl("^\\s*C:", lines)]
    completeness <- str_extract(completeness_line, "(?<=C:)\\d+\\.\\d+")
    return(as.numeric(completeness))
  }
  accession_alt <- paste0(accession, ".1")
  summary_path_alt <- file.path(busco_dir, accession_alt,
    paste0("short_summary.specific.prochlorococcus_odb12.", accession_alt, ".txt"))
  if (file.exists(summary_path_alt)) {
    lines <- readLines(summary_path_alt)
    completeness_line <- lines[grepl("^\\s*C:", lines)]
    completeness <- str_extract(completeness_line, "(?<=C:)\\d+\\.\\d+")
    return(as.numeric(completeness))
  }
  return(NA)
}

# Apply BUSCO extraction
metadata <- metadata %>%
  mutate(BUSCO_completeness = map_dbl(accession, extract_busco_completeness))

# Save full metadata with BUSCO and depth
write_tsv(metadata, "data/metadata_with_busco.tsv")

# Save train/test IDs
train_ids <- metadata %>% filter(BUSCO_completeness >= 75) %>% pull(accession)
test_ids <- metadata %>% filter(BUSCO_completeness >= 25 & BUSCO_completeness < 75) %>% pull(accession)
write_lines(train_ids, "data/train_ids.txt")
write_lines(test_ids, "data/test_ids.txt")

# Filter metadata subsets
training_metadata <- metadata %>% filter(BUSCO_completeness > 75)
testing_metadata <- metadata %>% filter(BUSCO_completeness > 25 & BUSCO_completeness <= 75)
combined_metadata <- metadata %>% filter(BUSCO_completeness > 25)

# Save filtered metadata
write_tsv(training_metadata, "data/filtered_metadata_training.tsv")
write_tsv(testing_metadata, "data/filtered_metadata_testing.tsv")

# Extract GFF paths for PanTA input
gff_paths <- combined_metadata$gff_path
write_lines(gff_paths, "data/combined_gff_paths.txt")

### Move on to running the PanTA pangenome using script 2
