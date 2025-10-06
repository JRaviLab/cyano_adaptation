# Download Prochlorococcus metadata from JGI using the following link:
# https://img.jgi.doe.gov/cgi-bin/proportal/main.cgi?section=ProPortal&page=genomeList&class=prochlorococcus

library(dplyr)

# Load in R to filter and cut the NCBI accession ID column to download genomes
prochloro <- readr::read_tsv("/path/to/cyano/JGI_data/prochloro2_exported_img_data.tsv")

# Filter out rows where the column is NA or empty
ncbi_prochloro <- dplyr::filter(prochloro, !is.na(`NCBI Assembly Accession`) & `NCBI Assembly Accession` != "")

# Check for duplicates
duplicates_all <- ncbi_prochloro[ncbi_prochloro$`NCBI Assembly Accession` %in%
                                   ncbi_prochloro$`NCBI Assembly Accession`[duplicated(ncbi_prochloro$`NCBI Assembly Accession`)], ]
# Only two genomes are duplicates. Remove one (second version)

# Remove the specific row
ncbi_prochloro <- ncbi_prochloro %>%
  filter(`Genome Name / Sample Name` != "Prochlorococcus marinus MIT9215 version 2 (version 2)")

# Checking to see how many genomes have light data
light_prochloro <- ncbi_prochloro %>%
  filter(!is.na(`Proportal Ecotype`) & `Proportal Ecotype` != "")
# From 970 genomes with NCBI assembly accessions to 501 genomes with light growth data

# Save metadata table
write.table(light_prochloro, "/path/to/cyano/prochloro_light", sep = '\t', row.names = F)

# Save a list of NCBI Assembly Accessions to run in datasets to download genomes
readr::write_lines(light_prochloro$`NCBI Assembly Accession`, "/path/to/cyano/prochloro_light_accessions.txt")

