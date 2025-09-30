# Script to plot available metadata for ProPortal genomes
# and clean up column names by metadata type
# Data source: https://img.jgi.doe.gov/cgi-bin/proportal/main.cgi
# Last accessed: Sep 2025

library(tidyverse)

pro_genomes <- read_tsv("data/img_proportal.tsv", col_names = T)

# cleanup column names
cols_proportal <- colnames(pro_genomes)

# create a function for this cleanup
clean_colnames <- function(x) {
  x <- tolower(x)
  #x <- str_replace_all(x, "^\\* ", "mag_") # colnames don't have this info!
  x <- str_replace_all(x, "\\%", "pc")
  x <- str_replace_all(x, "\\.|\\/|-|\\*", "_")
  x <- str_replace_all(x, "\\([^\\)]+\\)", "")
  x <- str_replace_all(x, " ", "_")
  x <- str_replace_all(x, "_+", "_")
  x <- str_replace_all(x, "_$|^_", "")

  return(x)
}

colnames(pro_genomes) <- clean_colnames(cols_proportal)

# add metadata attribute groups
metadata_attr_groups <- list.files("data", pattern = "*.txt", full.names = T)
metadata_attr_groups <- purrr::map_df(metadata_attr_groups, function(x) {
  df <- read_tsv(x, col_names = c("attribute", "description"), comment = "#")
  df$group <- str_replace(basename(x), "_metadata.txt", "")
  return(df)
})
metadata_attr_groups <- bind_rows(metadata_attr_groups)

metadata_attr_groups$attribute <- clean_colnames(metadata_attr_groups$attribute)

# create a metadata summary dataframe to show how many genomes have each attribute
metadata_summary <- purrr::map_df(colnames(pro_genomes), function(x) {
  n <- sum(!is.na(pro_genomes[[x]]))
  df <- data.frame(attribute = x, n = n)
  return(df)
}) |>
  arrange(desc(n), attribute)

# plot only the attributes that are in the metadata attributes file matching environment
envt_cols <- metadata_attr_groups |>
  filter(group=="environment") |>
  pull(attribute)

metadata_envt <- metadata_summary |>
  filter(attribute %in% envt_cols) |>
  mutate(attribute = fct_reorder(attribute, n))
ggplot(metadata_envt, aes(x=attribute, y=n)) +
  geom_bar(stat="identity") +
  coord_flip() +
  theme_bw() +
  labs(x="Metadata attribute", y="Number of genomes with attribute") +
  theme(axis.text=element_text(size=12),
        axis.title=element_text(size=14))

#!! WARNING !!
#!! Needs further cleaning. Not all colnames map cleanly to metadata attributes !!
# merge metadata summary with attribute descriptions
metadata_summary <- left_join(metadata_summary, metadata_attr_groups, by="attribute")
# plot all attributes by group
# first, make a new column that combines group and attribute
# so that we can color by group
metadata_forplot <- metadata_summary |>
  mutate(attribute_group = paste0(group, ": ", attribute)) |>
  mutate(attribute_group = fct_reorder(attribute_group, n)) |>
  filter(!is.na(group)) |>
  filter(!group %in% c("genome", "sequencing", "data_stats",
                       "project_contact", "project_info", "jgi")) |>
  filter(!attribute=="relevance") |>
  filter(n > 20)

# create a plot with select metadata attributes; cleanup attribute labels/order
ggplot(metadata_forplot, aes(x=attribute_group, y=n, fill=group)) +
  geom_bar(stat="identity") +
  coord_flip() +
  theme_bw() +
  labs(x="Metadata attribute", y="No. of genomes with attribute info (n>20)") +
  scale_x_discrete(labels = function(x) sub("^[^:]+: ", "", x)) +
  scale_fill_brewer(palette="Pastel1") +
  theme(axis.text=element_text(size=8),
        axis.title=element_text(size=10),
        legend.text=element_text(size=8),
        legend.title=element_text(size=10)) +
  guides(fill=guide_legend(title="Metadata type"))
ggsave("figures/metadata_summary.png", width=6, height=6)
