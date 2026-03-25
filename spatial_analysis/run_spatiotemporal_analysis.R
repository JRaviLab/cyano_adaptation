# 21_run_spatiotemporal_analysis.R
# Purpose:
# Code to intake and preprocess IMG ProPortal metadata, and produce maps of
# genome sampling locations coloured by various attributes.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(stringr)
  library(forcats)
  library(tidyr)
  library(purrr)
  library(scales)
  library(sf)
  library(rnaturalearth)
  library(rnaturalearthdata)
  library(viridis)
  library(svglite)
  library(here)
})

# for plotting
plot_w <- 12;  plot_h <- 5;  n_bins <- 7
pt_size_cat   <- 1.0   # point size for categorical maps
pt_size_cont  <- 0.8   # point size for continuous maps


# Setting some palettes to match other figures
ecotype_colours <- c(
  "HL" = "skyblue1",
  "LL" = "blue4"
)

clade_colours <- c(
  "HLI"          = "#D55E00",
  "HLII"         = "#E69F00",
  "HLIII"        = "#882255",
  "HLVI"         = "#CC79A7",
  "LLI"          = "#0072B2",
  "LLII/III"     = "#009E73",
  "LLIV"         = "#004488",
  "Not Assigned" = "#4D4D4D"
)

# columns in IMG ProPortal metadata that are of interest for spatial analysis
target_cols <- c(
  "altitude_in_meters", "chlorophyll_concentration", "depth_in_meters",
  "elevation_in_meters", "geographic_location", "habitat", "isolation",
  "isolation_country", "latitude", "longhurst_code", "longhurst_description",
  "longitude", "nitrate_concentration", "oxygen_concentration", "ph",
  "pressure", "salinity", "salinity_concentration", "sample_collection_date",
  "sample_collection_temperature", "subsurface_in_meters", "ecosystem",
  "ecosystem_category", "ecosystem_subtype", "ecosystem_type", "specific_ecosystem",
  "ncbi_phylum", "ncbi_class", "ncbi_order", "ncbi_family", "ncbi_genus", "ncbi_species",
  "cultured", "uncultured_type", "ncbi_bioproject_accession", "ncbi_biosample_accession", "ncbi_genbank_id", "ncbi_assembly_accession", "genbank_anomalous_assembly", "proportal_clade", "proportal_ecotype", "culture_type", "type_strain", "gram_staining"
)

# Paths
p <- function(...) here::here(...)

figures_dir      <- p("spatial_analysis", "figures")
metadata_maps_dir <- p("spatial_analysis", "figures", "metadata_maps")
derived_dir      <- p("spatial_analysis", "derived")

dir.create(figures_dir,       recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_maps_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(derived_dir,       recursive = TRUE, showWarnings = FALSE)

# load and preprocess metadata
raw_file <- p("inst", "extdata", "metadata.tsv")

pro_genomes <- read_tsv(raw_file, col_names = TRUE, show_col_types = FALSE)

clean_colnames <- function(x){
  x %>%
    tolower()                                            %>%
    str_replace_all("\\%", "pc")                         %>%
    str_replace_all("\\.|\\/|-|\\*", "_")                %>%
    str_replace_all("\\([^\\)]+\\)", "")                 %>%
    str_replace_all(" ", "_")                            %>%
    str_replace_all("_+", "_")                           %>%
    str_replace_all("_$|^_", "")
}

colnames(pro_genomes) <- clean_colnames(colnames(pro_genomes))

metadata_summary <- map_df(names(pro_genomes), function(x){
  tibble(attribute = x, n = sum(!is.na(pro_genomes[[x]])))
}) %>% arrange(desc(n), attribute)


# validate latitude longitude columns and convert to numeric
pro_genomes <- pro_genomes %>%
  mutate(latitude  = as.numeric(str_remove_all(latitude,  "[^0-9.+\\-]")),
         longitude = as.numeric(str_remove_all(longitude, "[^0-9.+\\-]")))

samples_sf <- pro_genomes %>%
  filter(!is.na(latitude) & !is.na(longitude) &
           !(abs(latitude)  < 1e-6 & abs(longitude) < 1e-6)) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326)

# load world map for plotting
world <- rnaturalearth::ne_countries(returnclass = "sf", scale = "medium")


# produce world map with points coloured by phylum
p_static <- ggplot() +
  geom_sf(data = world, fill = "grey95", colour = "grey70", linewidth = 0.2) +
  geom_sf(data = samples_sf,
          aes(colour = gtdb_phylum),
          alpha = 0.8, size = 1.8) +
  scale_colour_viridis_d(option = "turbo", na.value = "grey60") +
  coord_sf(expand = FALSE) +
  theme_bw() +
  labs(colour = "GTDB phylum",
       title  = "Global distribution of ProPortal genomes")

out_base <- p("spatial_analysis", "figures", "map_phylum_static")
ggsave(paste0(out_base, ".png"), p_static,
        width = plot_w, height = plot_h, dpi = 300)
ggsave(paste0(out_base, ".pdf"), p_static,
        width = plot_w, height = plot_h,
        device = cairo_pdf)
ggsave(paste0(out_base, ".svg"), p_static,
        width = plot_w, height = plot_h)

message("\nGTDB phyla represented in map_phylum_static.png:")
samples_sf %>%                               # sf object created earlier
  st_drop_geometry() %>%                     # keep data frame part only
  filter(!is.na(gtdb_phylum)) %>%            # drop missing values
  count(gtdb_phylum, sort = TRUE) %>%        # tally genomes per phylum
  print(n = Inf)


p_depth <- ggplot() +
  geom_sf(data = world, fill = "grey90", colour = "grey70") +
  geom_sf(data = samples_sf,
          aes(size = depth_in_meters,
              colour = depth_in_meters),
          alpha = 0.7) +
  scale_size(range = c(0.5, 6), name = "Depth (m)") +
  scale_colour_viridis_c(option = "plasma", name = "Depth (m)", na.value = "grey50") +
  coord_sf(expand = FALSE) +
  theme_bw() +
  labs(title = "Sampling depth (bubble size & colour)")

# save depth map
out_base <- p("spatial_analysis", "figures", "map_depth_bubble")
ggsave(paste0(out_base, ".png"), p_depth,
       width = plot_w, height = plot_h, dpi = 300)
ggsave(paste0(out_base, ".pdf"), p_depth,
       width = plot_w, height = plot_h,
       device = cairo_pdf)
ggsave(paste0(out_base, ".svg"), p_depth,
       width = plot_w, height = plot_h)



env_vars <- intersect(target_cols, names(samples_sf))

is_categorical <- function(x, thr = 25) {
  if (is.character(x) || is.factor(x)) return(TRUE)
  if (is.numeric(x) && length(unique(na.omit(x))) <= thr) return(TRUE)
  FALSE
}



counts_list <- list()

for (var in env_vars) {

  df <- samples_sf %>% dplyr::filter(!is.na(.data[[var]]))
  if (nrow(df) == 0 || length(unique(df[[var]])) == 1) next

  categorical <- is_categorical(df[[var]])
  message(sprintf("Plotting %-35s (%s)", var,
                  ifelse(categorical, "categorical", "continuous")))

  if (categorical) {

    tbl <- df %>% st_drop_geometry() %>%
            count(key = .data[[var]], name = "n") %>%
            mutate(key = as.character(key),
                   variable = var, .before = 1)
    counts_list[[var]] <- tbl

    leg_breaks <- tbl$key
    leg_labels <- paste0(tbl$key, " (", tbl$n, ")")

    # Palette override for clade and ecotype plots
    if (var == "proportal_ecotype") {

      # Extract HL/LL from more verbose labels
      ec_codes <- str_extract(leg_breaks, "(HL|LL)")
      pal <- ecotype_colours[ec_codes]
      names(pal) <- leg_labels

    } else if (var == "proportal_clade") {

      pal <- clade_colours
      pal <- pal[names(pal) %in% leg_breaks]

    } else {
      # Default behavior for the other variables
      pal <- setNames(hue_pal()(length(leg_breaks)), leg_breaks)
    }

    # For viz purposes, making NA clades = "Not Assigned"
    df <- df %>%
      mutate(
        proportal_clade = if_else(
          is.na(proportal_clade),
          "Not Assigned",
          proportal_clade
        )
      )

    # plotting factor
    df <- mutate(df, plot_var = factor(as.character(.data[[var]]),
                                       levels = leg_breaks,
                                       labels = leg_labels))
                                       
                                           set.seed(96344)
    
    coords <- st_coordinates(df)
    
    df <- df %>%
      st_drop_geometry() %>%
      mutate(
        lon_jit = coords[, 1] + runif(n(), -1, 1),
        lat_jit = coords[, 2] + runif(n(), -1, 1)
      ) %>%
      st_as_sf(coords = c("lon_jit", "lat_jit"), crs = 4326)

    plot_out <- ggplot() +
      geom_sf(data = world, fill = "grey93", colour = "grey70", linewidth = 0.25) +
      geom_sf(data = df, aes(colour = plot_var), size = pt_size_cat, alpha = 0.85) +
      coord_sf(expand = FALSE) +
      scale_colour_manual(
        name   = str_replace_all(var, "_", " "),
        values = setNames(pal, leg_labels),   # palette keyed by labels
        breaks = leg_labels, labels = leg_labels, drop = FALSE) +
      guides(colour = guide_legend(ncol = 3, byrow = TRUE,
                                   override.aes = list(size = 3))) +
      theme_bw(base_size = 11) +
      theme(legend.position  = "bottom",
            legend.box       = "vertical",
            legend.key.size  = unit(0.28, "cm"),
            legend.title     = element_text(size = 10),
            legend.text      = element_text(size = 8)) +
      labs(title    = str_replace_all(var, "_", " "),
           subtitle = sprintf("n = %d genomes", nrow(df)),
           x = NULL, y = NULL)

  } else {

    # bin for legend
    brk   <- pretty(range(df[[var]], na.rm = TRUE), n = n_bins)
    df$bin <- cut(df[[var]], breaks = brk, include.lowest = TRUE, right = FALSE)

    tbl <- df %>% st_drop_geometry() %>% count(key = bin, name = "n") %>%
      mutate(key = as.character(key), variable = var, .before = 1)
    counts_list[[var]] <- tbl

    bin_levels <- levels(df$bin)
    bin_labels <- paste0(bin_levels, " (", tbl$n[match(bin_levels, tbl$key)], ")")
    pal        <- viridis_pal(option = "turbo")(length(bin_levels))

    # plotting factor
    df$plot_var <- factor(df$bin, levels = bin_levels, labels = bin_labels)

    plot_out <- ggplot() +
      geom_sf(data = world, fill = "grey93", colour = "grey70", linewidth = 0.25) +
      geom_sf(data = df, aes(colour = plot_var), size = pt_size_cont, alpha = 0.85) +
      coord_sf(expand = FALSE) +
      scale_colour_manual(values = setNames(pal, bin_labels),
                          name   = str_replace_all(var, "_", " "),
                          breaks = bin_labels,
                          labels = bin_labels,
                          drop   = FALSE) +
      guides(colour = guide_legend(ncol = 1, byrow = TRUE,
                                   override.aes = list(size = 3))) +
      theme_bw(base_size = 11) +
      theme(legend.position = "right",
            legend.key.size = unit(0.4, "cm"),
            legend.title    = element_text(size = 9),
            legend.text     = element_text(size = 7)) +
      labs(title    = str_replace_all(var, "_", " "),
           subtitle = sprintf("n = %d genomes", nrow(df)),
           x = NULL, y = NULL)
  }


  out_base <- p("spatial_analysis", "figures", "metadata_maps", var)
  ggsave(paste0(out_base, ".png"), plot_out,
         width = plot_w, height = plot_h, dpi = 300)

  ggsave(paste0(out_base, ".pdf"), plot_out,
         width = plot_w, height = plot_h,
         device = cairo_pdf)

  ggsave(paste0(out_base, ".svg"), plot_out,
         width = plot_w, height = plot_h, dpi = 300)
}


bind_rows(counts_list) %>%
  arrange(variable) %>%
  write_tsv(p("spatial_analysis", "derived", "env_var_bin_counts.tsv"))
