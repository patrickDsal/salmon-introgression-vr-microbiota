# =============================================================
# 00_setup.R
# Salmon gut microbiome & ventilation rate analysis
# Setup: packages, palettes, themes, save function
# =============================================================
# Authors: [Add authors]
# Last updated: 2026-05-03
# R version: 4.4.2
# =============================================================

# ---- Load packages ------------------------------------------

library(tidyverse)
library(phyloseq)
library(decontam)
library(vegan)
library(car)
library(emmeans)
library(effectsize)
library(patchwork)
library(ggh4x)
library(ggnewscale)
library(ggrepel)
library(ggdist)
library(gt)
library(Maaslin2)

# ---- Colour palettes ----------------------------------------

# Origin palette
pal_origin <- c(
  "W"   = "#0077BB",
  "HWF" = "#44AA99",
  "HFF" = "#CC6677",
  "F"   = "#DDAA33"
)

# Origin shapes
shape_origin <- c(
  "W"   = 16,
  "HWF" = 17,
  "HFF" = 15,
  "F"   = 18
)

# Season palette
pal_season <- c(
  "Autumn2018" = "#A0522D",
  "Winter2019" = "#4A90B8",
  "Summer2019" = "#E8A020",
  "Autumn2019" = "#6B2D0F"
)

# Season palette — labelled with spaces for figures
pal_season_plot <- c(
  "Autumn 2018" = "#A0522D",
  "Winter 2019" = "#4A90B8",
  "Summer 2019" = "#E8A020",
  "Autumn 2019" = "#6B2D0F"
)

# Sample type palette
pal_sample_type <- c(
  "Gut"         = "#C1440E",
  "Water_River" = "#4A90D9",
  "Water_Respi" = "#89ACB8"
)

# ---- Factor level orders ------------------------------------

season_levels <- c(
  "Autumn2018",
  "Winter2019",
  "Summer2019",
  "Autumn2019"
)

season_levels_plot <- c(
  "Autumn 2018",
  "Winter 2019",
  "Summer 2019",
  "Autumn 2019"
)

origin_levels <- c("W", "HWF", "HFF", "F")

# ---- Season labels for figures ------------------------------

season_labels <- c(
  "Autumn2018" = "Autumn 2018",
  "Winter2019" = "Winter 2019",
  "Summer2019" = "Summer 2019",
  "Autumn2019" = "Autumn 2019"
)

# ---- Coloured strip theme for facets ------------------------

strip_colours <- strip_themed(
  background_x = elem_list_rect(
    fill = c("#A0522D", "#4A90B8",
             "#E8A020", "#6B2D0F")
  ),
  text_x = elem_list_text(
    colour = "white",
    face   = "bold"
  )
)

# ---- ggplot2 theme ------------------------------------------

nature_theme <- theme_bw(base_family = "Arial") +
  theme(
    # Text
    text              = element_text(family = "Arial",
                                     size   = 8),
    axis.title        = element_text(size = 8),
    axis.text         = element_text(size = 7,
                                     colour = "grey20"),
    legend.title      = element_text(size = 8,
                                     face  = "bold"),
    legend.text       = element_text(size = 7),
    strip.text        = element_text(size = 8,
                                     face  = "bold"),
    plot.tag          = element_text(size = 9,
                                     face  = "bold",
                                     family = "Arial"),
    # Panel
    panel.grid.major  = element_line(colour = "grey90",
                                     linewidth = 0.3),
    panel.grid.minor  = element_blank(),
    panel.border      = element_rect(colour = "grey40",
                                     linewidth = 0.5),
    # Legend
    legend.key.size   = unit(0.4, "cm"),
    legend.background = element_blank(),
    # Strip
    strip.background  = element_blank()
  )

# ---- Save function ------------------------------------------
# Saves figures as both PDF and SVG at specified dimensions

save_fig <- function(plot,
                     filename,
                     width  = 180,
                     height = 120,
                     path   = "outputs/figures/") {

  # Create directory if it doesn't exist
  dir.create(path, recursive = TRUE, showWarnings = FALSE)

  # Save PDF
  ggsave(
    filename = paste0(path, filename, ".pdf"),
    plot     = plot,
    width    = width,
    height   = height,
    units    = "mm",
    device   = cairo_pdf
  )

  # Save SVG
  ggsave(
    filename = paste0(path, filename, ".svg"),
    plot     = plot,
    width    = width,
    height   = height,
    units    = "mm",
    device   = svglite::svglite
  )

  message("Saved: ", filename, " (", width, " x ", height, " mm)")
}

# ---- Output directories -------------------------------------

dir.create("outputs/figures", recursive = TRUE,
           showWarnings = FALSE)
dir.create("outputs/tables",  recursive = TRUE,
           showWarnings = FALSE)

# ---- gt table save function ---------------------------------

save_table <- function(table,
                       filename,
                       path = "outputs/tables/") {

  dir.create(path, recursive = TRUE, showWarnings = FALSE)

  gtsave(table,
         paste0(path, filename, ".html"))
  gtsave(table,
         paste0(path, filename, ".docx"))

  message("Saved: ", filename)
}

# ---- Session info -------------------------------------------

message("Setup complete. R version: ", R.version$version.string)
message("Key packages loaded: tidyverse, phyloseq, vegan, Maaslin2")
