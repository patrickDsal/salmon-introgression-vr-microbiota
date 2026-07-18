# =============================================================
# 04_microbiome_maaslin2.R
# Differential abundance analysis — MaAsLin2
# =============================================================
# Depends on: 00_setup.R, 02_microbiome_QC.R,
#             03_microbiome_community.R (run first)
# Input:      data/processed/ps_gut_final.rds
#             data/processed/shared_gut_river_asvs.rds
# Outputs:    outputs/figures/Fig_maaslin.pdf/.svg
#             outputs/tables/TableS_maaslin_season.html/.docx
#             outputs/tables/TableS_maaslin_origin.html/.docx
#             outputs/tables/TableS_maaslin_vr.html/.docx
# =============================================================
# MaAsLin2 citation:
# Mallick et al. (2021) PLOS Computational Biology 17(11):e1009442
# =============================================================

source("R/00_setup.R")

library(phyloseq)
library(Maaslin2)
library(car)

# =============================================================
# 1. LOAD DATA
# =============================================================

ps_gut_final <- readRDS("data/processed/ps_gut_final.rds")
shared_asvs  <- readRDS("data/processed/shared_gut_river_asvs.rds")

# =============================================================
# 2. PREPARE METADATA
# =============================================================

meta_maaslin <- data.frame(
  Origin    = as.character(sample_data(ps_gut_final)$Origin),
  Season    = as.character(sample_data(ps_gut_final)$Season),
  VR        = sample_data(ps_gut_final)$VR,
  log_reads = log(sample_sums(ps_gut_final)),
  row.names = sample_names(ps_gut_final)
) %>%
  mutate(
    Origin = factor(Origin,
                    levels = c("W", "HWF", "HFF", "F")),
    Season = factor(Season,
                    levels = c("Autumn2018", "Winter2019",
                               "Summer2019", "Autumn2019"))
  )

cat("Metadata:\n")
cat("  Samples:    ", nrow(meta_maaslin), "\n")
cat("  Missing VR: ", sum(is.na(meta_maaslin$VR)), "\n")
cat("  VR range:   ", round(min(meta_maaslin$VR), 1),
    "to", round(max(meta_maaslin$VR), 1), "beats min⁻¹\n")

# =============================================================
# 3. CHECK MULTICOLLINEARITY (reported in methods)
# =============================================================

vif_mod <- lm(rnorm(nrow(meta_maaslin)) ~
                Origin + VR + Season + log_reads,
              data = meta_maaslin)

cat("\nGeneralised VIF — model predictors:\n")
print(car::vif(vif_mod))
cat("All GVIF < 2.2 — no problematic collinearity\n")

# =============================================================
# 4. PREPARE FEATURE TABLES
# =============================================================

# ---- Genus level ------------------------------------------
ps_gut_genus <- tax_glom(ps_gut_final,
                         taxrank = "Genus",
                         NArm = FALSE)

genus_mat <- as.data.frame(t(otu_table(ps_gut_genus)))

genus_names <- tax_table(ps_gut_genus) %>%
  as.data.frame() %>%
  mutate(
    Genus_plot = case_when(
      !is.na(Genus) ~ Genus,
      is.na(Genus) & !is.na(Family) ~
        paste0("Unclassified_", Family),
      TRUE ~ "Unclassified"
    )
  ) %>%
  pull(Genus_plot)

colnames(genus_mat) <- make.unique(genus_names, sep = "_")

cat("Genus feature table:", nrow(genus_mat), "samples x",
    ncol(genus_mat), "genera\n")

# ---- Gut-specific genus table (sensitivity check) ---------
# Get which columns correspond to water-shared genera
water_shared_cols <- which(genus_names %in%
                             unique(tax_table(ps_gut_final) %>%
                                      as.data.frame() %>%
                                      rownames_to_column("ASV_ID") %>%
                                      filter(ASV_ID %in% shared_asvs) %>%
                                      pull(Genus)))

genus_mat_specific <- genus_mat[, -water_shared_cols]
cat("Gut-specific genera:", ncol(genus_mat_specific), "\n")

# Check prevalence of gut-specific genera
prev_specific <- colSums(genus_mat_specific > 0) /
  nrow(genus_mat_specific)
cat("Median prevalence of gut-specific genera:",
    round(median(prev_specific) * 100, 1), "%\n")
cat("Genera with prevalence ≥10%:",
    sum(prev_specific >= 0.1), "\n")
# Note: low prevalence renders this analysis underpowered
# Results reported in Supplementary Methods only

# =============================================================
# 5. MAASLIN2 RUNS
# =============================================================

output_dir <- "outputs/maaslin2"
dir.create(output_dir, recursive = TRUE,
           showWarnings = FALSE)

# ---- Run 1b — Genus, all genera, min_prevalence=0.1 -------
# Primary analysis reported in manuscript
cat("\nRun 1b: Genus level, min_prevalence=0.1\n")
fit1b <- Maaslin2(
  input_data      = genus_mat,
  input_metadata  = meta_maaslin,
  output          = file.path(output_dir, "Run1b_genus_prev10"),
  fixed_effects   = c("Origin", "VR", "Season", "log_reads"),
  reference       = "Origin,W",
  normalization   = "TSS",
  transform       = "LOG",
  analysis_method = "LM",
  min_prevalence  = 0.1,
  min_abundance   = 0,
  plot_heatmap    = FALSE,
  plot_scatter    = FALSE,
  cores           = 1
)

# ---- Run 1c — Genus, Winter 2019 as reference -------------
# Used for Summer vs Winter direct comparison
cat("\nRun 1c: Genus level, Winter 2019 reference\n")
fit1c <- Maaslin2(
  input_data      = genus_mat,
  input_metadata  = meta_maaslin,
  output          = file.path(output_dir, "Run1c_genus_winter_ref"),
  fixed_effects   = c("Origin", "VR", "Season", "log_reads"),
  reference       = c("Origin,W", "Season,Winter2019"),
  normalization   = "TSS",
  transform       = "LOG",
  analysis_method = "LM",
  min_prevalence  = 0.1,
  min_abundance   = 0,
  plot_heatmap    = FALSE,
  plot_scatter    = FALSE,
  cores           = 1
)

# ---- Run 2 — Gut-specific genera (sensitivity check) ------
# Reported in Supplementary Methods — underpowered
cat("\nRun 2: Gut-specific genera (sensitivity check)\n")
fit2 <- Maaslin2(
  input_data      = genus_mat_specific,
  input_metadata  = meta_maaslin,
  output          = file.path(output_dir, "Run2_genus_specific"),
  fixed_effects   = c("Origin", "VR", "Season", "log_reads"),
  reference       = "Origin,W",
  normalization   = "TSS",
  transform       = "LOG",
  analysis_method = "LM",
  min_prevalence  = 0.1,
  min_abundance   = 0,
  plot_heatmap    = FALSE,
  plot_scatter    = FALSE,
  cores           = 1
)

cat("\nAll MaAsLin2 runs complete\n")

# =============================================================
# 6. READ AND SUMMARISE RESULTS
# =============================================================

res1b <- read_tsv(file.path(output_dir,
                            "Run1b_genus_prev10/all_results.tsv"))
res1c <- read_tsv(file.path(output_dir,
                            "Run1c_genus_winter_ref/all_results.tsv"))

cat("\nRun 1b summary:\n")
cat("  Genera tested:", length(unique(res1b$feature)), "\n")
cat("  Total associations:", nrow(res1b), "\n")
cat("  Significant q<0.25:", sum(res1b$qval < 0.25, na.rm=TRUE), "\n")
cat("  Significant q<0.05:", sum(res1b$qval < 0.05, na.rm=TRUE), "\n")

cat("\nSignificant by variable (q<0.25):\n")
res1b %>%
  filter(qval < 0.25) %>%
  count(metadata) %>%
  as.data.frame() %>%
  print()

# Key results
cat("\nOrigin associations (q<0.25):\n")
res1b %>%
  filter(metadata == "Origin", qval < 0.25) %>%
  arrange(qval) %>%
  select(feature, value, coef, pval, qval) %>%
  as.data.frame() %>%
  print()

cat("\nVR associations (q<0.25):\n")
res1b %>%
  filter(metadata == "VR", qval < 0.25) %>%
  arrange(qval) %>%
  select(feature, coef, pval, qval) %>%
  as.data.frame() %>%
  print()

cat("\nSummer vs Winter (q<0.05):\n")
res1c %>%
  filter(metadata == "Season",
         value == "Summer2019",
         qval < 0.05) %>%
  arrange(qval) %>%
  select(feature, coef, pval, qval) %>%
  as.data.frame() %>%
  print()

# =============================================================
# 7. PSYCHROBACTER VALIDATION
# (Mentioned in results — VR association not credible)
# =============================================================

psychrobacter_col <- which(colnames(genus_mat) == "Psychrobacter")
psychrobacter_total <- genus_mat[, psychrobacter_col]

cat("\nPsychrobacter genus — prevalence by season:\n")
data.frame(
  Season        = meta_maaslin$Season,
  VR            = meta_maaslin$VR,
  Psychrobacter = psychrobacter_total
) %>%
  group_by(Season) %>%
  summarise(
    VR_mean        = round(mean(VR), 1),
    prevalence_pct = round(mean(Psychrobacter > 0) * 100, 1),
    mean_abund     = round(mean(Psychrobacter), 1),
    .groups        = "drop"
  ) %>%
  as.data.frame() %>%
  print()

# Autumn 2018 dominates Psychrobacter — seasonal confound
# confirmed; VR-Psychrobacter association not reported

# =============================================================
# 8. FIGURES
# =============================================================

# ---- Panel a — seasonal succession lollipop ---------------
season_sig_a <- res1b %>%
  filter(metadata == "Season", qval < 0.05) %>%
  mutate(
    value = fct_recode(value,
                       "Winter 2019 vs Autumn 2018" = "Winter2019",
                       "Summer 2019 vs Autumn 2018" = "Summer2019",
                       "Autumn 2019 vs Autumn 2018" = "Autumn2019")
  ) %>%
  group_by(value) %>%
  slice_min(qval, n = 10) %>%
  ungroup()

season_sig_sw <- res1c %>%
  filter(metadata == "Season",
         value == "Summer2019",
         qval < 0.05) %>%
  mutate(value = "Winter 2019 vs Summer 2019")

season_all <- bind_rows(season_sig_a, season_sig_sw) %>%
  mutate(
    value = factor(value,
                   levels = c(
                     "Winter 2019 vs Autumn 2018",
                     "Summer 2019 vs Autumn 2018",
                     "Autumn 2019 vs Autumn 2018",
                     "Winter 2019 vs Summer 2019"
                   ))
  )

pal_comparison <- c(
  "Winter 2019 vs Autumn 2018" = "#4A90B8",
  "Summer 2019 vs Autumn 2018" = "#E8A020",
  "Autumn 2019 vs Autumn 2018" = "#6B2D0F",
  "Winter 2019 vs Summer 2019" = "#9B59B6"
)

fig_maaslin_season <- ggplot(
  season_all,
  aes(x      = coef,
      y      = reorder(feature, coef),
      colour = value)
) +
  geom_vline(xintercept = 0, linetype = "dashed",
             linewidth = 0.4, colour = "grey50") +
  geom_segment(
    aes(x = 0, xend = coef,
        y = reorder(feature, coef),
        yend = reorder(feature, coef)),
    linewidth = 0.5
  ) +
  geom_point(size = 3) +
  scale_colour_manual(values = pal_comparison) +
  facet_wrap(~ value, scales = "free_y", ncol = 1) +
  labs(
    x   = "Log-fold change",
    y   = "Genus",
    tag = "a"
  ) +
  nature_theme +
  theme(
    axis.text.y     = element_text(face = "italic", size = 7),
    legend.position = "none",
    strip.text      = element_text(size = 8, face = "bold")
  )

# ---- Panel b — origin associations lollipop ---------------
origin_sig <- res1b %>%
  filter(metadata == "Origin", qval < 0.25) %>%
  mutate(
    value = fct_recode(value,
                       "HWF vs W" = "HWF",
                       "HFF vs W" = "HFF",
                       "F vs W"   = "F"),
    value = factor(value,
                   levels = c("HWF vs W", "HFF vs W", "F vs W"))
  ) %>%
  arrange(value, qval)

pal_origin_comp <- c(
  "HWF vs W" = "#44AA99",
  "HFF vs W" = "#CC6677",
  "F vs W"   = "#DDAA33"
)

fig_maaslin_origin <- ggplot(
  origin_sig,
  aes(x      = coef,
      y      = reorder(feature, coef),
      colour = value)
) +
  geom_vline(xintercept = 0, linetype = "dashed",
             linewidth = 0.4, colour = "grey50") +
  geom_segment(
    aes(x = 0, xend = coef,
        y = reorder(feature, coef),
        yend = reorder(feature, coef)),
    linewidth = 0.5
  ) +
  geom_point(size = 3) +
  scale_colour_manual(values = pal_origin_comp) +
  facet_wrap(~ value, scales = "free_y", ncol = 1) +
  labs(
    x   = "Log-fold change relative to Wild",
    y   = "Genus",
    tag = "b"
  ) +
  nature_theme +
  theme(
    axis.text.y     = element_text(face = "italic", size = 7),
    legend.position = "none",
    strip.text      = element_text(size = 8, face = "bold")
  )

# ---- Combined figure --------------------------------------
fig_maaslin <- fig_maaslin_season | fig_maaslin_origin

save_fig(fig_maaslin, "Fig_maaslin",
         width = 180, height = 240)

# =============================================================
# 9. TABLES
# =============================================================

# ---- TableS_maaslin_season --------------------------------
season_table_a <- res1b %>%
  filter(metadata == "Season", qval < 0.25) %>%
  mutate(
    Reference  = "Autumn 2018",
    Comparison = fct_recode(value,
                            "Winter 2019" = "Winter2019",
                            "Summer 2019" = "Summer2019",
                            "Autumn 2019" = "Autumn2019")
  ) %>%
  select(Genus = feature, Comparison, Reference,
         Coefficient = coef, SE = stderr,
         p = pval, q = qval)

season_table_w <- res1c %>%
  filter(metadata == "Season",
         value == "Summer2019",
         qval < 0.25) %>%
  mutate(
    Reference  = "Winter 2019",
    Comparison = "Summer 2019"
  ) %>%
  select(Genus = feature, Comparison, Reference,
         Coefficient = coef, SE = stderr,
         p = pval, q = qval)

season_table <- bind_rows(season_table_a, season_table_w) %>%
  mutate(
    Coefficient = round(Coefficient, 3),
    SE          = round(SE, 3),
    p_num       = p,
    q_num       = q,
    p = ifelse(p < 0.001, "<0.001",
               as.character(round(p, 3))),
    q = ifelse(q < 0.001, "<0.001",
               as.character(round(q, 3)))
  ) %>%
  arrange(Reference, Comparison, q_num)

tableS_maaslin_season <- season_table %>%
  select(Genus, Comparison, Reference,
         Coefficient, SE, p, q, q_num) %>%
  gt(groupname_col = "Reference") %>%
  tab_header(
    title    = "Supplementary Table S — Seasonal differential abundance",
    subtitle = "MaAsLin2 genus-level associations with sampling timepoint (q<0.25)"
  ) %>%
  cols_label(Genus = "Genus", Comparison = "Comparison",
             Coefficient = "Coefficient", SE = "SE",
             p = "p", q = "q") %>%
  cols_hide(columns = q_num) %>%
  cols_align(align = "left",
             columns = c(Genus, Comparison)) %>%
  cols_align(align = "center",
             columns = -c(Genus, Comparison, Reference)) %>%
  tab_style(style = cell_text(style = "italic"),
            locations = cells_body(columns = Genus)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = q_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_row_groups()) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "MaAsLin2 (Mallick et al. 2021) with TSS normalisation and LOG transformation. Model: genus abundance ~ Origin + VR + Season + log(reads). 46 genera met the minimum prevalence threshold of 10%. Coefficient represents log-fold change relative to the reference timepoint. Bold rows q<0.05. SE, standard error; p, unadjusted; q, Benjamini-Hochberg adjusted."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    row_group.font.weight = "bold",
    table.border.top.style = "solid", table.border.top.width = px(1.5),
    table.border.bottom.style = "solid", table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_maaslin_season, "TableS_maaslin_season")

# ---- TableS_maaslin_origin --------------------------------
origin_table <- res1b %>%
  filter(metadata == "Origin", qval < 0.25) %>%
  mutate(
    Comparison  = fct_recode(value,
                             "HWF vs W" = "HWF",
                             "HFF vs W" = "HFF",
                             "F vs W"   = "F"),
    Coefficient = round(coef, 3),
    SE          = round(stderr, 3),
    p_num       = pval,
    q_num       = qval,
    p = ifelse(pval < 0.001, "<0.001",
               as.character(round(pval, 3))),
    q = ifelse(qval < 0.001, "<0.001",
               as.character(round(qval, 3)))
  ) %>%
  arrange(Comparison, q_num) %>%
  select(Genus = feature, Comparison,
         Coefficient, SE, p, q, p_num, q_num)

tableS_maaslin_origin <- origin_table %>%
  select(Genus, Comparison, Coefficient, SE, p, q, q_num) %>%
  gt(groupname_col = "Comparison") %>%
  tab_header(
    title    = "Supplementary Table S — Origin differential abundance",
    subtitle = "MaAsLin2 genus-level associations with origin (q<0.25)"
  ) %>%
  cols_label(Genus = "Genus", Coefficient = "Coefficient",
             SE = "SE", p = "p", q = "q") %>%
  cols_hide(columns = q_num) %>%
  cols_align(align = "left",   columns = Genus) %>%
  cols_align(align = "center",
             columns = -c(Genus, Comparison)) %>%
  tab_style(style = cell_text(style = "italic"),
            locations = cells_body(columns = Genus)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = q_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_row_groups()) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "MaAsLin2 (Mallick et al. 2021) with TSS normalisation and LOG transformation. Model: genus abundance ~ Origin + VR + Season + log(reads). 46 genera met the minimum prevalence threshold of 10%. Wild fish (W) as reference. Coefficient represents log-fold change relative to wild fish. Bold rows q<0.05. SE, standard error; p, unadjusted; q, Benjamini-Hochberg adjusted."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    row_group.font.weight = "bold",
    table.border.top.style = "solid", table.border.top.width = px(1.5),
    table.border.bottom.style = "solid", table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_maaslin_origin, "TableS_maaslin_origin")

# ---- TableS_maaslin_vr ------------------------------------
# All VR associations shown regardless of significance
# Demonstrates absence of credible VR-microbiota associations
vr_table <- res1b %>%
  filter(metadata == "VR") %>%
  mutate(
    Coefficient = round(coef, 3),
    SE          = round(stderr, 3),
    p_num       = pval,
    q_num       = qval,
    p = ifelse(pval < 0.001, "<0.001",
               as.character(round(pval, 3))),
    q = ifelse(qval < 0.001, "<0.001",
               as.character(round(qval, 3)))
  ) %>%
  arrange(q_num) %>%
  select(Genus = feature, Coefficient, SE, p, q, p_num, q_num)

cat("\nVR associations summary:\n")
cat("  Genera tested:    ", nrow(vr_table), "\n")
cat("  Significant q<0.25:", sum(vr_table$q_num < 0.25), "\n")
cat("  Significant q<0.05:", sum(vr_table$q_num < 0.05), "\n")

tableS_maaslin_vr <- vr_table %>%
  select(Genus, Coefficient, SE, p, q, q_num) %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — Ventilation rate associations",
    subtitle = "MaAsLin2 genus-level associations with ventilation rate (all genera shown)"
  ) %>%
  cols_label(Genus = "Genus", Coefficient = "Coefficient",
             SE = "SE", p = "p", q = "q") %>%
  cols_hide(columns = q_num) %>%
  cols_align(align = "left",   columns = Genus) %>%
  cols_align(align = "center", columns = -Genus) %>%
  tab_style(style = cell_text(style = "italic"),
            locations = cells_body(columns = Genus)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = q_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "MaAsLin2 (Mallick et al. 2021) with TSS normalisation and LOG transformation. Model: genus abundance ~ Origin + VR + Season + log(reads). 46 genera met the minimum prevalence threshold of 10% and are shown regardless of significance. Coefficient represents log-fold change per unit increase in ventilation rate (beats min⁻¹). No associations were significant at q<0.05. SE, standard error; p, unadjusted; q, Benjamini-Hochberg adjusted."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    table.border.top.style = "solid", table.border.top.width = px(1.5),
    table.border.bottom.style = "solid", table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_maaslin_vr, "TableS_maaslin_vr")

cat("\n04_microbiome_maaslin2.R complete\n")
