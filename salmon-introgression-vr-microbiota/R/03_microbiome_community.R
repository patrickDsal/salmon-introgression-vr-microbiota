# =============================================================
# 03_microbiome_community.R
# Gut bacterial community analysis
# Alpha diversity, beta diversity, water-gut overlap,
# respirometry water validation
# =============================================================
# Depends on: 00_setup.R, 02_microbiome_QC.R (run first)
# Input:      data/processed/ps_gut_final.rds
#             data/processed/ps_river.rds
#             data/processed/ps_respi.rds
#             data/processed/shared_gut_river_asvs.rds
#             data/processed/water_proportion.rds
# Outputs:    outputs/figures/Fig_diversity.pdf/.svg
#             outputs/figures/FigS_alpha_supp.pdf/.svg
#             outputs/figures/FigS_water_proportion.pdf/.svg
#             outputs/figures/FigS_respi_ordination.pdf/.svg
#             outputs/tables/TableS_gut_community.html/.docx
#             outputs/tables/TableS_water_community.html/.docx
#             outputs/tables/TableS_overlap.html/.docx
#             outputs/tables/TableS_alpha_anova.html/.docx
#             outputs/tables/TableS_alpha_posthoc.html/.docx
#             outputs/tables/TableS_beta_permanova.html/.docx
#             outputs/tables/TableS_beta_pairwise.html/.docx
#             outputs/tables/TableS_beta_permdisp.html/.docx
#             outputs/tables/TableS_beta_seasonal.html/.docx
# =============================================================

source("R/00_setup.R")

library(phyloseq)
library(vegan)
library(ggrepel)

# =============================================================
# 1. LOAD DATA
# =============================================================

ps_gut_final <- readRDS("data/processed/ps_gut_final.rds")
ps_river     <- readRDS("data/processed/ps_river.rds")
ps_respi     <- readRDS("data/processed/ps_respi.rds")
shared_asvs  <- readRDS("data/processed/shared_gut_river_asvs.rds")
water_proportion <- readRDS("data/processed/water_proportion.rds")

cat("Gut final:  ", nsamples(ps_gut_final), "samples |",
    ntaxa(ps_gut_final), "ASVs\n")
cat("River:      ", nsamples(ps_river), "samples\n")
cat("Respi:      ", nsamples(ps_respi), "samples\n")
cat("Shared ASVs:", length(shared_asvs), "\n")

# =============================================================
# 2. COMMUNITY CHARACTERISATION — Genus level
# =============================================================

# ---- River water — singleton removal ----------------------
ps_river_filtered <- prune_taxa(
  taxa_sums(ps_river) > 0 &
    rowSums(otu_table(ps_river) > 0) >= 2,
  ps_river
)

# ---- Gut genus agglomeration ------------------------------
ps_gut_genus <- tax_glom(ps_gut_final,
                         taxrank = "Genus",
                         NArm = FALSE)

ps_gut_genus_rel <- transform_sample_counts(
  ps_gut_genus,
  function(x) x / sum(x) * 100
)

gut_genus_long <- psmelt(ps_gut_genus_rel) %>%
  mutate(
    Season = fct_relevel(Season,
                         "Autumn2018", "Winter2019",
                         "Summer2019", "Autumn2019"),
    Genus = case_when(
      !is.na(Genus) ~ Genus,
      is.na(Genus) & !is.na(Family) ~
        paste0("Unclassified ", Family),
      TRUE ~ "Unclassified"
    )
  )

# Top 20 gut genera
top_genera_gut <- gut_genus_long %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean_abund)) %>%
  head(20) %>%
  pull(Genus)

# ---- River water genus agglomeration ----------------------
ps_river_genus <- tax_glom(ps_river_filtered,
                           taxrank = "Genus",
                           NArm = FALSE)

ps_river_genus_rel <- transform_sample_counts(
  ps_river_genus,
  function(x) x / sum(x) * 100
)

river_genus_long <- psmelt(ps_river_genus_rel) %>%
  mutate(
    Season = fct_relevel(Season,
                         "Autumn2018", "Winter2019",
                         "Summer2019", "Autumn2019"),
    Genus = case_when(
      !is.na(Genus) ~ Genus,
      is.na(Genus) & !is.na(Family) ~
        paste0("Unclassified ", Family),
      TRUE ~ "Unclassified"
    )
  )

# Top 20 river genera
top_genera_river <- river_genus_long %>%
  group_by(Genus) %>%
  summarise(mean_abund = mean(Abundance), .groups = "drop") %>%
  arrange(desc(mean_abund)) %>%
  head(20) %>%
  pull(Genus)

cat("\nGenera in both gut and river top 20:\n")
print(intersect(top_genera_gut, top_genera_river))

# =============================================================
# 3. COMMUNITY TABLES
# =============================================================

# ---- TableS_gut_community ---------------------------------
gut_community_table <- gut_genus_long %>%
  filter(Genus %in% top_genera_gut) %>%
  group_by(Season, Genus) %>%
  summarise(
    mean_abund = mean(Abundance),
    sd_abund   = sd(Abundance),
    .groups    = "drop"
  ) %>%
  mutate(
    value  = sprintf("%.2f ± %.2f", mean_abund, sd_abund),
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019")
  ) %>%
  select(Season, Genus, value) %>%
  pivot_wider(names_from = Season, values_from = value) %>%
  left_join(
    gut_genus_long %>%
      group_by(Genus) %>%
      summarise(overall_mean = mean(Abundance),
                .groups = "drop"),
    by = "Genus"
  ) %>%
  arrange(desc(overall_mean)) %>%
  select(-overall_mean)

tableS_gut_community <- gut_community_table %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — Gut microbiota community characterisation",
    subtitle = "Mean ± SD relative abundance (%) of the 20 most abundant genera per sampling timepoint"
  ) %>%
  tab_spanner(
    label   = "Mean ± SD relative abundance (%)",
    columns = c("Autumn 2018", "Winter 2019",
                "Summer 2019", "Autumn 2019")
  ) %>%
  cols_align(align = "left",   columns = Genus) %>%
  cols_align(align = "center", columns = -Genus) %>%
  tab_style(
    style     = cell_text(style = "italic"),
    locations = cells_body(columns = Genus)
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "Relative abundance calculated per sample then averaged across all samples within each sampling timepoint. Only the 20 most abundant genera across all gut samples are shown. Genera present in fewer than two samples or with fewer than ten total reads were excluded prior to analysis."
  ) %>%
  tab_options(
    table.font.size                   = 10,
    heading.title.font.size           = 11,
    heading.subtitle.font.size        = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_gut_community, "TableS_gut_community")

# ---- TableS_water_community -------------------------------
water_community_table <- river_genus_long %>%
  filter(Genus %in% top_genera_river) %>%
  group_by(Season, Genus) %>%
  summarise(
    mean_abund = mean(Abundance),
    sd_abund   = sd(Abundance),
    .groups    = "drop"
  ) %>%
  mutate(
    value  = sprintf("%.2f ± %.2f", mean_abund, sd_abund),
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019")
  ) %>%
  select(Season, Genus, value) %>%
  pivot_wider(names_from  = Season,
              values_from = value,
              values_fill = "0.00 ± 0.00") %>%
  left_join(
    river_genus_long %>%
      group_by(Genus) %>%
      summarise(overall_mean = mean(Abundance),
                .groups = "drop"),
    by = "Genus"
  ) %>%
  arrange(desc(overall_mean)) %>%
  select(-overall_mean)

tableS_water_community <- water_community_table %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — River water community characterisation",
    subtitle = "Mean ± SD relative abundance (%) of the 20 most abundant genera per sampling timepoint"
  ) %>%
  tab_spanner(
    label   = "Mean ± SD relative abundance (%)",
    columns = c("Autumn 2018", "Winter 2019",
                "Summer 2019", "Autumn 2019")
  ) %>%
  cols_align(align = "left",   columns = Genus) %>%
  cols_align(align = "center", columns = -Genus) %>%
  tab_style(
    style     = cell_text(style = "italic"),
    locations = cells_body(columns = Genus)
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "Relative abundance calculated per sample then averaged across all river water samples within each sampling timepoint. Only the 20 most abundant genera are shown. Singleton ASVs were removed prior to analysis."
  ) %>%
  tab_options(
    table.font.size                   = 10,
    heading.title.font.size           = 11,
    heading.subtitle.font.size        = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_water_community, "TableS_water_community")

# ---- TableS_overlap ---------------------------------------

gut_otu   <- as.data.frame(otu_table(ps_gut_final))
gut_rel   <- sweep(gut_otu, 2, colSums(gut_otu), "/") * 100
water_otu <- as.data.frame(otu_table(ps_river))
water_rel <- sweep(water_otu, 2, colSums(water_otu), "/") * 100

# Taxonomy for shared ASVs
tax_df <- tax_table(ps_gut_final) %>%
  as.data.frame() %>%
  rownames_to_column("ASV_ID") %>%
  filter(ASV_ID %in% shared_asvs) %>%
  mutate(
    Genus_plot = case_when(
      !is.na(Genus) ~ Genus,
      is.na(Genus) & !is.na(Family) ~
        paste0("Unclassified ", Family),
      is.na(Genus) & is.na(Family) & !is.na(Order) ~
        paste0("Unclassified ", Order),
      TRUE ~ "Unclassified"
    )
  ) %>%
  select(ASV_ID, Genus_plot)

# ---- Gut — pool shared ASVs to genus level ----------------
gut_genus_pool <- gut_rel[shared_asvs, ] %>%
  as.data.frame() %>%
  rownames_to_column("ASV_ID") %>%
  left_join(tax_df, by = "ASV_ID") %>%
  group_by(Genus_plot) %>%
  summarise(
    N_ASVs = n(),
    across(-ASV_ID, sum),
    .groups = "drop"
  ) %>%
  filter(N_ASVs >= 4)

# Extract N_ASVs before converting to matrix
n_asvs_gut <- gut_genus_pool %>%
  select(Genus_plot, N_ASVs)

gut_genus_mat <- gut_genus_pool %>%
  select(-N_ASVs) %>%
  column_to_rownames("Genus_plot")

# Calculate prevalence, mean and SD
# Only in samples where genus is detected
gut_genus_stats <- data.frame(
  Genus_plot = rownames(gut_genus_mat),
  gut_prev   = rowSums(gut_genus_mat > 0) /
    ncol(gut_genus_mat) * 100,
  gut_mean   = apply(gut_genus_mat, 1,
                     function(x) ifelse(any(x > 0),
                                        mean(x[x > 0]), NA)),
  gut_sd     = apply(gut_genus_mat, 1,
                     function(x) ifelse(sum(x > 0) > 1,
                                        sd(x[x > 0]), NA))
)

# ---- Water — pool shared ASVs to genus level --------------
water_genus_pool <- water_rel[shared_asvs, ] %>%
  as.data.frame() %>%
  rownames_to_column("ASV_ID") %>%
  left_join(tax_df, by = "ASV_ID") %>%
  group_by(Genus_plot) %>%
  summarise(
    N_ASVs = n(),
    across(-ASV_ID, sum),
    .groups = "drop"
  ) %>%
  filter(N_ASVs >= 4)

water_genus_mat <- water_genus_pool %>%
  select(-N_ASVs) %>%
  column_to_rownames("Genus_plot")

# Calculate prevalence, mean and SD
# Only in samples where genus is detected
water_genus_stats <- data.frame(
  Genus_plot  = rownames(water_genus_mat),
  water_prev  = rowSums(water_genus_mat > 0) /
    ncol(water_genus_mat) * 100,
  water_mean  = apply(water_genus_mat, 1,
                      function(x) ifelse(any(x > 0),
                                         mean(x[x > 0]), NA)),
  water_sd    = apply(water_genus_mat, 1,
                      function(x) ifelse(sum(x > 0) > 1,
                                         sd(x[x > 0]), NA))
)

# ---- Join and build table ---------------------------------
overlap_genus <- gut_genus_stats %>%
  left_join(water_genus_stats, by = "Genus_plot") %>%
  left_join(n_asvs_gut,        by = "Genus_plot") %>%
  arrange(desc(N_ASVs)) %>%
  mutate(
    `Gut prevalence (%)`                  =
      round(gut_prev, 1),
    `Gut rel. abund. when present (%)`    =
      sprintf("%.2f ± %.2f",
              gut_mean, gut_sd),
    `Water prevalence (%)`                =
      round(water_prev, 1),
    `Water rel. abund. when present (%)` =
      sprintf("%.2f ± %.2f",
              water_mean, water_sd)
  ) %>%
  select(
    Genus                                 = Genus_plot,
    `N ASVs`                              = N_ASVs,
    `Gut prevalence (%)`,
    `Gut rel. abund. when present (%)`,
    `Water prevalence (%)`,
    `Water rel. abund. when present (%)`
  )

cat("Overlap genus table:\n")
as.data.frame(overlap_genus)

# ---- gt table ---------------------------------------------
tableS_overlap <- overlap_genus %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — Gut-river water microbiota overlap",
    subtitle = "Genera with four or more ASVs shared between gut and river water samples"
  ) %>%
  tab_spanner(
    label   = "Gut samples",
    columns = c(`Gut prevalence (%)`,
                `Gut rel. abund. when present (%)`)
  ) %>%
  tab_spanner(
    label   = "River water samples",
    columns = c(`Water prevalence (%)`,
                `Water rel. abund. when present (%)`)
  ) %>%
  cols_align(align = "left",   columns = Genus) %>%
  cols_align(align = "center", columns = -Genus) %>%
  tab_style(
    style     = cell_text(style = "italic"),
    locations = cells_body(columns = Genus)
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "A total of 351 ASVs (30.1% of all gut ASVs) were shared between gut and river water samples. Only genera represented by four or more shared ASVs are shown. N ASVs, number of shared ASVs within each genus. For each genus, relative abundance was calculated by summing the relative abundances of all shared ASVs within that genus per sample. Mean ± SD relative abundance is reported across samples in which the genus was detected, excluding samples where all shared ASVs were absent. Prevalence shown as percentage of samples in which at least one shared ASV of that genus was detected."
  ) %>%
  tab_options(
    table.font.size                   = 10,
    heading.title.font.size           = 11,
    heading.subtitle.font.size        = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_overlap, "TableS_overlap")

# =============================================================
# 4. WATER PROPORTION FIGURE
# =============================================================

water_prop_plot <- water_proportion %>%
  mutate(
    Origin = factor(Origin, levels = c("W", "HWF", "HFF", "F")),
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019")
  )

fig_water_prop <- ggplot(
  water_prop_plot,
  aes(x = Origin, y = water_prop,
      fill = Origin, colour = Origin)
) +
  geom_point(
    position = position_jitter(width = 0.08, seed = 42),
    size = 1.2, alpha = 0.5, shape = 16
  ) +
  ggdist::stat_halfeye(
    adjust = 0.5, width = 0.5,
    justification = -0.4, alpha = 0.6,
    .width = 0, point_colour = NA
  ) +
  geom_boxplot(
    width = 0.12, outlier.shape = NA,
    linewidth = 0.4, colour = "grey30", alpha = 0.15
  ) +
  scale_fill_manual(values = pal_origin, name = "Origin") +
  scale_colour_manual(values = pal_origin, name = "Origin") +
  scale_y_continuous(
    name   = "Water-derived reads (%)",
    limits = c(0, 100),
    breaks = seq(0, 100, by = 25)
  ) +
  labs(x = "Origin") +
  facet_wrap(~ Season, nrow = 1) +
  nature_theme +
  theme(
    legend.position = "none",
    strip.text      = element_text(size = 8, face = "bold")
  )

save_fig(fig_water_prop, "FigS_water_proportion",
         width = 180, height = 100)

# =============================================================
# 5. RESPIROMETRY WATER PCoA
# =============================================================

# Subset to Winter 2019
ps_winter_gut <- prune_samples(
  sample_data(ps_gut_final)$Season == "Winter2019",
  ps_gut_final)
ps_winter_gut <- prune_taxa(
  taxa_sums(ps_winter_gut) > 0, ps_winter_gut)

# Use unfiltered noneg object for water samples
# Load if available, otherwise note this requires ps_noneg
# from 02_microbiome_QC.R
ps_winter_river <- prune_samples(
  sample_data(ps_river)$Season == "Winter2019",
  ps_river)
ps_winter_river <- prune_taxa(
  taxa_sums(ps_winter_river) > 0, ps_winter_river)

ps_winter_respi <- prune_taxa(
  taxa_sums(ps_respi) > 0, ps_respi)

# Merge
ps_winter_all <- merge_phyloseq(
  ps_winter_gut, ps_winter_river, ps_winter_respi)
ps_winter_all <- prune_taxa(
  taxa_sums(ps_winter_all) > 0, ps_winter_all)

# Relative abundance and PCoA
ps_winter_rel <- transform_sample_counts(
  ps_winter_all, function(x) x / sum(x))

bc_dist_respi <- phyloseq::distance(
  ps_winter_rel, method = "bray")
pcoa_respi <- ordinate(
  ps_winter_rel, method = "PCoA",
  distance = bc_dist_respi)

eig_respi <- pcoa_respi$values$Eigenvalues
var_exp_respi <- round(
  eig_respi / sum(eig_respi[eig_respi > 0]) * 100, 1)

# PCoA dataframe
pcoa_respi_df <- data.frame(
  sample      = sample_names(ps_winter_all),
  PC1         = pcoa_respi$vectors[, 1],
  PC2         = pcoa_respi$vectors[, 2],
  Environment = sample_data(ps_winter_all)$Environment
) %>%
  mutate(
    Environment = factor(Environment,
                         levels = c("Gut",
                                    "Water_River",
                                    "Water_Respi"),
                         labels = c("Gut",
                                    "River water",
                                    "Respi water"))
  )

pal_respi <- c(
  "Gut"        = "#C1440E",
  "River water"= "#4A90D9",
  "Respi water"= "#89ACB8"
)

# Centroids and convex hulls
centroids_respi <- pcoa_respi_df %>%
  group_by(Environment) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2),
            .groups = "drop")

hulls_respi <- pcoa_respi_df %>%
  filter(Environment != "Gut") %>%
  group_by(Environment) %>%
  slice(chull(PC1, PC2)) %>%
  ungroup()

fig_respi_pcoa <- ggplot(
  pcoa_respi_df,
  aes(x = PC1, y = PC2,
      colour = Environment,
      fill   = Environment,
      shape  = Environment)
) +
  stat_ellipse(
    data      = pcoa_respi_df %>%
      filter(Environment == "Gut"),
    geom      = "polygon",
    alpha     = 0.08,
    linewidth = 0.4,
    level     = 0.95
  ) +
  geom_polygon(
    data        = hulls_respi,
    aes(group   = Environment),
    alpha       = 0.15,
    linewidth   = 0.4,
    show.legend = FALSE
  ) +
  geom_point(
    data  = pcoa_respi_df %>%
      filter(Environment == "Gut"),
    size = 1.5, alpha = 0.3
  ) +
  geom_point(
    data  = pcoa_respi_df %>%
      filter(Environment != "Gut"),
    size = 2.5, alpha = 0.9
  ) +
  ggrepel::geom_label_repel(
    data        = centroids_respi,
    aes(label   = Environment),
    size        = 2.5,
    fontface    = "bold",
    fill        = "white",
    alpha       = 0.8,
    box.padding = 0.5,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = pal_respi,
                      name   = "Sample type") +
  scale_fill_manual(values   = pal_respi,
                    name     = "Sample type") +
  scale_shape_manual(
    values = c("Gut" = 16, "River water" = 17,
               "Respi water" = 15),
    name   = "Sample type"
  ) +
  labs(
    x = paste0("PC1 (", var_exp_respi[1], "%)"),
    y = paste0("PC2 (", var_exp_respi[2], "%)")
  ) +
  nature_theme +
  theme(legend.position = "none")

save_fig(fig_respi_pcoa, "FigS_respi_ordination",
         width = 120, height = 100)

# =============================================================
# 6. ALPHA DIVERSITY
# =============================================================

# ---- Raw counts -------------------------------------------
alpha_raw <- estimate_richness(
  ps_gut_final,
  measures = c("Observed", "Shannon")
) %>%
  rownames_to_column("sample") %>%
  mutate(Evenness = Shannon / log(Observed)) %>%
  left_join(
    data.frame(
      sample      = sample_names(ps_gut_final),
      Origin      = sample_data(ps_gut_final)$Origin,
      Season      = sample_data(ps_gut_final)$Season,
      total_reads = sample_sums(ps_gut_final)
    ),
    by = "sample"
  ) %>%
  mutate(
    log_reads = log(total_reads),
    Origin    = factor(Origin,
                       levels = c("W", "HWF", "HFF", "F")),
    Season    = factor(Season,
                       levels = c("Autumn2018", "Winter2019",
                                  "Summer2019", "Autumn2019"))
  )

# ---- Rarefied (10,000 reads, 100 iterations) ---------------
set.seed(42)
alpha_list <- vector("list", 100)

for (i in 1:100) {
  ps_rare <- rarefy_even_depth(
    ps_gut_final,
    sample.size = 10000,
    rngseed     = i,
    verbose     = FALSE,
    replace     = FALSE
  )
  alpha_list[[i]] <- estimate_richness(
    ps_rare, measures = c("Observed", "Shannon")
  ) %>%
    rownames_to_column("sample")
}

alpha_rare <- bind_rows(alpha_list) %>%
  group_by(sample) %>%
  summarise(
    Observed = mean(Observed),
    Shannon  = mean(Shannon),
    .groups  = "drop"
  ) %>%
  mutate(Evenness = Shannon / log(Observed)) %>%
  left_join(
    data.frame(
      sample = sample_names(ps_gut_final),
      Origin = sample_data(ps_gut_final)$Origin,
      Season = sample_data(ps_gut_final)$Season
    ),
    by = "sample"
  ) %>%
  mutate(
    Origin = factor(Origin,
                    levels = c("W", "HWF", "HFF", "F")),
    Season = factor(Season,
                    levels = c("Autumn2018", "Winter2019",
                               "Summer2019", "Autumn2019"))
  )

cat("Rarefied alpha diversity samples:", nrow(alpha_rare), "\n")

# ---- Models -----------------------------------------------
mod_observed_raw  <- lm(Observed ~ Season * Origin + log_reads,
                        data = alpha_raw)
mod_shannon_raw   <- lm(Shannon  ~ Season * Origin + log_reads,
                        data = alpha_raw)
mod_evenness_raw  <- lm(Evenness ~ Season * Origin + log_reads,
                        data = alpha_raw)

mod_observed_rare <- lm(Observed ~ Season * Origin,
                        data = alpha_rare)
mod_shannon_rare  <- lm(Shannon  ~ Season * Origin,
                        data = alpha_rare)
mod_evenness_rare <- lm(Evenness ~ Season * Origin,
                        data = alpha_rare)

cat("\nShannon rarefied ANOVA:\n")
print(Anova(mod_shannon_rare, type = 3))

# Shannon post-hoc
emm_shannon_rare <- emmeans(mod_shannon_rare, ~ Season)
cat("\nShannon post-hoc:\n")
print(pairs(emm_shannon_rare, adjust = "tukey"))

# Season means
cat("\nShannon means by season:\n")
alpha_rare %>%
  group_by(Season) %>%
  summarise(
    mean = round(mean(Shannon), 3),
    sd   = round(sd(Shannon),   3),
    .groups = "drop"
  ) %>%
  as.data.frame() %>%
  print()

# =============================================================
# 7. ALPHA DIVERSITY TABLES
# =============================================================

extract_anova <- function(mod, metric, approach) {
  anova_res <- Anova(mod, type = 3)
  data.frame(
    Metric   = metric,
    Approach = approach,
    Term     = rownames(anova_res),
    F        = round(anova_res$`F value`, 3),
    df1      = anova_res$Df,
    p        = round(anova_res$`Pr(>F)`, 4)
  ) %>%
    filter(!Term %in% c("(Intercept)", "Residuals"))
}

alpha_anova <- bind_rows(
  extract_anova(mod_observed_raw,  "Observed ASVs", "Raw counts"),
  extract_anova(mod_shannon_raw,   "Shannon",       "Raw counts"),
  extract_anova(mod_evenness_raw,  "Evenness",      "Raw counts"),
  extract_anova(mod_observed_rare, "Observed ASVs", "Rarefied"),
  extract_anova(mod_shannon_rare,  "Shannon",       "Rarefied"),
  extract_anova(mod_evenness_rare, "Evenness",      "Rarefied")
) %>%
  mutate(
    Term = case_when(
      Term == "Season:Origin" ~ "Season × Origin",
      Term == "log_reads"     ~ "log(reads)",
      TRUE                    ~ Term
    ),
    p_label = case_when(
      is.na(p)  ~ "",
      p < 0.001 ~ "<0.001",
      TRUE      ~ as.character(p)
    )
  )

tableS_alpha_anova <- alpha_anova %>%
  select(Metric, Approach, Term, F, df1, p, p_label) %>%
  gt(groupname_col = "Metric") %>%
  tab_header(
    title    = "Supplementary Table S — Alpha diversity ANOVA",
    subtitle = "Linear model results for gut bacterial community alpha diversity indices"
  ) %>%
  cols_label(
    Approach = "Approach", Term = "Term",
    F = "F", df1 = "df", p_label = "p"
  ) %>%
  cols_hide(columns = p) %>%
  cols_align(align = "left",   columns = c(Approach, Term)) %>%
  cols_align(align = "center",
             columns = -c(Metric, Approach, Term)) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(rows = p < 0.05)
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "Raw counts models included log-transformed sequencing depth as a covariate. Rarefied models used data rarefied to 10,000 reads per sample averaged across 100 iterations. Type III sums of squares. Bold rows indicate significant effects (p<0.05)."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    row_group.font.weight = "bold",
    table.border.top.style = "solid",
    table.border.top.width = px(1.5),
    table.border.bottom.style = "solid",
    table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_alpha_anova, "TableS_alpha_anova")

# Shannon post-hoc table
shannon_posthoc <- pairs(
  emmeans(mod_shannon_rare, ~ Season),
  adjust = "tukey"
) %>%
  as.data.frame() %>%
  mutate(
    contrast = gsub("Autumn2018", "Autumn 2018", contrast),
    contrast = gsub("Winter2019", "Winter 2019", contrast),
    contrast = gsub("Summer2019", "Summer 2019", contrast),
    contrast = gsub("Autumn2019", "Autumn 2019", contrast),
    estimate = round(estimate, 3),
    SE       = round(SE, 3),
    t.ratio  = round(t.ratio, 3),
    p_num    = p.value,
    p.value  = ifelse(p.value < 0.001, "<0.001",
                      as.character(round(p.value, 3)))
  ) %>%
  select(Contrast = contrast, Estimate = estimate,
         SE, df, `t ratio` = t.ratio,
         p_num, `p adj` = p.value)

tableS_alpha_posthoc <- shannon_posthoc %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — Shannon diversity post-hoc contrasts",
    subtitle = "Pairwise seasonal comparisons — rarefied data, Tukey correction"
  ) %>%
  cols_hide(columns = p_num) %>%
  cols_align(align = "left",   columns = Contrast) %>%
  cols_align(align = "center", columns = -Contrast) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(rows = p_num < 0.05)
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "Estimated marginal means from linear model (Shannon ~ Season × Origin). Tukey correction applied for four seasonal comparisons. Bold rows indicate significant contrasts (p<0.05)."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    table.border.top.style = "solid",
    table.border.top.width = px(1.5),
    table.border.bottom.style = "solid",
    table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_alpha_posthoc, "TableS_alpha_posthoc")

# =============================================================
# 8. ALPHA DIVERSITY FIGURES
# =============================================================

# Shared figure elements
shannon_plot <- alpha_rare %>%
  mutate(
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019")
  )

alpha_supp_plot <- shannon_plot

bg_df_shannon <- data.frame(
  Season = factor(
    c("Autumn 2018", "Winter 2019",
      "Summer 2019", "Autumn 2019"),
    levels = c("Autumn 2018", "Winter 2019",
               "Summer 2019", "Autumn 2019")
  )
)

season_labels_shannon <- c(
  "Autumn 2018" = "Autumn 2018",
  "Winter 2019" = "Winter 2019",
  "Summer 2019" = "Summer 2019",
  "Autumn 2019" = "Autumn 2019"
)

strip_colours_shannon <- strip_themed(
  background_x = elem_list_rect(
    fill = c("#A0522D", "#4A90B8",
             "#E8A020", "#6B2D0F")
  ),
  text_x = elem_list_text(colour = "white", face = "bold")
)

# Helper function for alpha diversity panel
make_alpha_panel <- function(data, y_var, y_label,
                             emm_data, tag_label) {
  ggplot() +
    geom_rect(
      data = bg_df_shannon,
      aes(fill = Season),
      xmin = -Inf, xmax = Inf,
      ymin = -Inf, ymax = Inf,
      alpha = 0.06, inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    scale_fill_manual(
      values = c("Autumn 2018" = "#A0522D",
                 "Winter 2019" = "#4A90B8",
                 "Summer 2019" = "#E8A020",
                 "Autumn 2019" = "#6B2D0F"),
      guide = "none"
    ) +
    ggnewscale::new_scale_fill() +
    geom_jitter(
      data = data,
      aes(x = Origin, y = .data[[y_var]],
          colour = Origin, shape = Origin),
      width = 0.15, size = 1.0, alpha = 0.4
    ) +
    geom_boxplot(
      data = data,
      aes(x = Origin, y = .data[[y_var]],
          fill = Origin, colour = Origin),
      alpha = 0.15, outlier.shape = NA,
      linewidth = 0.5, width = 0.55
    ) +
    geom_point(
      data = emm_data,
      aes(x = Origin, y = emmean,
          colour = Origin, shape = Origin),
      size = 3, stroke = 0.8, fill = "white"
    ) +
    geom_errorbar(
      data = emm_data,
      aes(x = Origin, ymin = lower.CL,
          ymax = upper.CL, colour = Origin),
      width = 0.12, linewidth = 0.5
    ) +
    facet_wrap2(
      ~ Season, nrow = 1,
      labeller = labeller(Season = season_labels_shannon),
      strip    = strip_colours_shannon
    ) +
    scale_colour_manual(values = pal_origin, name = "Origin") +
    scale_fill_manual(values   = pal_origin, name = "Origin") +
    scale_shape_manual(values  = shape_origin, name = "Origin") +
    scale_y_continuous(name = y_label) +
    labs(x = "Origin", tag = tag_label) +
    nature_theme +
    theme(
      legend.position  = "none",
      strip.background = element_blank(),
      axis.text.x      = element_text(angle = 45,
                                      hjust = 1, vjust = 1)
    )
}

# Emmeans
emm_shannon_fig <- emmeans(mod_shannon_rare,
                           ~ Origin | Season) %>%
  as.data.frame() %>%
  mutate(
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019"),
    Origin = factor(Origin, levels = c("W", "HWF", "HFF", "F"))
  )

emm_observed_fig <- emmeans(mod_observed_rare,
                            ~ Origin | Season) %>%
  as.data.frame() %>%
  mutate(
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019"),
    Origin = factor(Origin, levels = c("W", "HWF", "HFF", "F"))
  )

emm_evenness_fig <- emmeans(mod_evenness_rare,
                            ~ Origin | Season) %>%
  as.data.frame() %>%
  mutate(
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019"),
    Origin = factor(Origin, levels = c("W", "HWF", "HFF", "F"))
  )

fig_shannon <- make_alpha_panel(
  shannon_plot, "Shannon",
  "Shannon diversity index",
  emm_shannon_fig, NULL
) + theme(legend.position = "right")

fig_observed <- make_alpha_panel(
  alpha_supp_plot, "Observed",
  "Observed ASVs",
  emm_observed_fig, "a"
)

fig_evenness <- make_alpha_panel(
  alpha_supp_plot, "Evenness",
  "Pielou's evenness",
  emm_evenness_fig, "b"
)

fig_alpha_supp <- fig_observed / fig_evenness

save_fig(fig_alpha_supp, "FigS_alpha_supp",
         width = 180, height = 180)

# =============================================================
# 9. BETA DIVERSITY
# =============================================================

otu_df  <- as.data.frame(t(otu_table(ps_gut_final)))

meta_beta <- data.frame(
  sample = sample_names(ps_gut_final),
  Origin = sample_data(ps_gut_final)$Origin,
  Season = sample_data(ps_gut_final)$Season
) %>%
  mutate(
    Origin = factor(Origin, levels = c("W", "HWF", "HFF", "F")),
    Season = factor(Season,
                    levels = c("Autumn2018", "Winter2019",
                               "Summer2019", "Autumn2019"))
  )

# Bray-Curtis
otu_rel <- otu_df / rowSums(otu_df)
bc_dist <- vegdist(otu_rel, method = "bray")

# Aitchison
otu_clr <- log(otu_df + 1) - rowMeans(log(otu_df + 1))
ait_dist <- vegdist(otu_clr, method = "euclidean")

# PERMANOVA — main effects
set.seed(42)
perm_bc_main <- adonis2(
  bc_dist ~ Season + Origin,
  data = meta_beta, permutations = 999, by = "margin")

set.seed(42)
perm_ait_main <- adonis2(
  ait_dist ~ Season + Origin,
  data = meta_beta, permutations = 999, by = "margin")

cat("\nPERMANOVA Bray-Curtis:\n")
print(perm_bc_main)
cat("\nPERMANOVA Aitchison:\n")
print(perm_ait_main)

# PERMDISP
disp_bc_season  <- betadisper(bc_dist, meta_beta$Season)
disp_bc_origin  <- betadisper(bc_dist, meta_beta$Origin)
disp_ait_season <- betadisper(ait_dist, meta_beta$Season)
disp_ait_origin <- betadisper(ait_dist, meta_beta$Origin)

# Pairwise PERMANOVA — origin
origins <- levels(meta_beta$Origin)
pairs_orig <- combn(origins, 2, simplify = FALSE)

pair_results_bc  <- list()
pair_results_ait <- list()

for (p in pairs_orig) {
  meta_pair <- meta_beta %>% filter(Origin %in% p)
  idx       <- which(meta_beta$Origin %in% p)
  bc_pair   <- as.dist(as.matrix(bc_dist)[idx, idx])
  ait_pair  <- as.dist(as.matrix(ait_dist)[idx, idx])
  pair_name <- paste(p, collapse = " vs ")

  set.seed(42)
  res_bc <- adonis2(bc_pair ~ Origin,
                    data = meta_pair,
                    permutations = 999, by = "margin")
  set.seed(42)
  res_ait <- adonis2(ait_pair ~ Origin,
                     data = meta_pair,
                     permutations = 999, by = "margin")

  pair_results_bc[[pair_name]]  <- data.frame(
    pair = pair_name, F = round(res_bc$F[1], 3),
    R2 = round(res_bc$R2[1], 4), p_value = res_bc$`Pr(>F)`[1])
  pair_results_ait[[pair_name]] <- data.frame(
    pair = pair_name, F = round(res_ait$F[1], 3),
    R2 = round(res_ait$R2[1], 4), p_value = res_ait$`Pr(>F)`[1])
}

results_bc <- bind_rows(pair_results_bc) %>%
  mutate(p_adj = p.adjust(p_value, method = "bonferroni"),
         sig = case_when(p_adj < 0.001 ~ "***",
                         p_adj < 0.01  ~ "**",
                         p_adj < 0.05  ~ "*",
                         TRUE          ~ "ns"))

results_ait <- bind_rows(pair_results_ait) %>%
  mutate(p_adj = p.adjust(p_value, method = "bonferroni"),
         sig = case_when(p_adj < 0.001 ~ "***",
                         p_adj < 0.01  ~ "**",
                         p_adj < 0.05  ~ "*",
                         TRUE          ~ "ns"))

cat("\nPairwise BC:\n"); print(as.data.frame(results_bc))
cat("\nPairwise Aitchison:\n"); print(as.data.frame(results_ait))

# Season-specific pairwise
seasons <- levels(meta_beta$Season)
all_season_pairs     <- list()
all_season_pairs_ait <- list()

for (s in seasons) {
  meta_s <- meta_beta %>% filter(Season == s)
  idx    <- which(meta_beta$Season == s)
  bc_s   <- as.dist(as.matrix(bc_dist)[idx, idx])
  ait_s  <- as.dist(as.matrix(ait_dist)[idx, idx])
  pair_res_bc  <- list()
  pair_res_ait <- list()

  for (p in pairs_orig) {
    meta_sp <- meta_s %>% filter(Origin %in% p)
    idx_p   <- which(meta_s$Origin %in% p)
    bc_sp   <- as.dist(as.matrix(bc_s)[idx_p, idx_p])
    ait_sp  <- as.dist(as.matrix(ait_s)[idx_p, idx_p])
    pname   <- paste(p, collapse = " vs ")

    set.seed(42)
    res_bc  <- adonis2(bc_sp  ~ Origin, data = meta_sp,
                       permutations = 999, by = "margin")
    set.seed(42)
    res_ait <- adonis2(ait_sp ~ Origin, data = meta_sp,
                       permutations = 999, by = "margin")

    pair_res_bc[[pname]]  <- data.frame(
      Season = s, pair = pname,
      F = round(res_bc$F[1], 3),
      R2 = round(res_bc$R2[1], 4),
      p_value = res_bc$`Pr(>F)`[1])
    pair_res_ait[[pname]] <- data.frame(
      Season = s, pair = pname,
      F = round(res_ait$F[1], 3),
      R2 = round(res_ait$R2[1], 4),
      p_value = res_ait$`Pr(>F)`[1])
  }

  all_season_pairs[[s]] <- bind_rows(pair_res_bc) %>%
    mutate(p_adj = p.adjust(p_value, method = "bonferroni"),
           sig = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01  ~ "**",
                           p_adj < 0.05  ~ "*",
                           TRUE          ~ "ns"))
  all_season_pairs_ait[[s]] <- bind_rows(pair_res_ait) %>%
    mutate(p_adj = p.adjust(p_value, method = "bonferroni"),
           sig = case_when(p_adj < 0.001 ~ "***",
                           p_adj < 0.01  ~ "**",
                           p_adj < 0.05  ~ "*",
                           TRUE          ~ "ns"))
}

# =============================================================
# 10. BETA DIVERSITY TABLES
# =============================================================

beta_permanova <- bind_rows(
  data.frame(
    Metric = "Bray-Curtis",
    Term   = c("Season", "Origin"),
    F      = round(perm_bc_main$F[1:2], 3),
    R2     = round(perm_bc_main$R2[1:2], 4),
    p_num  = perm_bc_main$`Pr(>F)`[1:2]
  ),
  data.frame(
    Metric = "Aitchison",
    Term   = c("Season", "Origin"),
    F      = round(perm_ait_main$F[1:2], 3),
    R2     = round(perm_ait_main$R2[1:2], 4),
    p_num  = perm_ait_main$`Pr(>F)`[1:2]
  )
) %>%
  mutate(p_label = ifelse(p_num < 0.001, "<0.001",
                          as.character(round(p_num, 3))))

tableS_beta_permanova <- beta_permanova %>%
  select(Metric, Term, F, R2, p_num, p_label) %>%
  gt(groupname_col = "Metric") %>%
  tab_header(
    title    = "Supplementary Table S — Beta diversity PERMANOVA",
    subtitle = "Permutational multivariate analysis of variance"
  ) %>%
  cols_label(Term = "Term", F = "F",
             R2 = "R²", p_label = "p") %>%
  cols_hide(columns = p_num) %>%
  cols_align(align = "left",   columns = Term) %>%
  cols_align(align = "center", columns = -c(Metric, Term)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = p_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_row_groups()) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "PERMANOVA with 999 permutations and marginal Type III effects (adonis2, vegan). Bray-Curtis on relative abundance. Aitchison as Euclidean distance on CLR-transformed data (pseudocount=1). n=250. Bold rows p<0.05."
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

save_table(tableS_beta_permanova, "TableS_beta_permanova")

pairwise_combined <- results_bc %>%
  rename(F_bc = F, R2_bc = R2,
         p_raw_bc = p_value, p_adj_bc = p_adj,
         sig_bc = sig) %>%
  left_join(
    results_ait %>%
      rename(F_ait = F, R2_ait = R2,
             p_raw_ait = p_value, p_adj_ait = p_adj,
             sig_ait = sig) %>%
      select(pair, F_ait, R2_ait, p_adj_ait, sig_ait),
    by = "pair"
  ) %>%
  mutate(
    p_adj_bc_label  = ifelse(p_adj_bc < 0.001, "<0.001",
                             as.character(round(p_adj_bc, 3))),
    p_adj_ait_label = ifelse(p_adj_ait < 0.001, "<0.001",
                             as.character(round(p_adj_ait, 3)))
  ) %>%
  select(Pair = pair, F_bc, R2_bc, p_adj_bc,
         p_adj_bc_label, F_ait, R2_ait,
         p_adj_ait, p_adj_ait_label)

tableS_beta_pairwise <- pairwise_combined %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table S — Pairwise origin PERMANOVA",
    subtitle = "Pairwise comparisons of gut bacterial community composition"
  ) %>%
  tab_spanner(label = "Bray-Curtis",
              columns = c(F_bc, R2_bc, p_adj_bc, p_adj_bc_label)) %>%
  tab_spanner(label = "Aitchison",
              columns = c(F_ait, R2_ait, p_adj_ait, p_adj_ait_label)) %>%
  cols_label(Pair = "Comparison", F_bc = "F", R2_bc = "R²",
             p_adj_bc_label = "p adj", F_ait = "F",
             R2_ait = "R²", p_adj_ait_label = "p adj") %>%
  cols_hide(columns = c(p_adj_bc, p_adj_ait)) %>%
  cols_align(align = "left",   columns = Pair) %>%
  cols_align(align = "center", columns = -Pair) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = p_adj_bc < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "Pairwise PERMANOVA with 999 permutations. Bonferroni correction for six comparisons. Bold rows p adj <0.05."
  ) %>%
  tab_options(
    table.font.size = 10, heading.title.font.size = 11,
    heading.subtitle.font.size = 10,
    column_labels.font.weight = "bold",
    table.border.top.style = "solid", table.border.top.width = px(1.5),
    table.border.bottom.style = "solid", table.border.bottom.width = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_beta_pairwise, "TableS_beta_pairwise")

permdisp_results <- data.frame(
  Metric = c(rep("Bray-Curtis", 2), rep("Aitchison", 2)),
  Group  = rep(c("Season", "Origin"), 2),
  F      = round(c(
    permutest(disp_bc_season,  permutations = 999)$tab$F[1],
    permutest(disp_bc_origin,  permutations = 999)$tab$F[1],
    permutest(disp_ait_season, permutations = 999)$tab$F[1],
    permutest(disp_ait_origin, permutations = 999)$tab$F[1]
  ), 3),
  p_num = c(
    permutest(disp_bc_season,  permutations = 999)$tab$`Pr(>F)`[1],
    permutest(disp_bc_origin,  permutations = 999)$tab$`Pr(>F)`[1],
    permutest(disp_ait_season, permutations = 999)$tab$`Pr(>F)`[1],
    permutest(disp_ait_origin, permutations = 999)$tab$`Pr(>F)`[1]
  )
) %>%
  mutate(p_label = ifelse(p_num < 0.001, "<0.001",
                          as.character(round(p_num, 3))))

tableS_beta_permdisp <- permdisp_results %>%
  select(Metric, Group, F, p_num, p_label) %>%
  gt(groupname_col = "Metric") %>%
  tab_header(
    title    = "Supplementary Table S — PERMDISP",
    subtitle = "Homogeneity of multivariate dispersions"
  ) %>%
  cols_label(Group = "Group", F = "F", p_label = "p") %>%
  cols_hide(columns = p_num) %>%
  cols_align(align = "left",   columns = Group) %>%
  cols_align(align = "center", columns = -c(Metric, Group)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = p_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_row_groups()) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "PERMDISP with 999 permutations (betadisper, vegan). Bold rows p<0.05."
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

save_table(tableS_beta_permdisp, "TableS_beta_permdisp")

seasonal_pairwise <- bind_rows(all_season_pairs) %>%
  mutate(
    Season  = fct_recode(Season,
                         "Autumn 2018" = "Autumn2018",
                         "Winter 2019" = "Winter2019",
                         "Summer 2019" = "Summer2019",
                         "Autumn 2019" = "Autumn2019"),
    p_num   = p_adj,
    p_adj   = ifelse(p_adj < 0.001, "<0.001",
                     as.character(round(p_adj, 3))),
    p_value = ifelse(p_value < 0.001, "<0.001",
                     as.character(round(p_value, 3)))
  ) %>%
  select(Season, Pair = pair, F, R2,
         `p raw` = p_value, p_num,
         `p adj` = p_adj, sig)

tableS_beta_seasonal <- seasonal_pairwise %>%
  gt(groupname_col = "Season") %>%
  tab_header(
    title    = "Supplementary Table S — Season-specific pairwise PERMANOVA",
    subtitle = "Bray-Curtis — pairwise origin comparisons within each timepoint"
  ) %>%
  cols_hide(columns = c(p_num, sig)) %>%
  cols_align(align = "left",   columns = Pair) %>%
  cols_align(align = "center", columns = -c(Season, Pair)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = p_num < 0.05)) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_row_groups()) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_column_labels()) %>%
  tab_footnote(
    footnote = "PERMANOVA with 999 permutations. Bonferroni correction within each season for six comparisons. Reduced sample sizes within seasons limit statistical power. Bold rows p<0.05."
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

save_table(tableS_beta_seasonal, "TableS_beta_seasonal")

# =============================================================
# 11. PCoA FIGURE — season spider plot
# =============================================================
pal_season_plot <- c(
  "Autumn 2018" = "#A0522D",
  "Winter 2019" = "#4A90B8",
  "Summer 2019" = "#E8A020",
  "Autumn 2019" = "#6B2D0F"
)

pcoa_bc <- ordinate(
  phyloseq::transform_sample_counts(
    ps_gut_final, function(x) x / sum(x)),
  method   = "PCoA",
  distance = bc_dist
)

eig     <- pcoa_bc$values$Eigenvalues
var_exp <- round(eig / sum(eig[eig > 0]) * 100, 1)

pcoa_df <- data.frame(
  sample = sample_names(ps_gut_final),
  PC1    = pcoa_bc$vectors[, 1],
  PC2    = pcoa_bc$vectors[, 2],
  Season = sample_data(ps_gut_final)$Season
) %>%
  mutate(
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019"),
    Season = fct_relevel(Season,
                         "Autumn 2018", "Winter 2019",
                         "Summer 2019", "Autumn 2019")
  )

centroids_season <- pcoa_df %>%
  group_by(Season) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2),
            .groups = "drop")

pcoa_spider <- pcoa_df %>%
  left_join(
    centroids_season %>%
      rename(PC1_centroid = PC1, PC2_centroid = PC2),
    by = "Season"
  )

fig_pcoa <- ggplot() +
  geom_segment(
    data = pcoa_spider,
    aes(x = PC1, y = PC2,
        xend = PC1_centroid, yend = PC2_centroid,
        colour = Season),
    linewidth = 0.2, alpha = 0.3
  ) +
  geom_point(
    data = pcoa_df,
    aes(x = PC1, y = PC2, colour = Season),
    size = 1.2, alpha = 0.5, shape = 16
  ) +
  geom_point(
    data = centroids_season,
    aes(x = PC1, y = PC2,
        colour = Season, fill = Season),
    size = 4, shape = 21,
    stroke = 0.8, colour = "white"
  ) +
  scale_colour_manual(values = pal_season_plot,
                      name   = "Season") +
  scale_fill_manual(values   = pal_season_plot,
                    name     = "Season") +
  labs(
    x = paste0("PC1 (", var_exp[1], "%)"),
    y = paste0("PC2 (", var_exp[2], "%)")
  ) +
  nature_theme +
  theme(legend.position = "right")

# =============================================================
# 12. COMBINED DIVERSITY FIGURE
# =============================================================

fig_diversity <- (fig_shannon + labs(tag = "a")) /
  (fig_pcoa + labs(tag = "b")) +
  plot_layout(heights = c(1, 1.2))

save_fig(fig_diversity, "Fig_diversity",
         width = 180, height = 180)

cat("\n03_microbiome_community.R complete\n")
