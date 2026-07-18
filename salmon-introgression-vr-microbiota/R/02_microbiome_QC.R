# =============================================================
# 02_microbiome_QC.R
# Microbiome quality control and phyloseq construction
# =============================================================
# Depends on: 00_setup.R (run first)
# Input:      data/raw/Meta_VR.csv
#             data/raw/asv_table_trimmed.csv
#             data/raw/taxonomy_table_trimmed.csv
#             data/raw/ASV_sequences_trimmed.csv
# Outputs:    data/processed/ps_gut_final.rds
#             data/processed/ps_river.rds
#             data/processed/ps_respi.rds
#             outputs/figures/FigS_QC_read_distribution.pdf/.svg
# =============================================================
# Decontamination steps:
#   1. Manual removal of known contaminants (Cutibacterium,
#      Staphylococcus, Corynebacterium, Chloroplast,
#      Mitochondria, unassigned Kingdom, Clade Ia,
#      ASV23275 Vibrio, ASV211 Massilia)
#   2. decontam prevalence method (threshold = 0.1)
#      using 8 extraction blanks
# =============================================================

source("R/00_setup.R")

library(phyloseq)
library(decontam)

# =============================================================
# 1. LOAD DATA
# =============================================================

meta <- read_csv("data/raw/Meta_VR.csv")

asv_table <- read_csv("data/raw/asv_table_trimmed.csv") %>%
  rename(ASV_ID = 1)

tax_table_raw <- read_csv("data/raw/taxonomy_table_trimmed.csv")

asv_seq <- read_csv("data/raw/ASV_sequences_trimmed.csv")

cat("Metadata loaded:", nrow(meta), "samples\n")
cat("ASV table:", nrow(asv_table), "ASVs x",
    ncol(asv_table) - 1, "samples\n")

# =============================================================
# 2. BUILD PHYLOSEQ OBJECT
# =============================================================

# OTU matrix
otu_mat <- asv_table %>%
  column_to_rownames("ASV_ID") %>%
  as.matrix()

# Taxonomy matrix
tax_mat <- tax_table_raw %>%
  column_to_rownames("ASV_ID") %>%
  select(Kingdom, Phylum, Class, Order,
         Family, Genus) %>%
  as.matrix()

# Sample data
sample_df <- meta %>%
  column_to_rownames("sample") %>%
  mutate(is_control = Environment == "negative")

# Build phyloseq
OTU  <- otu_table(otu_mat, taxa_are_rows = TRUE)
TAX  <- tax_table(tax_mat)
SAMP <- sample_data(sample_df)

ps <- phyloseq(OTU, TAX, SAMP)

cat("\nPhyloseq object built:\n")
cat("  Samples:", nsamples(ps), "\n")
cat("  ASVs:   ", ntaxa(ps), "\n")
cat("  Reads:  ", sum(otu_table(ps)), "\n")

# =============================================================
# 3. DECONTAMINATION
# =============================================================

# ---- Step 3a: decontam prevalence method ------------------
sample_data(ps)$is_control <-
  sample_data(ps)$Environment == "negative"

contam_prev <- isContaminant(
  ps,
  method    = "prevalence",
  neg       = "is_control",
  threshold = 0.1
)

contam_asvs <- rownames(contam_prev)[contam_prev$contaminant]
cat("\nASVs flagged by decontam:", length(contam_asvs), "\n")

# ---- Step 3b: manual removal targets ----------------------
remove_families <- c("Mitochondria")
remove_orders   <- c("Chloroplast")
remove_genera   <- c("Cutibacterium", "Staphylococcus",
                     "Corynebacterium", "Clade Ia")
remove_ids      <- unique(c(
  "ASV23275",  # Vibrio — absent from gut samples
  "ASV211",    # Massilia — absent from gut samples
  contam_asvs  # decontam flagged ASVs
))

# ---- Step 3c: apply all removals --------------------------
ps_clean <- ps

ps_clean <- prune_taxa(
  is.na(as.vector(tax_table(ps_clean)[, "Family"])) |
    !as.vector(tax_table(ps_clean)[, "Family"]) %in%
    remove_families,
  ps_clean
)

ps_clean <- prune_taxa(
  is.na(as.vector(tax_table(ps_clean)[, "Order"])) |
    !as.vector(tax_table(ps_clean)[, "Order"]) %in%
    remove_orders,
  ps_clean
)

ps_clean <- prune_taxa(
  is.na(as.vector(tax_table(ps_clean)[, "Genus"])) |
    !as.vector(tax_table(ps_clean)[, "Genus"]) %in%
    remove_genera,
  ps_clean
)

ps_clean <- prune_taxa(
  !is.na(as.vector(tax_table(ps_clean)[, "Kingdom"])),
  ps_clean
)

ps_clean <- prune_taxa(
  !taxa_names(ps_clean) %in% remove_ids,
  ps_clean
)

cat("\nAfter decontamination:\n")
cat("  ASVs removed: ", ntaxa(ps) - ntaxa(ps_clean), "\n")
cat("  Reads removed:",
    sum(otu_table(ps)) - sum(otu_table(ps_clean)), "\n")
cat("  % reads removed:",
    round((sum(otu_table(ps)) - sum(otu_table(ps_clean))) /
            sum(otu_table(ps)) * 100, 1), "%\n")

# ---- Step 3d: remove negative controls --------------------
ps_noneg <- prune_samples(
  sample_data(ps_clean)$Environment != "negative",
  ps_clean
)
ps_noneg <- prune_taxa(taxa_sums(ps_noneg) > 0, ps_noneg)

cat("\nAfter negative control removal:\n")
cat("  Samples:", nsamples(ps_noneg), "\n")
cat("  ASVs:   ", ntaxa(ps_noneg), "\n")
cat("  Reads:  ", sum(otu_table(ps_noneg)), "\n")

# =============================================================
# 4. SEPARATE BY SAMPLE TYPE
# =============================================================

ps_gut <- prune_samples(
  sample_data(ps_noneg)$Environment == "Gut", ps_noneg)
ps_gut <- prune_taxa(taxa_sums(ps_gut) > 0, ps_gut)

ps_river <- prune_samples(
  sample_data(ps_noneg)$Environment == "Water_River", ps_noneg)
ps_river <- prune_taxa(taxa_sums(ps_river) > 0, ps_river)

ps_respi <- prune_samples(
  sample_data(ps_noneg)$Environment == "Water_Respi", ps_noneg)
ps_respi <- prune_taxa(taxa_sums(ps_respi) > 0, ps_respi)

cat("\nSample type breakdown:\n")
cat("  Gut:   ", nsamples(ps_gut),   "samples |",
    ntaxa(ps_gut),   "ASVs |",
    sum(otu_table(ps_gut)),   "reads\n")
cat("  River: ", nsamples(ps_river), "samples |",
    ntaxa(ps_river), "ASVs |",
    sum(otu_table(ps_river)), "reads\n")
cat("  Respi: ", nsamples(ps_respi), "samples |",
    ntaxa(ps_respi), "ASVs |",
    sum(otu_table(ps_respi)), "reads\n")

# =============================================================
# 5. PREVALENCE AND ABUNDANCE FILTERING (gut only)
# =============================================================

prev_gut <- data.frame(
  ASV_ID        = taxa_names(ps_gut),
  prevalence    = rowSums(otu_table(ps_gut) > 0),
  total_reads   = taxa_sums(ps_gut),
  mean_abundance = rowMeans(otu_table(ps_gut))
)

# Filter: present in ≥2 samples AND ≥10 total reads
keep_asvs <- prev_gut %>%
  filter(prevalence >= 2, total_reads >= 10) %>%
  pull(ASV_ID)

cat("\nPrevalence + abundance filtering (gut):\n")
cat("  ASVs before:", ntaxa(ps_gut), "\n")
cat("  ASVs after: ", length(keep_asvs), "\n")
cat("  ASVs removed:", ntaxa(ps_gut) - length(keep_asvs), "\n")

ps_gut_filtered <- prune_taxa(
  taxa_names(ps_gut) %in% keep_asvs,
  ps_gut
)

cat("  Reads retained:",
    round(sum(otu_table(ps_gut_filtered)) /
            sum(otu_table(ps_gut)) * 100, 1), "%\n")

# =============================================================
# 6. LOW READ SAMPLE REMOVAL (gut only, threshold: 5,000 reads)
# =============================================================

low_read_samples <- sample_names(ps_gut_filtered)[
  sample_sums(ps_gut_filtered) < 5000
]

cat("\nSamples below 5,000 reads:\n")
print(low_read_samples)
cat("Total removed:", length(low_read_samples), "\n")

ps_gut_final <- prune_samples(
  !sample_names(ps_gut_filtered) %in% low_read_samples,
  ps_gut_filtered
)
ps_gut_final <- prune_taxa(
  taxa_sums(ps_gut_final) > 0,
  ps_gut_final
)

# Final factor ordering
sample_data(ps_gut_final)$Origin <- factor(
  sample_data(ps_gut_final)$Origin,
  levels = c("W", "HWF", "HFF", "F")
)
sample_data(ps_gut_final)$Season <- factor(
  sample_data(ps_gut_final)$Season,
  levels = c("Autumn2018", "Winter2019",
             "Summer2019", "Autumn2019")
)

cat("\nFINAL GUT PHYLOSEQ OBJECT:\n")
cat("  Samples:", nsamples(ps_gut_final), "\n")
cat("  ASVs:   ", ntaxa(ps_gut_final), "\n")
cat("  Reads:  ", sum(otu_table(ps_gut_final)), "\n")

cat("\nSample breakdown by origin:\n")
print(as.data.frame(table(
  sample_data(ps_gut_final)$Origin)))

cat("\nSample breakdown by season:\n")
print(as.data.frame(table(
  sample_data(ps_gut_final)$Season)))

cat("\nSample breakdown by origin × season:\n")
print(as.data.frame(table(
  sample_data(ps_gut_final)$Origin,
  sample_data(ps_gut_final)$Season)))

# =============================================================
# 7. FILTERING TRACKING OVERVIEW
# =============================================================

cat("\n============================================================\n")
cat("FILTERING TRACKING OVERVIEW\n")
cat("============================================================\n")
cat("Step 1 — After DADA2:\n")
cat("  ", nsamples(ps), "samples |",
    ntaxa(ps), "ASVs |",
    sum(otu_table(ps)), "reads\n")
cat("Step 2 — After decontamination:\n")
cat("  ", nsamples(ps_clean), "samples |",
    ntaxa(ps_clean), "ASVs |",
    sum(otu_table(ps_clean)), "reads\n")
cat("Step 3 — After negative control removal:\n")
cat("  ", nsamples(ps_noneg), "samples |",
    ntaxa(ps_noneg), "ASVs |",
    sum(otu_table(ps_noneg)), "reads\n")
cat("Step 4 — Gut after prevalence + abundance filtering:\n")
cat("  ", nsamples(ps_gut_filtered), "samples |",
    ntaxa(ps_gut_filtered), "ASVs |",
    sum(otu_table(ps_gut_filtered)), "reads\n")
cat("Step 5 — Gut after low read removal:\n")
cat("  ", nsamples(ps_gut_final), "samples |",
    ntaxa(ps_gut_final), "ASVs |",
    sum(otu_table(ps_gut_final)), "reads\n")
cat("============================================================\n")

# =============================================================
# 8. WATER-GUT ASV OVERLAP
# =============================================================

gut_asvs   <- taxa_names(ps_gut_final)
river_asvs <- taxa_names(ps_river)

shared_asvs <- intersect(gut_asvs, river_asvs)

cat("\nGut-river ASV overlap:\n")
cat("  Shared ASVs:", length(shared_asvs), "of",
    length(gut_asvs), "gut ASVs\n")
cat("  Percentage: ",
    round(length(shared_asvs) / length(gut_asvs) * 100, 1),
    "%\n")

# Per-fish water-derived read proportion
gut_otu <- as.data.frame(otu_table(ps_gut_final))

water_proportion <- data.frame(
  sample      = sample_names(ps_gut_final),
  total_reads = sample_sums(ps_gut_final),
  water_reads = colSums(gut_otu[shared_asvs, ]),
  Origin      = sample_data(ps_gut_final)$Origin,
  Season      = sample_data(ps_gut_final)$Season
) %>%
  mutate(water_prop = water_reads / total_reads * 100)

cat("\nWater-derived read proportion by season:\n")
water_proportion %>%
  group_by(Season) %>%
  summarise(
    mean_prop = round(mean(water_prop), 1),
    sd_prop   = round(sd(water_prop),   1),
    .groups   = "drop"
  ) %>%
  as.data.frame() %>%
  print()

# =============================================================
# 9. QC FIGURE — read distribution by sample type
# =============================================================

read_df <- data.frame(
  sample      = sample_names(ps_noneg),
  reads       = sample_sums(ps_noneg),
  Environment = sample_data(ps_noneg)$Environment
) %>%
  mutate(
    Environment = factor(Environment,
                         levels = c("Gut",
                                    "Water_River",
                                    "Water_Respi")),
    log_reads = log10(reads)
  )

fig_reads <- ggplot(read_df,
                    aes(x      = Environment,
                        y      = log_reads,
                        fill   = Environment,
                        colour = Environment)) +
  geom_point(
    position = position_jitter(width = 0.08, seed = 42),
    size = 1.2, alpha = 0.5, shape = 16
  ) +
  ggdist::stat_halfeye(
    adjust        = 0.5,
    width         = 0.5,
    justification = -0.4,
    alpha         = 0.6,
    .width        = 0,
    point_colour  = NA
  ) +
  geom_boxplot(
    width         = 0.12,
    outlier.shape = NA,
    linewidth     = 0.4,
    colour        = "grey30",
    alpha         = 0.15
  ) +
  geom_hline(
    yintercept = log10(5000),
    linetype   = "dashed",
    linewidth  = 0.4,
    colour     = "grey40"
  ) +
  annotate("text",
           x = 3.4, y = log10(5000) + 0.05,
           label = "5,000 reads",
           size = 2.5, colour = "grey40", hjust = 1) +
  scale_fill_manual(values = pal_sample_type,
                    name   = "Sample type") +
  scale_colour_manual(values = pal_sample_type,
                      name   = "Sample type") +
  scale_x_discrete(
    labels = c("Gut", "River water", "Respi water")
  ) +
  scale_y_continuous(
    name   = "Sequencing reads (log10)",
    breaks = log10(c(100, 1000, 5000, 10000,
                     50000, 100000, 500000)),
    labels = c("100", "1,000", "5,000", "10,000",
               "50,000", "100,000", "500,000")
  ) +
  labs(x = "Sample type") +
  nature_theme +
  theme(legend.position = "none")

fig_reads

save_fig(fig_reads, "FigS_QC_read_distribution",
         width = 90, height = 120)

# =============================================================
# 10. SAVE PHYLOSEQ OBJECTS
# =============================================================

dir.create("data/processed", recursive = TRUE,
           showWarnings = FALSE)

saveRDS(ps_gut_final,
        "data/processed/ps_gut_final.rds")
saveRDS(ps_river,
        "data/processed/ps_river.rds")
saveRDS(ps_respi,
        "data/processed/ps_respi.rds")

# Save shared ASVs vector for use in downstream scripts
saveRDS(shared_asvs,
        "data/processed/shared_gut_river_asvs.rds")
saveRDS(water_proportion,
        "data/processed/water_proportion.rds")

cat("\nSaved:\n")
cat("  data/processed/ps_gut_final.rds\n")
cat("  data/processed/ps_river.rds\n")
cat("  data/processed/ps_respi.rds\n")
cat("  data/processed/shared_gut_river_asvs.rds\n")
cat("  data/processed/water_proportion.rds\n")
cat("\n02_microbiome_QC.R complete\n")
