# =============================================================
# 01_VR_analysis.R
# Ventilation rate analysis
# =============================================================
# Depends on: 00_setup.R (run first)
# Input:      data/raw/Meta_VR.csv
# Outputs:    outputs/figures/Fig1_VR_origins_seasons.pdf/.svg
#             outputs/figures/Fig2_VR_scope.pdf/.svg
#             outputs/figures/Fig_VR_combined.pdf/.svg
#             outputs/tables/Table1_characterisation.html/.docx
#             outputs/tables/TableS_VR_model_selection.html/.docx
#             outputs/tables/TableS_VR_ANOVA.html/.docx
#             outputs/tables/TableS_VR_posthoc.html/.docx
#             outputs/tables/TableS_VR_scope.html/.docx
#             outputs/tables/TableS_VR_weight_regression.html/.docx
# =============================================================

source("R/00_setup.R")

library(lme4)
library(lmerTest)

# =============================================================
# 1. LOAD DATA
# =============================================================

Meta_VR <- read.csv("data/raw/Meta_VR.csv",
                    row.names = 1,
                    header    = TRUE,
                    stringsAsFactors = FALSE)

# Factor ordering
Meta_VR <- Meta_VR %>%
  mutate(
    Season = fct_relevel(Season,
                         "Autumn2018", "Winter2019",
                         "Summer2019", "Autumn2019"),
    Origin = fct_relevel(Origin,
                         "W", "HWF", "HFF", "F"),
    Sex    = factor(Sex),
    condition_k = (Weight / (Length / 10)^3) * 100
  )

cat("Dataset loaded:", nrow(Meta_VR), "fish\n")
cat("Origins:", levels(Meta_VR$Origin), "\n")
cat("Seasons:", levels(Meta_VR$Season), "\n")

# =============================================================
# 2. TABLE 1 — Sample characterisation
# =============================================================

table1_data <- Meta_VR %>%
  group_by(Season, Origin) %>%
  summarise(
    N        = n(),
    N_female = sum(Sex == "FEMALE", na.rm = TRUE),
    N_male   = sum(Sex == "MALE",   na.rm = TRUE),
    VR_mean  = mean(VR,          na.rm = TRUE),
    VR_sd    = sd(VR,            na.rm = TRUE),
    K_mean   = mean(condition_k, na.rm = TRUE),
    K_sd     = sd(condition_k,   na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    `N (F/M)`           = paste0(N, " (", N_female, "/", N_male, ")"),
    `VR (beats min⁻¹)` = sprintf("%.1f ± %.1f", VR_mean, VR_sd),
    `Fulton's K`        = sprintf("%.2f ± %.2f", K_mean,  K_sd),
    Season = fct_recode(Season,
                        "Autumn 2018" = "Autumn2018",
                        "Winter 2019" = "Winter2019",
                        "Summer 2019" = "Summer2019",
                        "Autumn 2019" = "Autumn2019")
  ) %>%
  select(Season, Origin,
         `N (F/M)`,
         `VR (beats min⁻¹)`,
         `Fulton's K`)

table1 <- table1_data %>%
  gt(groupname_col = "Season") %>%
  tab_header(
    title    = "Table 1",
    subtitle = "Sample characterisation by sampling timepoint and origin"
  ) %>%
  tab_spanner(
    label   = "Mean ± SD",
    columns = c(`VR (beats min⁻¹)`, `Fulton's K`)
  ) %>%
  cols_align(align = "left",   columns = Origin) %>%
  cols_align(align = "center", columns = -c(Season, Origin)) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_column_labels()
  ) %>%
  tab_footnote(
    footnote = "W, wild; HWF, hybrid wild-female × farmed-male; HFF, hybrid farmed-female × wild-male; F, farmed. VR, ventilation rate. Fulton's condition factor K = (weight / length³) × 100. N, total sample size; F, female; M, male."
  ) %>%
  tab_options(
    table.font.size                   = 10,
    heading.title.font.size           = 11,
    heading.subtitle.font.size        = 10,
    column_labels.font.weight         = "bold",
    row_group.font.weight             = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid",
    row_group.border.top.style        = "solid",
    row_group.border.top.width        = px(0.5)
  )

save_table(table1, "Table1_characterisation")

# =============================================================
# 3. WEIGHT-VR REGRESSION (Supplementary methods)
# Justification for excluding body mass as covariate
# =============================================================

weight_vr_regression <- Meta_VR %>%
  group_by(Origin, Season) %>%
  summarise(
    n       = n(),
    r2      = summary(lm(VR ~ Weight))$r.squared,
    slope   = coef(lm(VR ~ Weight))[2],
    f_stat  = summary(lm(VR ~ Weight))$fstatistic[1],
    p_value = pf(
      summary(lm(VR ~ Weight))$fstatistic[1],
      summary(lm(VR ~ Weight))$fstatistic[2],
      summary(lm(VR ~ Weight))$fstatistic[3],
      lower.tail = FALSE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    r2      = round(r2,      3),
    slope   = round(slope,   3),
    f_stat  = round(f_stat,  3),
    p_value = round(p_value, 3),
    sig     = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01  ~ "**",
      p_value < 0.05  ~ "*",
      TRUE            ~ "ns"
    ),
    Season  = fct_recode(Season,
                         "Autumn 2018" = "Autumn2018",
                         "Winter 2019" = "Winter2019",
                         "Summer 2019" = "Summer2019",
                         "Autumn 2019" = "Autumn2019"),
    p_fmt   = case_when(
      p_value < 0.001 ~ "<0.001",
      TRUE            ~ sprintf("%.3f", p_value)
    )
  ) %>%
  select(Season, Origin, n,
         `r²`    = r2,
         `Slope` = slope,
         `F`     = f_stat,
         `p`     = p_fmt,
         `sig`   = sig)

cat("\nWeight-VR regression summary:\n")
cat(sprintf("  Significant cells (p < 0.05): %d of 16\n",
            sum(weight_vr_regression$sig != "ns")))
cat(sprintf("  Median r²: %.3f\n",
            median(as.numeric(weight_vr_regression$`r²`))))

tableS_weight <- weight_vr_regression %>%
  gt(groupname_col = "Season") %>%
  tab_header(
    title    = "Supplementary Table — Weight-VR regression",
    subtitle = "Within-group linear regression of ventilation rate on body mass"
  ) %>%
  tab_footnote(
    footnote = "Separate linear regressions fitted within each Origin × Season cell. r², coefficient of determination. Slope in beats min⁻¹ per gram. Significant relationships (p < 0.05) shown in bold. ns, not significant."
  ) %>%
  cols_align(align = "left",   columns = Origin) %>%
  cols_align(align = "center", columns = -c(Season, Origin)) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(
      columns = everything(),
      rows    = sig %in% c("*", "**", "***")
    )
  ) %>%
  tab_options(
    table.font.size                   = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid",
    row_group.border.top.style        = "solid",
    row_group.border.top.width        = px(0.5)
  )

save_table(tableS_weight, "TableS_VR_weight_regression")

# =============================================================
# 4. MAIN MODEL
# VR ~ Season * Origin + Sex
# =============================================================

m_main <- lm(VR ~ Season * Origin + Sex,
             data = Meta_VR)

# Type III ANOVA
main_anova <- car::Anova(m_main, type = "III")
print(main_anova)

# Effect sizes
main_eta <- effectsize::eta_squared(
  main_anova,
  partial = TRUE,
  ci      = 0.95
)
print(main_eta)

# =============================================================
# 5. MODEL SELECTION TABLE (Supplementary)
# =============================================================

m_null <- lm(VR ~ 1,                        data = Meta_VR)
m_main_effects <- lm(VR ~ Season + Origin + Sex, data = Meta_VR)
m_full <- lm(VR ~ Season * Origin + Sex,     data = Meta_VR)

model_sel <- anova(m_null, m_main_effects, m_full) %>%
  as.data.frame() %>%
  rownames_to_column("Model") %>%
  mutate(
    Model = c(
      "Null",
      "Main effects (Season + Origin + Sex)",
      "Full model (Season × Origin + Sex)"
    ),
    RSS   = round(RSS, 1),
    F     = round(F,   3),
    p     = case_when(
      is.na(`Pr(>F)`)  ~ "—",
      `Pr(>F)` < 0.001 ~ "<0.001",
      TRUE             ~ sprintf("%.3f", `Pr(>F)`)
    )
  ) %>%
  select(Model, Res.Df, RSS, Df, F, p)

tableS_model_sel <- model_sel %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table — Model selection",
    subtitle = "Model selection for the main ventilation rate analysis"
  ) %>%
  tab_footnote(
    footnote = "Models compared by F-test. RSS, residual sum of squares. Selected model shown in bold."
  ) %>%
  cols_label(
    Model  = "Model",
    Res.Df = "Residual df",
    RSS    = "RSS",
    Df     = "Δdf",
    F      = "F",
    p      = "p"
  ) %>%
  cols_align(align = "left",   columns = Model) %>%
  cols_align(align = "center", columns = -Model) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(
      rows = Model == "Full model (Season × Origin + Sex)"
    )
  ) %>%
  tab_options(
    table.font.size                   = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_model_sel, "TableS_VR_model_selection")

# =============================================================
# 6. ANOVA TABLE (Supplementary)
# =============================================================

anova_df <- car::Anova(m_full, type = "III") %>%
  as.data.frame() %>%
  rownames_to_column("Term") %>%
  filter(Term != "(Intercept)") %>%
  mutate(
    Term     = case_when(
      Term == "Season:Origin" ~ "Season × Origin",
      TRUE                   ~ Term
    ),
    Mean_Sq  = `Sum Sq` / Df,
    `Sum Sq` = round(`Sum Sq`,  1),
    Mean_Sq  = round(Mean_Sq,   1),
    `F value`= round(`F value`, 3),
    p        = case_when(
      `Pr(>F)` < 0.001 ~ "<0.001",
      TRUE             ~ sprintf("%.3f", `Pr(>F)`)
    ),
    p_num    = `Pr(>F)`
  ) %>%
  select(Term, Df,
         `Sum of squares` = `Sum Sq`,
         `Mean square`    = Mean_Sq,
         F                = `F value`,
         p, p_num)

eta_df <- effectsize::eta_squared(
  car::Anova(m_full, type = "III"),
  partial = TRUE,
  ci      = 0.95
) %>%
  as.data.frame() %>%
  mutate(
    Term    = case_when(
      Parameter == "Season:Origin" ~ "Season × Origin",
      TRUE                        ~ Parameter
    ),
    eta2_fmt = sprintf("%.3f [%.3f, %.3f]",
                       Eta2_partial, CI_low, CI_high)
  ) %>%
  select(Term, `η²p [95% CI]` = eta2_fmt)

anova_full_df <- anova_df %>%
  left_join(eta_df, by = "Term")

tableS_anova <- anova_full_df %>%
  select(-p_num) %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table — ANOVA",
    subtitle = "Type III ANOVA of the final linear model for ventilation rate"
  ) %>%
  tab_footnote(
    footnote = "Type III sums of squares. Partial eta-squared (η²p) with 95% confidence intervals. Residual df = 251. Significant terms (p < 0.05) shown in bold."
  ) %>%
  cols_align(align = "left",   columns = Term) %>%
  cols_align(align = "center", columns = -Term) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(
      rows = anova_full_df$p_num < 0.05
    )
  ) %>%
  tab_options(
    table.font.size                   = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_anova, "TableS_VR_ANOVA")

# =============================================================
# 7. POST-HOC CONTRASTS (Supplementary)
# =============================================================

emm_origin_season <- emmeans(m_main, ~ Origin | Season)

pairs_origin <- contrast(emm_origin_season,
                         method = "pairwise",
                         adjust = "tukey") %>%
  as.data.frame() %>%
  mutate(
    sig = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    ),
    cohens_d = estimate / sigma(m_main)
  )

cat("\nSignificant origin differences within seasons:\n")
pairs_origin %>%
  filter(sig != "ns") %>%
  select(contrast, Season, estimate,
         SE, t.ratio, p.value, sig, cohens_d) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  as.data.frame()

posthoc_df <- pairs_origin %>%
  mutate(
    Season   = fct_recode(Season,
                          "Autumn 2018" = "Autumn2018",
                          "Winter 2019" = "Winter2019",
                          "Summer 2019" = "Summer2019",
                          "Autumn 2019" = "Autumn2019"),
    estimate = round(estimate, 2),
    SE       = round(SE,       2),
    t.ratio  = round(t.ratio,  3),
    cohens_d = round(cohens_d, 3),
    p_num    = p.value,
    p        = case_when(
      p.value < 0.001 ~ "<0.001",
      TRUE            ~ sprintf("%.3f", p.value)
    )
  ) %>%
  select(
    Timepoint        = Season,
    Contrast         = contrast,
    `Estimate (bpm)` = estimate,
    SE, df,
    t                = t.ratio,
    `p (Tukey)`      = p,
    sig,
    `Cohen's d`      = cohens_d,
    p_num
  )

tableS_posthoc <- posthoc_df %>%
  select(-p_num) %>%
  gt(groupname_col = "Timepoint") %>%
  tab_header(
    title    = "Supplementary Table — Post-hoc contrasts",
    subtitle = "Pairwise origin contrasts within each sampling timepoint"
  ) %>%
  tab_footnote(
    footnote = "Estimated marginal means from final linear model, averaged over sex. Tukey adjustment for multiple comparisons. Positive estimates indicate higher VR in the first named origin. Significant contrasts (p < 0.05) shown in bold. bpm, beats min⁻¹."
  ) %>%
  cols_align(align = "left",   columns = Contrast) %>%
  cols_align(align = "center",
             columns = -c(Timepoint, Contrast)) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_row_groups()
  ) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(
      rows = posthoc_df$p_num < 0.05
    )
  ) %>%
  tab_options(
    table.font.size                   = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid",
    row_group.border.top.style        = "solid",
    row_group.border.top.width        = px(0.5)
  )

save_table(tableS_posthoc, "TableS_VR_posthoc")

# =============================================================
# 8. SCOPE ANALYSIS
# Summer 2019 - Winter 2019 per origin
# =============================================================

emm_int <- emmeans(m_main, ~ Season | Origin)

scope_per_origin <- contrast(
  emm_int,
  method = list(`Summer - Winter` = c(0, -1, 1, 0))
) %>%
  as.data.frame() %>%
  mutate(
    Origin   = factor(Origin,
                      levels = c("W", "HWF", "HFF", "F")),
    lower.CL = estimate - 1.96 * SE,
    upper.CL = estimate + 1.96 * SE
  )

cat("\nScope (Summer - Winter) per origin:\n")
scope_per_origin %>%
  select(Origin, estimate, SE,
         lower.CL, upper.CL, t.ratio, p.value) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  as.data.frame()

# Contrast of contrasts — pairwise origin differences in scope
emm_full <- emmeans(m_main, ~ Season * Origin)

scope_contrasts <- contrast(
  emm_full,
  interaction = list(
    Season = "pairwise",
    Origin = "pairwise"
  ),
  adjust = "tukey"
) %>%
  as.data.frame() %>%
  mutate(
    sig      = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    ),
    cohens_d = estimate / sigma(m_main)
  )

# Winter vs Summer contrasts only
scope_key <- scope_contrasts %>%
  filter(Season_pairwise == "Winter2019 - Summer2019")

cat("\nKey scope contrasts — Winter vs Summer by origin pair:\n")
scope_key %>%
  select(Origin_pairwise, estimate, SE,
         t.ratio, p.value, sig, cohens_d) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  as.data.frame()

# Scope table
scope_df <- scope_key %>%
  mutate(
    estimate = round(estimate * -1,  2),
    SE       = round(SE,             2),
    t.ratio  = round(abs(t.ratio),   3),
    cohens_d = round(cohens_d * -1,  3),
    p_num    = p.value,
    p        = case_when(
      p.value < 0.001 ~ "<0.001",
      TRUE            ~ sprintf("%.3f", p.value)
    ),
    sig      = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ "ns"
    )
  ) %>%
  select(
    `Origin pair`    = Origin_pairwise,
    `Estimate (bpm)` = estimate,
    SE, df,
    t                = t.ratio,
    `p (Sidak)`      = p,
    sig,
    `Cohen's d`      = cohens_d,
    p_num
  )

tableS_scope <- scope_df %>%
  select(-p_num) %>%
  gt() %>%
  tab_header(
    title    = "Supplementary Table — Scope contrasts",
    subtitle = "Pairwise origin comparisons of seasonal VR scope"
  ) %>%
  tab_footnote(
    footnote = "Scope defined as estimated marginal mean VR in Summer 2019 minus Winter 2019 per origin. Interaction contrasts with Sidak adjustment. Positive estimates indicate larger scope in the first named origin. Significant contrasts (p < 0.05) shown in bold. bpm, beats min⁻¹."
  ) %>%
  cols_align(align = "left",   columns = `Origin pair`) %>%
  cols_align(align = "center", columns = -`Origin pair`) %>%
  tab_style(
    style     = cell_text(weight = "bold"),
    locations = cells_body(rows = scope_df$p_num < 0.05)
  ) %>%
  tab_options(
    table.font.size                   = 10,
    column_labels.font.weight         = "bold",
    table.border.top.style            = "solid",
    table.border.top.width            = px(1.5),
    table.border.bottom.style         = "solid",
    table.border.bottom.width         = px(1.5),
    column_labels.border.bottom.style = "solid"
  )

save_table(tableS_scope, "TableS_VR_scope")

# =============================================================
# 9. FIGURE 1 — VR by origin and season
# =============================================================

# Emmeans for figure
emm_fig1 <- as.data.frame(
  emmeans(m_main, ~ Origin | Season)
) %>%
  mutate(
    Season = fct_relevel(Season,
                         "Autumn2018", "Winter2019",
                         "Summer2019", "Autumn2019"),
    Origin = fct_relevel(Origin,
                         "W", "HWF", "HFF", "F")
  )

# Season background data
bg_df <- data.frame(
  Season = factor(
    c("Autumn2018", "Winter2019",
      "Summer2019", "Autumn2019"),
    levels = c("Autumn2018", "Winter2019",
               "Summer2019", "Autumn2019")
  )
)

# Significance bracket — W vs F Summer 2019
bracket_df <- data.frame(
  Season  = factor("Summer2019",
                   levels = c("Autumn2018", "Winter2019",
                              "Summer2019", "Autumn2019")),
  x_start = "W",
  x_end   = "F",
  y       = 122,
  y_tip   = 120,
  p_label = "p = 0.017"
)

# Coloured strip
strip_colours_vr <- strip_themed(
  background_x = elem_list_rect(
    fill = c("#A0522D", "#4A90B8",
             "#E8A020", "#6B2D0F")
  ),
  text_x = elem_list_text(
    colour = "white",
    face   = "bold"
  )
)

season_labels_vr <- c(
  "Autumn2018" = "Aut 2018",
  "Winter2019" = "Win 2019",
  "Summer2019" = "Sum 2019",
  "Autumn2019" = "Aut 2019"
)

fig1 <- ggplot() +
  geom_rect(
    data        = bg_df,
    aes(fill    = Season),
    xmin        = -Inf, xmax = Inf,
    ymin        = -Inf, ymax = Inf,
    alpha       = 0.06,
    inherit.aes = FALSE,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c(
      "Autumn2018" = "#A0522D",
      "Winter2019" = "#4A90B8",
      "Summer2019" = "#E8A020",
      "Autumn2019" = "#6B2D0F"
    ),
    guide = "none"
  ) +
  ggnewscale::new_scale_fill() +
  geom_jitter(
    data  = Meta_VR,
    aes(x = Origin, y = VR,
        colour = Origin, shape = Origin),
    width = 0.15, size = 1.0, alpha = 0.4
  ) +
  geom_boxplot(
    data  = Meta_VR,
    aes(x = Origin, y = VR,
        fill = Origin, colour = Origin),
    alpha         = 0.15,
    outlier.shape = NA,
    linewidth     = 0.5,
    width         = 0.55
  ) +
  geom_point(
    data  = emm_fig1,
    aes(x = Origin, y = emmean,
        colour = Origin, shape = Origin),
    size = 3, stroke = 0.8, fill = "white"
  ) +
  geom_errorbar(
    data  = emm_fig1,
    aes(x = Origin, ymin = lower.CL,
        ymax = upper.CL, colour = Origin),
    width = 0.12, linewidth = 0.5
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = x_start, xend = x_end,
        y = y,        yend = y),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = x_start, xend = x_start,
        y = y,        yend = y_tip),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = bracket_df,
    aes(x = x_end, xend = x_end,
        y = y,      yend = y_tip),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = bracket_df,
    aes(x = 2.5, y = y + 1.5, label = p_label),
    size = 2.5, colour = "grey20",
    inherit.aes = FALSE
  ) +
  facet_wrap2(
    ~ Season,
    nrow     = 1,
    labeller = labeller(Season = season_labels_vr),
    strip    = strip_colours_vr
  ) +
  scale_colour_manual(values = pal_origin, name = "Origin") +
  scale_fill_manual(values   = pal_origin, name = "Origin") +
  scale_shape_manual(values  = shape_origin, name = "Origin") +
  scale_y_continuous(
    limits = c(40, 128),
    breaks = seq(40, 130, by = 20)
  ) +
  labs(
    x = "Origin",
    y = expression("Ventilation rate (beats min"^{-1}*")")
  ) +
  nature_theme +
  theme(
    legend.position = "right",
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 45,
                               hjust = 1,
                               vjust = 1)
  )

fig1

# =============================================================
# 10. FIGURE 2 — Seasonal VR scope
# =============================================================

scope_plot_df <- scope_per_origin %>%
  mutate(
    Origin   = fct_relevel(Origin, "W", "HWF", "HFF", "F"),
    lower.CL = estimate - 1.96 * SE,
    upper.CL = estimate + 1.96 * SE
  )

scope_bracket <- data.frame(
  x_start = "W",
  x_end   = "F",
  y       = 44,
  y_tip   = 42,
  p_label = "p = 0.009"
)

fig2 <- ggplot(
  scope_plot_df,
  aes(x = Origin, y = estimate, fill = Origin)
) +
  geom_col(
    alpha     = 0.75,
    width     = 0.6,
    linewidth = 0.3,
    colour    = "white"
  ) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    colour    = "grey20",
    width     = 0.12,
    linewidth = 0.5
  ) +
  geom_segment(
    data = scope_bracket,
    aes(x = x_start, xend = x_end,
        y = y,        yend = y),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = scope_bracket,
    aes(x = x_start, xend = x_start,
        y = y,        yend = y_tip),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_segment(
    data = scope_bracket,
    aes(x = x_end, xend = x_end,
        y = y,      yend = y_tip),
    colour = "grey20", linewidth = 0.4,
    inherit.aes = FALSE
  ) +
  geom_text(
    data = scope_bracket,
    aes(x = 2.5, y = y + 1.5, label = p_label),
    size = 2.5, colour = "grey20",
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = pal_origin) +
  scale_y_continuous(
    limits = c(0, 48),
    breaks = seq(0, 45, by = 10)
  ) +
  labs(
    x = "Origin",
    y = expression(
      "Seasonal VR scope: summer − winter (beats min"^{-1}*")"
    )
  ) +
  nature_theme +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45,
                               hjust = 1,
                               vjust = 1)
  )

fig2

# =============================================================
# 11. COMBINED FIGURE
# =============================================================

fig_vr_combined <- fig1 + fig2 +
  plot_layout(widths = c(3, 1)) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(size   = 9,
                              face   = "bold",
                              family = "Arial")
    )
  )

fig_vr_combined

# =============================================================
# 12. SAVE FIGURES
# =============================================================

save_fig(fig1,           "Fig1_VR_origins_seasons",
         width = 180, height = 100)
save_fig(fig2,           "Fig2_VR_scope",
         width = 90,  height = 100)
save_fig(fig_vr_combined, "Fig_VR_combined",
         width = 180, height = 100)

cat("\n01_VR_analysis.R complete\n")
