#!/usr/bin/env Rscript
# Generate publication figures for SJS/TEN cytokine manuscript
# Output: doc/figures/Fig*.pdf

# Use cairo_pdf for proper Unicode (Greek letters) rendering

library(tidyverse)
library(ggrepel)
library(pheatmap)
library(scales)
library(grid)
library(gridExtra)
library(RColorBrewer)

# ---- Config ----
outdir <- "outputs"
dir.create(outdir, showWarnings = FALSE)

# Collaborator colors
col_sjs   <- "#B91414"
col_recov <- "#59ACF1"
col_burn  <- "#DA8248"
col_other <- "#818689"
col_ctrl  <- "#59ACF1"

# Theme
theme_pub <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    legend.position = "bottom"
  )
theme_set(theme_pub)

# Helper for boolean columns
as_bool <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(x == 1)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

# ---- Load data ----
long_df <- read_csv("../data/msd_long.csv", show_col_types = FALSE)
wide_df <- read_csv("../data/msd_wide.csv", show_col_types = FALSE)
pairs   <- read_csv("../data/paired_samples.csv", show_col_types = FALSE)
samples <- long_df %>% distinct(sample_instance_id, .keep_all = TRUE)

cat("Loaded", nrow(long_df), "rows,", n_distinct(long_df$sample_instance_id), "samples\n")

# ==================================================================
# FIGURE 1c: PCA of all samples colored by compartment
# ==================================================================
cat("Generating Fig 1c: PCA...\n")

pca_input <- long_df %>%
  select(sample_instance_id, sample_type, phenotype_category, assay, value_pg_ml) %>%
  pivot_wider(names_from = assay, values_from = value_pg_ml, values_fn = first) %>%
  mutate(across(where(is.numeric), ~log10(.x + 0.001)))

pca_mat <- pca_input %>% select(where(is.numeric)) %>% as.matrix()
pca_res <- prcomp(pca_mat, center = TRUE, scale. = TRUE)
var_pct <- round((pca_res$sdev^2) / sum(pca_res$sdev^2) * 100, 1)

pca_df <- as_tibble(pca_res$x[, 1:2]) %>%
  bind_cols(pca_input %>% select(sample_instance_id, sample_type, phenotype_category))

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = sample_type, shape = phenotype_category)) +
  geom_point(size = 2.5, alpha = 0.8) +
  stat_ellipse(aes(group = sample_type), level = 0.95, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = c("BFS" = "#D55E00", "PLASMA" = "#0072B2"),
                     labels = c("BFS" = "Blister fluid", "PLASMA" = "Plasma")) +
  scale_shape_manual(values = c("SJS/TEN" = 16, "BURN" = 17, "RECOVERED" = 15,
                                "HEALTHY" = 3, "DRESS" = 18, "EM" = 4,
                                "FDE" = 8, "OTHER" = 7)) +
  labs(x = paste0("PC1 (", var_pct[1], "% variance)"),
       y = paste0("PC2 (", var_pct[2], "% variance)"),
       color = "Compartment", shape = "Phenotype") +
  theme(legend.position = "right")

ggsave(file.path(outdir, "Fig1c_pca.pdf"), p_pca, width = 7, height = 5, device = cairo_pdf)
cat("  -> Fig1c_pca.pdf\n")

# ==================================================================
# FIGURE 2a: Volcano plot — plasma acute SJS/TEN vs controls
# ==================================================================
cat("Generating Fig 2a: Plasma volcano...\n")

# Build analysis dataset
plasma_df <- long_df %>%
  mutate(
    is_sjs_baseline = as_bool(baseline_plasma_7d_earliest) & phenotype_category == "SJS/TEN" & sample_type == "PLASMA",
    is_control = phenotype_category == "RECOVERED" & sample_type == "PLASMA"
  ) %>%
  filter(is_sjs_baseline | is_control) %>%
  mutate(group = if_else(is_sjs_baseline, "SJS/TEN", "Control")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

cliffs_delta <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if (length(x) < 3 || length(y) < 3) return(NA_real_)
  mean(outer(x, y, function(a, b) sign(a - b)))
}

plasma_tests <- plasma_df %>%
  group_by(assay) %>%
  summarise(
    n_sjs = sum(group == "SJS/TEN"),
    n_ctrl = sum(group == "Control"),
    median_sjs = median(value_pg_ml[group == "SJS/TEN"], na.rm = TRUE),
    median_ctrl = median(value_pg_ml[group == "Control"], na.rm = TRUE),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[group == "SJS/TEN"], value_pg_ml[group == "Control"])$p.value,
      error = function(e) NA_real_
    ),
    delta = cliffs_delta(value_pg_ml[group == "SJS/TEN"], value_pg_ml[group == "Control"]),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    log2_fc = log2(median_sjs / median_ctrl),
    neg_log10_p = -log10(p_value),
    significant = p_adj < 0.05,
    label = if_else(significant, assay, NA_character_)
  )

p_volc_plasma <- ggplot(plasma_tests, aes(x = log2_fc, y = neg_log10_p)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_point(aes(color = significant, size = abs(delta)), alpha = 0.75) +
  geom_text_repel(aes(label = label), size = 2.8, max.overlaps = 25, segment.size = 0.3) +
  scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = col_sjs)) +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  labs(x = expression(log[2]~"Fold Change (SJS/TEN / Control)"),
       y = expression(-log[10]~"(p-value)"),
       color = "FDR < 0.05") +
  theme(legend.position = c(0.85, 0.85))

ggsave(file.path(outdir, "Fig2a_plasma_volcano.pdf"), p_volc_plasma, width = 7, height = 5.5, device = cairo_pdf)
cat("  -> Fig2a_plasma_volcano.pdf\n")

# ==================================================================
# FIGURE 2a-heatmap: Plasma heatmap SJS/TEN baseline vs Recovered
# ==================================================================
cat("Generating Fig 2a-heatmap: Plasma heatmap...\n")

plasma_heat <- long_df %>%
  filter(sample_type == "PLASMA") %>%
  filter(
    (as_bool(baseline_plasma_7d_earliest) & phenotype_category == "SJS/TEN") |
    phenotype_category == "RECOVERED"
  ) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  mutate(group = if_else(phenotype_category == "SJS/TEN", "SJS/TEN", "Recovered")) %>%
  select(sample_instance_id, group, assay, value_pg_ml) %>%
  pivot_wider(names_from = assay, values_from = value_pg_ml)

pmat <- plasma_heat %>% select(-sample_instance_id, -group) %>% as.matrix()
rownames(pmat) <- plasma_heat$sample_instance_id
pmat_log <- log10(pmat + 0.001)
pmat_scaled <- scale(pmat_log)

p_annot <- plasma_heat %>%
  select(sample_instance_id, group) %>%
  column_to_rownames("sample_instance_id") %>%
  rename(Group = group)

p_ann_colors <- list(Group = c("SJS/TEN" = col_sjs, "Recovered" = col_recov))

cairo_pdf(file.path(outdir, "Fig2a_plasma_heatmap.pdf"), width = 10, height = 6)
pheatmap(
  pmat_scaled,
  annotation_row = p_annot,
  annotation_colors = p_ann_colors,
  show_rownames = FALSE,
  fontsize_col = 7,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-2.5, 2.5, length.out = 101),
  main = "",
  border_color = NA
)
dev.off()
cat("  -> Fig2a_plasma_heatmap.pdf\n")

# ==================================================================
# FIGURE 2b: Mortality box plots
# ==================================================================
cat("Generating Fig 2b: Mortality...\n")

baseline_df <- wide_df %>%
  filter(phenotype_category == "SJS/TEN", sample_type == "PLASMA", as_bool(baseline_plasma_7d_earliest)) %>%
  mutate(deceased_bool = as_bool(deceased)) %>%
  filter(!is.na(deceased_bool))

# Get mortality-associated cytokines
mort_cytokines <- c("MIP-1\u03b2", "MIP-1\u03b1", "IL-15", "TSLP", "MCP-1",
                     "IL-16", "IL-12p70", "GM-CSF", "TNF-\u03b2")

# Use column names from wide_df
mort_cols_available <- intersect(names(baseline_df), unique(long_df$assay))

mort_long <- baseline_df %>%
  select(patient_id, deceased_bool, all_of(mort_cols_available)) %>%
  pivot_longer(cols = all_of(mort_cols_available), names_to = "assay", values_to = "value_pg_ml") %>%
  mutate(outcome = if_else(deceased_bool, "Deceased", "Alive"))

# Run tests to find the significant ones
mort_tests <- mort_long %>%
  group_by(assay) %>%
  summarise(
    p_value = tryCatch(
      wilcox.test(value_pg_ml[outcome == "Deceased"], value_pg_ml[outcome == "Alive"])$p.value,
      error = function(e) NA_real_
    ),
    fc = median(value_pg_ml[outcome == "Deceased"], na.rm = TRUE) /
         median(value_pg_ml[outcome == "Alive"], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj)

# Show top nominal hits (up to 6) regardless of FDR significance
top_mort <- mort_tests %>% head(6) %>% pull(assay)

if (length(top_mort) > 0) {
  mort_plot_df <- mort_long %>% filter(assay %in% top_mort) %>%
    mutate(assay = factor(assay, levels = top_mort))

  p_mort <- ggplot(mort_plot_df, aes(x = outcome, y = value_pg_ml, fill = outcome)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
    geom_jitter(width = 0.15, size = 1.2, alpha = 0.7) +
    facet_wrap(~assay, scales = "free_y", nrow = 2) +
    scale_fill_manual(values = c("Alive" = "grey70", "Deceased" = col_sjs)) +
    scale_y_log10() +
    labs(x = NULL, y = "Concentration (pg/mL)", fill = "Outcome") +
    theme(legend.position = "bottom",
          axis.text.x = element_text(angle = 0))

  n_fdr <- sum(mort_tests$p_adj < 0.05)
  ggsave(file.path(outdir, "Fig2b_mortality.pdf"), p_mort, width = 8, height = 5, device = cairo_pdf)
  cat("  -> Fig2b_mortality.pdf (", length(top_mort), "analytes,", n_fdr, "at FDR<0.05)\n")
} else {
  cat("  -> WARNING: No mortality data available\n")
}

# ==================================================================
# FIGURE 3a: BFS heatmap SJS/TEN vs Burn
# ==================================================================
cat("Generating Fig 3a: BFS heatmap...\n")

bfs_heat <- long_df %>%
  filter(sample_type == "BFS", phenotype_category %in% c("SJS/TEN", "BURN")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  select(sample_instance_id, phenotype_category, assay, value_pg_ml) %>%
  pivot_wider(names_from = assay, values_from = value_pg_ml)

mat <- bfs_heat %>% select(-sample_instance_id, -phenotype_category) %>% as.matrix()
rownames(mat) <- bfs_heat$sample_instance_id
mat_log <- log10(mat + 0.001)
mat_scaled <- scale(mat_log)  # z-score per column (cytokine)

annotation <- bfs_heat %>%
  select(sample_instance_id, phenotype_category) %>%
  column_to_rownames("sample_instance_id") %>%
  rename(Phenotype = phenotype_category)

ann_colors <- list(Phenotype = c("SJS/TEN" = col_sjs, "BURN" = col_burn))

cairo_pdf(file.path(outdir, "Fig3a_bfs_heatmap.pdf"), width = 10, height = 7)
pheatmap(
  mat_scaled,
  annotation_row = annotation,
  annotation_colors = ann_colors,
  show_rownames = FALSE,
  fontsize_col = 7,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-2.5, 2.5, length.out = 101),
  main = "",
  border_color = NA
)
dev.off()
cat("  -> Fig3a_bfs_heatmap.pdf\n")

# ==================================================================
# FIGURE 3b: BFS box plots for top cytokines
# ==================================================================
cat("Generating Fig 3b: BFS box plots...\n")

top_bfs <- c("IFN-\u03b3", "IL-17C", "Granzyme B", "IP-10", "IL-15", "MCP-1")
top_bfs_avail <- intersect(top_bfs, unique(long_df$assay))

bfs_box_df <- long_df %>%
  filter(sample_type == "BFS", phenotype_category %in% c("SJS/TEN", "BURN"),
         assay %in% top_bfs_avail) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  mutate(assay = factor(assay, levels = top_bfs_avail))

p_bfs_box <- ggplot(bfs_box_df, aes(x = phenotype_category, y = value_pg_ml,
                                      fill = phenotype_category)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  facet_wrap(~assay, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("SJS/TEN" = col_sjs, "BURN" = col_burn)) +
  scale_y_log10(labels = label_comma()) +
  labs(x = NULL, y = "Concentration (pg/mL)", fill = "Phenotype") +
  theme(legend.position = "bottom",
        axis.text.x = element_blank(), axis.ticks.x = element_blank())

ggsave(file.path(outdir, "Fig3b_bfs_boxplots.pdf"), p_bfs_box, width = 8, height = 5, device = cairo_pdf)
cat("  -> Fig3b_bfs_boxplots.pdf\n")

# ==================================================================
# FIGURE 4: Compartmentalization bar plot
# ==================================================================
cat("Generating Fig 4: Compartmentalization...\n")

eps <- 0.001

# Get SJS/TEN pairs only
sample_pheno <- samples %>% select(sample_instance_id, phenotype_category)
sjsten_pairs <- pairs %>%
  left_join(sample_pheno %>% rename(bfs_sample_instance_id = sample_instance_id,
                                     bfs_pheno = phenotype_category),
            by = "bfs_sample_instance_id") %>%
  filter(bfs_pheno == "SJS/TEN")

# Build BFS and plasma values
bfs_vals <- long_df %>%
  filter(sample_type == "BFS") %>%
  select(sample_instance_id, patient_id, assay, value_pg_ml) %>%
  rename(bfs_sample_instance_id = sample_instance_id, bfs_value = value_pg_ml)

plasma_vals <- long_df %>%
  filter(sample_type == "PLASMA") %>%
  select(sample_instance_id, patient_id, assay, value_pg_ml) %>%
  rename(plasma_sample_instance_id = sample_instance_id, plasma_value = value_pg_ml)

# Join pairs with values
paired_vals <- sjsten_pairs %>%
  select(patient_id, bfs_sample_instance_id, plasma_sample_instance_id) %>%
  left_join(bfs_vals, by = c("patient_id", "bfs_sample_instance_id")) %>%
  left_join(plasma_vals, by = c("patient_id", "plasma_sample_instance_id", "assay")) %>%
  filter(!is.na(bfs_value), !is.na(plasma_value))

# Compartment-averaging: average unique BFS and plasma per patient, then ratio
patient_bfs_mean <- paired_vals %>%
  distinct(patient_id, bfs_sample_instance_id, assay, .keep_all = TRUE) %>%
  group_by(patient_id, assay) %>%
  summarise(mean_bfs_log = mean(log10(bfs_value + eps)), .groups = "drop")

patient_plasma_mean <- paired_vals %>%
  distinct(patient_id, plasma_sample_instance_id, assay, .keep_all = TRUE) %>%
  group_by(patient_id, assay) %>%
  summarise(mean_plasma_log = mean(log10(plasma_value + eps)), .groups = "drop")

patient_ratio <- patient_bfs_mean %>%
  inner_join(patient_plasma_mean, by = c("patient_id", "assay")) %>%
  mutate(log10_ratio = mean_bfs_log - mean_plasma_log)

# Summarize across patients
comp_summary <- patient_ratio %>%
  group_by(assay) %>%
  summarise(
    n_patients = n(),
    mean_ratio = mean(log10_ratio),
    se = sd(log10_ratio) / sqrt(n()),
    p_value = tryCatch(
      wilcox.test(log10_ratio, mu = 0)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    significant = p_adj < 0.05,  # Fixed: was 0.10, text says FDR < 0.05 for compartmentalization
    direction = case_when(
      !significant ~ "n.s.",
      mean_ratio > 0 ~ "BFS-enriched",
      TRUE ~ "Plasma-enriched"
    )
  ) %>%
  arrange(desc(mean_ratio))

comp_summary$assay <- factor(comp_summary$assay, levels = comp_summary$assay)

p_comp <- ggplot(comp_summary, aes(x = assay, y = mean_ratio, fill = direction)) +
  geom_col(alpha = 0.8, width = 0.7) +
  geom_errorbar(aes(ymin = mean_ratio - se, ymax = mean_ratio + se),
                width = 0.3, linewidth = 0.3) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  scale_fill_manual(values = c("BFS-enriched" = col_sjs, "Plasma-enriched" = "#0072B2", "n.s." = "grey70")) +
  labs(x = NULL,
       y = expression("Mean log"[10]*"(BFS / Plasma) ratio"),
       fill = NULL) +
  theme(legend.position = c(0.15, 0.85),
        axis.text.x = element_text(size = 7, angle = 45, hjust = 1))

ggsave(file.path(outdir, "Fig4_compartmentalization.pdf"), p_comp, width = 10, height = 6, device = cairo_pdf)
cat("  -> Fig4_compartmentalization.pdf\n")

# ==================================================================
# FIGURE S1: Longitudinal trajectories
# ==================================================================
cat("Generating Fig S1: Longitudinal...\n")

sjs_plasma_long <- long_df %>%
  filter(phenotype_category == "SJS/TEN", sample_type == "PLASMA",
         !is.na(days_post_onset), days_post_onset <= 28) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

top_decline <- c("IL-1RA", "IL-6", "IL-5", "IL-7")
top_decline_avail <- intersect(top_decline, unique(sjs_plasma_long$assay))

long_plot_df <- sjs_plasma_long %>%
  filter(assay %in% top_decline_avail) %>%
  mutate(assay = factor(assay, levels = top_decline_avail))

p_long <- ggplot(long_plot_df, aes(x = days_post_onset, y = value_pg_ml,
                                    group = patient_id, color = patient_id)) +
  geom_line(alpha = 0.5, linewidth = 0.4) +
  geom_point(size = 1.2, alpha = 0.7) +
  facet_wrap(~assay, scales = "free_y", nrow = 2) +
  scale_y_log10(labels = label_comma()) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28)) +
  labs(x = "Days post symptom onset", y = "Concentration (pg/mL)") +
  theme(legend.position = "none")

ggsave(file.path(outdir, "FigS1_longitudinal.pdf"), p_long, width = 7, height = 5, device = cairo_pdf)
cat("  -> FigS1_longitudinal.pdf\n")

# ==================================================================
# FIGURE S2: Severity volcano (null)
# ==================================================================
cat("Generating Fig S2: Severity...\n")

sev_df <- long_df %>%
  filter(phenotype_category == "SJS/TEN", sample_type == "PLASMA",
         as_bool(baseline_plasma_7d_earliest), !is.na(bsa_severe)) %>%
  mutate(severity = if_else(as_bool(bsa_severe), "Severe", "Mild")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

sev_tests <- sev_df %>%
  group_by(assay) %>%
  summarise(
    median_sev = median(value_pg_ml[severity == "Severe"], na.rm = TRUE),
    median_mild = median(value_pg_ml[severity == "Mild"], na.rm = TRUE),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[severity == "Severe"], value_pg_ml[severity == "Mild"])$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    log2_fc = log2(median_sev / median_mild),
    neg_log10_p = -log10(p_value),
    significant = p_adj < 0.05
  )

p_sev <- ggplot(sev_tests, aes(x = log2_fc, y = neg_log10_p)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_point(aes(color = significant), size = 2.5, alpha = 0.7) +
  geom_text_repel(aes(label = assay), size = 2.5, max.overlaps = 15) +
  scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = col_sjs)) +
  labs(x = expression(log[2]~"Fold Change (Severe / Mild)"),
       y = expression(-log[10]~"(p-value)"),
       title = "BSA Severity: 0/39 significant at FDR < 0.05",
       color = "FDR < 0.05")

ggsave(file.path(outdir, "FigS2_severity.pdf"), p_sev, width = 7, height = 5, device = cairo_pdf)
cat("  -> FigS2_severity.pdf\n")

# ==================================================================
# FIGURE 2 combined (BFS volcano for supplement reference)
# ==================================================================
cat("Generating BFS volcano (Fig 3 supplement)...\n")

bfs_tests_df <- long_df %>%
  filter(sample_type == "BFS", phenotype_category %in% c("SJS/TEN", "BURN")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

bfs_tests <- bfs_tests_df %>%
  group_by(assay) %>%
  summarise(
    median_sjs = median(value_pg_ml[phenotype_category == "SJS/TEN"], na.rm = TRUE),
    median_burn = median(value_pg_ml[phenotype_category == "BURN"], na.rm = TRUE),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[phenotype_category == "SJS/TEN"],
                  value_pg_ml[phenotype_category == "BURN"])$p.value,
      error = function(e) NA_real_
    ),
    delta = cliffs_delta(value_pg_ml[phenotype_category == "SJS/TEN"],
                         value_pg_ml[phenotype_category == "BURN"]),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    log2_fc = log2(median_sjs / median_burn),
    neg_log10_p = -log10(p_value),
    significant = p_adj < 0.05,
    label = if_else(significant | abs(log2_fc) > 2, assay, NA_character_)
  )

p_volc_bfs <- ggplot(bfs_tests, aes(x = log2_fc, y = neg_log10_p)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey60", linewidth = 0.3) +
  geom_point(aes(color = significant, size = abs(delta)), alpha = 0.75) +
  geom_text_repel(aes(label = label), size = 2.8, max.overlaps = 25, segment.size = 0.3) +
  scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = col_sjs)) +
  scale_size_continuous(range = c(1.5, 5), guide = "none") +
  labs(x = expression(log[2]~"Fold Change (SJS/TEN / Burn)"),
       y = expression(-log[10]~"(p-value)"),
       color = "FDR < 0.05") +
  theme(legend.position = c(0.15, 0.85))

ggsave(file.path(outdir, "Fig3_bfs_volcano.pdf"), p_volc_bfs, width = 7, height = 5.5, device = cairo_pdf)
cat("  -> Fig3_bfs_volcano.pdf\n")

# ==================================================================
# FIGURE S3: Other SCAR phenotype BFS heatmap (ALL BFS samples)
# ==================================================================
cat("Generating Fig S3: Other phenotype BFS heatmap...\n")

bfs_all <- long_df %>%
  filter(sample_type == "BFS") %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  select(sample_instance_id, phenotype_category, assay, value_pg_ml) %>%
  pivot_wider(names_from = assay, values_from = value_pg_ml)

mat_all <- bfs_all %>% select(-sample_instance_id, -phenotype_category) %>% as.matrix()
rownames(mat_all) <- bfs_all$sample_instance_id
mat_all_log <- log10(mat_all + 0.001)
mat_all_scaled <- scale(mat_all_log)

annotation_all <- bfs_all %>%
  select(sample_instance_id, phenotype_category) %>%
  column_to_rownames("sample_instance_id") %>%
  rename(Phenotype = phenotype_category)

ann_colors_all <- list(Phenotype = c(
  "SJS/TEN" = col_sjs, "BURN" = col_burn,
  "DRESS" = "#9467BD", "EM" = "#2CA02C", "FDE" = "#E377C2", "OTHER" = col_other
))

cairo_pdf(file.path(outdir, "FigS3_other_phenotypes.pdf"), width = 10, height = 8)
pheatmap(
  mat_all_scaled,
  annotation_row = annotation_all,
  annotation_colors = ann_colors_all,
  show_rownames = FALSE,
  fontsize_col = 7,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  breaks = seq(-2.5, 2.5, length.out = 101),
  main = "",
  border_color = NA
)
dev.off()
cat("  -> FigS3_other_phenotypes.pdf\n")

# ==================================================================
# TABLE STATISTICS: Compute full stats for supplement tables
# ==================================================================
cat("\nComputing table statistics...\n")

# --- Table S1: BFS SJS/TEN vs Burn ---
bfs_s1 <- long_df %>%
  filter(sample_type == "BFS", phenotype_category %in% c("SJS/TEN", "BURN")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

tab_s1 <- bfs_s1 %>%
  group_by(assay) %>%
  summarise(
    med_sjs  = median(value_pg_ml[phenotype_category == "SJS/TEN"], na.rm = TRUE),
    med_burn = median(value_pg_ml[phenotype_category == "BURN"], na.rm = TRUE),
    fc = median(value_pg_ml[phenotype_category == "SJS/TEN"], na.rm = TRUE) /
         median(value_pg_ml[phenotype_category == "BURN"], na.rm = TRUE),
    delta = cliffs_delta(value_pg_ml[phenotype_category == "SJS/TEN"],
                          value_pg_ml[phenotype_category == "BURN"]),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[phenotype_category == "SJS/TEN"],
                  value_pg_ml[phenotype_category == "BURN"])$p.value,
      error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr, p_value)

write_csv(tab_s1, file.path(outdir, "table_s1_bfs.csv"))
cat("  -> table_s1_bfs.csv\n")

# --- Table S2: Plasma SJS/TEN vs Controls ---
plasma_s2 <- long_df %>%
  mutate(
    is_sjs_bl = as_bool(baseline_plasma_7d_earliest) & phenotype_category == "SJS/TEN" & sample_type == "PLASMA",
    is_ctrl = phenotype_category == "RECOVERED" & sample_type == "PLASMA"
  ) %>%
  filter(is_sjs_bl | is_ctrl) %>%
  mutate(group = if_else(is_sjs_bl, "SJS/TEN", "Control")) %>%
  distinct(sample_instance_id, assay, .keep_all = TRUE)

tab_s2 <- plasma_s2 %>%
  group_by(assay) %>%
  summarise(
    med_sjs  = median(value_pg_ml[group == "SJS/TEN"], na.rm = TRUE),
    med_ctrl = median(value_pg_ml[group == "Control"], na.rm = TRUE),
    fc = median(value_pg_ml[group == "SJS/TEN"], na.rm = TRUE) /
         median(value_pg_ml[group == "Control"], na.rm = TRUE),
    delta = cliffs_delta(value_pg_ml[group == "SJS/TEN"],
                          value_pg_ml[group == "Control"]),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[group == "SJS/TEN"],
                  value_pg_ml[group == "Control"])$p.value,
      error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr, p_value)

write_csv(tab_s2, file.path(outdir, "table_s2_plasma.csv"))
cat("  -> table_s2_plasma.csv\n")

# --- Table S3: Mortality ---
baseline_mort <- wide_df %>%
  filter(phenotype_category == "SJS/TEN", sample_type == "PLASMA", as_bool(baseline_plasma_7d_earliest)) %>%
  mutate(deceased_bool = as_bool(deceased)) %>%
  filter(!is.na(deceased_bool))

mort_cols_all <- intersect(names(baseline_mort), unique(long_df$assay))

mort_long_all <- baseline_mort %>%
  select(patient_id, deceased_bool, all_of(mort_cols_all)) %>%
  pivot_longer(cols = all_of(mort_cols_all), names_to = "assay", values_to = "value_pg_ml") %>%
  mutate(outcome = if_else(deceased_bool, "Deceased", "Alive"))

tab_s3 <- mort_long_all %>%
  group_by(assay) %>%
  summarise(
    med_dead  = median(value_pg_ml[outcome == "Deceased"], na.rm = TRUE),
    med_alive = median(value_pg_ml[outcome == "Alive"], na.rm = TRUE),
    fc = median(value_pg_ml[outcome == "Deceased"], na.rm = TRUE) /
         median(value_pg_ml[outcome == "Alive"], na.rm = TRUE),
    delta = cliffs_delta(value_pg_ml[outcome == "Deceased"],
                          value_pg_ml[outcome == "Alive"]),
    p_value = tryCatch(
      wilcox.test(value_pg_ml[outcome == "Deceased"],
                  value_pg_ml[outcome == "Alive"])$p.value,
      error = function(e) NA_real_),
    .groups = "drop"
  ) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr, p_value)

write_csv(tab_s3, file.path(outdir, "table_s3_mortality.csv"))
cat("  -> table_s3_mortality.csv\n")

# --- Table S4: Compartmentalization ---
tab_s4 <- comp_summary %>%
  select(assay, n_patients, mean_ratio, se, p_value, p_adj, direction) %>%
  mutate(linear_fold = 10^abs(mean_ratio)) %>%
  arrange(desc(mean_ratio))

write_csv(tab_s4, file.path(outdir, "table_s4_compartment.csv"))
cat("  -> table_s4_compartment.csv\n")

cat("\nAll figures and tables generated successfully!\n")
