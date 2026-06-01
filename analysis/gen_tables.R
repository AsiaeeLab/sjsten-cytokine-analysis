library(tidyverse)

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  if (is.numeric(x)) return(x == 1)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes", "y")
}

escape_latex <- function(s) {
  s <- gsub("α", "$\\\\alpha$", s)
  s <- gsub("β", "$\\\\beta$", s)
  s <- gsub("γ", "$\\\\gamma$", s)
  s
}

fmt_num <- function(x) {
  case_when(
    abs(x) >= 10000 ~ formatC(x, format = "f", digits = 0, big.mark = ","),
    abs(x) >= 100 ~ formatC(x, format = "f", digits = 1),
    abs(x) >= 1 ~ formatC(x, format = "f", digits = 2),
    abs(x) >= 0.01 ~ formatC(x, format = "f", digits = 3),
    TRUE ~ formatC(x, format = "f", digits = 3)
  )
}

fmt_p <- function(p) ifelse(p < 0.001, "$<$0.001", formatC(p, format = "f", digits = 3))

cliffs_delta <- function(x, y) {
  nx <- length(x); ny <- length(y)
  greater <- sum(outer(x, y, ">"))
  lesser <- sum(outer(x, y, "<"))
  (greater - lesser) / (nx * ny)
}

long_df <- read_csv("../data/msd_long.csv", show_col_types = FALSE)
plasma <- long_df %>% filter(sample_type == "PLASMA") %>% distinct(sample_instance_id, assay, .keep_all = TRUE)

sjs_base <- plasma %>%
  filter(phenotype_category == "SJS/TEN", as_bool(baseline_plasma_7d)) %>%
  group_by(patient_id, assay) %>%
  arrange(days_post_onset, sample_instance_id) %>%
  slice(1) %>% ungroup()

ctrl <- plasma %>% filter(phenotype_category == "RECOVERED")

# ============= TABLE S2 =============
cat("%%% TABLE S2: Plasma SJS vs Controls %%%\n")
combined <- bind_rows(sjs_base %>% mutate(group = "SJS"), ctrl %>% mutate(group = "CTRL"))

s2 <- combined %>%
  group_by(assay) %>%
  summarise(
    med_sjs = median(value_pg_ml[group == "SJS"]),
    med_ctrl = median(value_pg_ml[group == "CTRL"]),
    fc = median(value_pg_ml[group == "SJS"]) / median(value_pg_ml[group == "CTRL"]),
    delta = cliffs_delta(value_pg_ml[group == "SJS"], value_pg_ml[group == "CTRL"]),
    p_value = wilcox.test(value_pg_ml ~ group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(p_value)

midrule_done <- FALSE
for (i in seq_len(nrow(s2))) {
  r <- s2[i, ]
  if (!midrule_done && r$fdr >= 0.10) {
    cat("\\midrule\n")
    midrule_done <- TRUE
  }
  d_str <- if (r$delta >= 0) sprintf("%.2f", r$delta) else sprintf("$-$%.2f", abs(r$delta))
  cat(sprintf("%s & %s & %s & %.2f & %s & %s & %s \\\\\n",
    escape_latex(r$assay), fmt_num(r$med_sjs), fmt_num(r$med_ctrl),
    r$fc, d_str, fmt_p(r$p_value), fmt_p(r$fdr)))
}

# ============= TABLE S3: Mortality =============
cat("\n%%% TABLE S3: Mortality %%%\n")
dead <- sjs_base %>% filter(deceased == TRUE)
alive <- sjs_base %>% filter(deceased == FALSE)
cat(sprintf("%% Dead: %d, Alive: %d\n", n_distinct(dead$patient_id), n_distinct(alive$patient_id)))

mort_combined <- bind_rows(dead %>% mutate(group = "DEAD"), alive %>% mutate(group = "ALIVE"))

s3 <- mort_combined %>%
  group_by(assay) %>%
  summarise(
    med_dead = median(value_pg_ml[group == "DEAD"]),
    med_alive = median(value_pg_ml[group == "ALIVE"]),
    fc = median(value_pg_ml[group == "DEAD"]) / median(value_pg_ml[group == "ALIVE"]),
    delta = cliffs_delta(value_pg_ml[group == "DEAD"], value_pg_ml[group == "ALIVE"]),
    p_value = wilcox.test(value_pg_ml ~ group)$p.value,
    .groups = "drop"
  ) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(p_value)

cat(sprintf("%% FDR<0.10: %d\n", sum(s3$fdr < 0.10)))

for (i in seq_len(nrow(s3))) {
  r <- s3[i, ]
  d_str <- if (r$delta >= 0) sprintf("%.2f", r$delta) else sprintf("$-$%.2f", abs(r$delta))
  cat(sprintf("%s & %s & %s & %.2f & %s & %s & %s \\\\\n",
    escape_latex(r$assay), fmt_num(r$med_dead), fmt_num(r$med_alive),
    r$fc, d_str, fmt_p(r$p_value), fmt_p(r$fdr)))
}

# ============= TABLE S4: Compartmentalization =============
cat("\n%%% TABLE S4: Compartmentalization %%%\n")
pairs <- read_csv("../data/paired_samples.csv", show_col_types = FALSE)
sjs_pids <- long_df %>% filter(phenotype_category == "SJS/TEN") %>% distinct(patient_id) %>% pull()
sjs_pairs <- pairs %>% filter(patient_id %in% sjs_pids)
cat(sprintf("%% Patients: %d, Pairs: %d\n", n_distinct(sjs_pairs$patient_id), nrow(sjs_pairs)))

bfs <- long_df %>% filter(sample_type == "BFS") %>% distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  select(sample_instance_id, assay, bfs_value = value_pg_ml)
pla <- long_df %>% filter(sample_type == "PLASMA") %>% distinct(sample_instance_id, assay, .keep_all = TRUE) %>%
  select(sample_instance_id, assay, plasma_value = value_pg_ml)

assays <- sort(unique(long_df$assay))
s4_list <- list()

for (a in assays) {
  patient_ratios <- c()
  for (pid in unique(sjs_pairs$patient_id)) {
    pp <- sjs_pairs %>% filter(patient_id == pid)
    bfs_ids <- unique(pp$bfs_sample_instance_id)
    pla_ids <- unique(pp$plasma_sample_instance_id)
    bfs_vals <- bfs %>% filter(sample_instance_id %in% bfs_ids, assay == a) %>% pull(bfs_value)
    pla_vals <- pla %>% filter(sample_instance_id %in% pla_ids, assay == a) %>% pull(plasma_value)
    if (length(bfs_vals) > 0 && length(pla_vals) > 0) {
      ratio <- mean(log10(bfs_vals + 0.001)) - mean(log10(pla_vals + 0.001))
      patient_ratios <- c(patient_ratios, ratio)
    }
  }
  if (length(patient_ratios) >= 3) {
    wt <- wilcox.test(patient_ratios, mu = 0)
    s4_list[[length(s4_list) + 1]] <- tibble(
      assay = a, mean_ratio = mean(patient_ratios),
      se = sd(patient_ratios) / sqrt(length(patient_ratios)),
      linear_fold = 10^abs(mean(patient_ratios)),
      p_value = wt$p.value, n = length(patient_ratios)
    )
  }
}

s4 <- bind_rows(s4_list) %>% mutate(fdr = p.adjust(p_value, method = "BH")) %>% arrange(desc(mean_ratio))
n_bfs <- sum(s4$fdr < 0.05 & s4$mean_ratio > 0)
n_pla <- sum(s4$fdr < 0.05 & s4$mean_ratio < 0)
n_ns <- sum(s4$fdr >= 0.05)
cat(sprintf("%% BFS-enriched: %d, Plasma-enriched: %d, N.S.: %d\n", n_bfs, n_pla, n_ns))

# BFS-enriched
bfs_rows <- s4 %>% filter(mean_ratio > 0, fdr < 0.05) %>% arrange(desc(mean_ratio))
for (i in seq_len(nrow(bfs_rows))) {
  r <- bfs_rows[i, ]
  lf <- if (r$linear_fold >= 10) sprintf("%.0f$\\\\times$", r$linear_fold) else sprintf("%.1f$\\\\times$", r$linear_fold)
  cat(sprintf("%s & %.2f & %.2f & %s & %s & %s \\\\\n",
    escape_latex(r$assay), r$mean_ratio, r$se, lf, fmt_p(r$p_value), fmt_p(r$fdr)))
}

# N.S.
ns_rows <- s4 %>% filter(fdr >= 0.05)
if (nrow(ns_rows) > 0) {
  cat("\\midrule\n")
  for (i in seq_len(nrow(ns_rows))) {
    r <- ns_rows[i, ]
    cat(sprintf("%s & %.2f & %.2f & n.s. & %s & %s \\\\\n",
      escape_latex(r$assay), r$mean_ratio, r$se, fmt_p(r$p_value), fmt_p(r$fdr)))
  }
}

# Plasma-enriched
pla_rows <- s4 %>% filter(mean_ratio < 0, fdr < 0.05) %>% arrange(mean_ratio)
if (nrow(pla_rows) > 0) {
  cat("\\midrule\n")
  for (i in seq_len(nrow(pla_rows))) {
    r <- pla_rows[i, ]
    lf <- sprintf("%.1f$\\\\times$ P", r$linear_fold)
    cat(sprintf("%s & %.2f & %.2f & %s & %s & %s \\\\\n",
      escape_latex(r$assay), r$mean_ratio, r$se, lf, fmt_p(r$p_value), fmt_p(r$fdr)))
  }
}
