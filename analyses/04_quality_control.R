# --- 04_quality_control.R -----------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Quality control tables and figures for the cohort set in the config on the
# same samples and targets as script 03. For each target: plate effects (ICC,
# F-test, Tukey), SC CVs from script 02b, detectability and zero reads, joined
# to the differential abundance results. Also per-sample, per-plate and PCA
# covariate tables.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(lme4)
library(readxl)

source("00_config.R")

dir.create(RESULTS_04_DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(SC_DRIFT_FILE)) {
  stop("SC drift file not found, run 02b first: ", SC_DRIFT_FILE)
}

# QC limits. The values are those listed in the NULISAseqR user guide
ICC_MAX        <- 10     # % of a target's variance that comes from plate
INTRA_CV_MAX   <- 10     # %
INTER_CV_MAX   <- 15     # %
RUN_DETECT_MIN <- 90     # % of targets detectable on a plate
BATCH_F_P      <- 0.01
BATCH_TUKEY_P  <- 0.01

# covariates compared with the principal components
CANDIDATE_COVARIATES <- c("phenotype_clean", "PlateID", "age", "sex_clean",
                          "pct_above_lod", "sample_qc_flag", "study_arm",
                          "age_at_diagnosis", "family_history_pd", "region_for_qc")

save_png <- function(plot, name, w = 10, h = 7) {
  ggsave(file.path(RESULTS_04_DIR, paste0(name, "_Neuro220.png")),
         plot, width = w, height = h, dpi = 300)
}


# --- Build the analysis cohort ------------------------------------------------
se <- readRDS(SE_MERGED)

se <- se[, colData(se)$phenotype_clean %in% c("PD", "Control")]
se <- se[, !colnames(se) %in% IDENTITY_EXCLUDE]

meta <- as.data.frame(colData(se))
se   <- se[, complete.cases(meta[, c("phenotype_clean", DA_COVARIATES), drop = FALSE])]

n_measured <- rowSums(!is.na(assay(se, "npq")))
se <- se[n_measured >= MIN_SAMPLES_PER_TARGET, ]
se <- se[!rownames(se) %in% EXCLUDE_FROM_DA, ]

expr  <- assay(se, "npq")
meta  <- as.data.frame(colData(se))
plate <- factor(meta$PlateID)

message("Samples: ", ncol(expr), " | targets: ", nrow(expr), " | plates: ", nlevels(plate))

# one row per target and sample, used by the figures
long <- as.data.frame(expr) %>%
  rownames_to_column("Target") %>%
  pivot_longer(-Target, names_to = "SampleName", values_to = "NPQ") %>%
  left_join(meta %>% select(SampleName, PlateID, phenotype_clean), by = "SampleName")


# --- Plate effect per target --------------------------------------------------
# ICC = percent of a target's variance that comes from plate (plate as a random
# effect). The F-test and Tukey test treat plate as a fixed effect. When plates
# were not randomized, note that a plate effect can also reflect phenotype.
icc_one_target <- function(npq, plate) {
  d  <- data.frame(npq = npq, plate = plate)
  vc <- as.data.frame(VarCorr(lmer(npq ~ 1 + (1 | plate), data = d,
                                   control = lmerControl(calc.derivs = FALSE))))
  plate_var <- vc$vcov[vc$grp == "plate"]
  resid_var <- vc$vcov[vc$grp == "Residual"]

  fit   <- aov(npq ~ plate, data = d)
  tukey <- suppressWarnings(TukeyHSD(fit)$plate)

  data.frame(ICC            = 100 * plate_var / (plate_var + resid_var),
             plate_F_pvalue = summary(fit)[[1]][["Pr(>F)"]][1],
             tukey_min_p    = if (is.null(tukey)) NA_real_ else min(tukey[, "p adj"], na.rm = TRUE))
}

# a target whose model fails gets NA
icc <- map_dfr(rownames(expr), function(tg) {
  res <- tryCatch(icc_one_target(expr[tg, ], plate),
                  error = function(e) data.frame(ICC = NA_real_, plate_F_pvalue = NA_real_,
                                                 tukey_min_p = NA_real_))
  res$Target <- tg
  res
})
message("Targets where the plate model failed (ICC is NA): ", sum(is.na(icc$ICC)))

# skewness of each target's NPQ distribution
skewness <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3) return(NA_real_)
  mean((x - mean(x))^3) / sd(x)^3
}
shape <- data.frame(Target = rownames(expr), skewness = round(apply(expr, 1, skewness), 3))


# --- Target QC table ----------------------------------------------------------
# SC CVs from script 02b
sc_cv <- read.csv(SC_DRIFT_FILE) %>%
  select(Target, intra_cv = intra_cv_median, intra_cv_max, worst_plate, inter_cv)

# differential abundance results from script 03
da <- read.csv(file.path(RESULTS_03_DIR, "DA_results_all_Neuro220.csv"), stringsAsFactors = FALSE) %>%
  select(Target, logFC, P.Value, adj.P.Val, direction, in_meta6,
         any_of(c("P_noQCwarn", "P_noOutlier", "robust")))

qc_target <- as.data.frame(rowData(se)) %>%
  select(Target, category, detectability, zero_prop, na_prop, low_detect_flag) %>%
  left_join(icc,   by = "Target") %>%
  left_join(shape, by = "Target") %>%
  left_join(sc_cv, by = "Target") %>%
  left_join(da,    by = "Target") %>%
  mutate(
    # one flag per criterion. A missing value counts as not meeting it.
    sig               = !is.na(adj.P.Val) & adj.P.Val < FDR_THRESHOLD,
    low_batch_icc     = !is.na(ICC) & ICC < ICC_MAX,
    good_intra_cv     = !is.na(intra_cv) & intra_cv < INTRA_CV_MAX,
    good_inter_cv     = !is.na(inter_cv) & inter_cv < INTER_CV_MAX,
    well_detected     = !is.na(detectability) & detectability >= DET_THRESH,
    cv_measurable     = !is.na(intra_cv) & !is.na(inter_cv),
    detect_measurable = !is.na(detectability),
    # batch-effect target: all three plate criteria met
    batch_effect_target = !is.na(ICC) & ICC > ICC_MAX &
                          !is.na(plate_F_pvalue) & plate_F_pvalue < BATCH_F_P &
                          !is.na(tukey_min_p) & tukey_min_p < BATCH_TUKEY_P,
    # high confidence: significant and every criterion above met
    high_confidence = sig & low_batch_icc & good_intra_cv & good_inter_cv & well_detected) %>%
  arrange(desc(sig), P.Value)

message("Batch-effect targets: ", sum(qc_target$batch_effect_target, na.rm = TRUE), " of ", nrow(qc_target))
message("Significant targets: ", sum(qc_target$sig),
        " | of those, high confidence: ", sum(qc_target$high_confidence, na.rm = TRUE))


# --- Zero reads per target ----------------------------------------------------
# NPQ of exactly 0 means zero reads. zero_gap is the difference in percent of
# zeros between PD and control.
is_pd   <- meta$phenotype_clean == "PD"
is_ctrl <- meta$phenotype_clean == "Control"

zero_report <- lapply(rownames(expr), function(tg) {
  y <- expr[tg, ]
  data.frame(Target        = tg,
             n             = sum(!is.na(y)),
             pct_zero      = round(100 * mean(y == 0, na.rm = TRUE), 2),
             pct_zero_PD   = round(100 * mean(y[is_pd] == 0, na.rm = TRUE), 2),
             pct_zero_Ctrl = round(100 * mean(y[is_ctrl] == 0, na.rm = TRUE), 2))
}) %>%
  bind_rows() %>%
  mutate(zero_gap = round(abs(pct_zero_PD - pct_zero_Ctrl), 2)) %>%
  left_join(qc_target %>% select(Target, category, detectability, sig, adj.P.Val,
                                 logFC, high_confidence, ICC, intra_cv, inter_cv),
            by = "Target") %>%
  mutate(zero_flag           = pct_zero > 5,
         zero_imbalance_flag = zero_gap > 5,
         cohort = COHORT, panel = "Neuro220") %>%
  select(cohort, panel, Target, category, n, pct_zero, pct_zero_PD, pct_zero_Ctrl,
         zero_gap, zero_flag, zero_imbalance_flag, detectability,
         sig, logFC, adj.P.Val, high_confidence, ICC, intra_cv, inter_cv) %>%
  arrange(desc(zero_gap), desc(pct_zero))

write.csv(zero_report, file.path(RESULTS_04_DIR, "zero_report_Neuro220.csv"), row.names = FALSE)

message("Targets with more than 5% zeros: ", sum(zero_report$zero_flag),
        " | with a PD/control zero gap above 5 points: ", sum(zero_report$zero_imbalance_flag))

# the zero columns go on the target table too so one file has every flag
qc_target <- qc_target %>%
  left_join(zero_report %>% select(Target, zero_gap, zero_imbalance_flag), by = "Target")

write.csv(qc_target, file.path(RESULTS_04_DIR, "qc_target_Neuro220.csv"), row.names = FALSE)


# --- Target by plate table ----------------------------------------------------
# The NPQ file is read again here because the LOD is given per plate
npq_long <- bind_rows(lapply(file.path(NPQ_DIR, NPQ_FILE), function(f) {
  read_excel(f, sheet = 1, skip = NPQ_SKIP, na = "NA") %>%
    mutate(across(any_of(c("NPQ", "targetLOD_NPQ", "LOD")), as.numeric))
})) %>%
  rename(any_of(c(LOD = "targetLOD_NPQ")))

npq_long$Target <- fix_target_names(npq_long$Target)

npq_long <- npq_long %>% filter(SampleName %in% colnames(expr), Target %in% rownames(expr))
message("Samples found in the NPQ file: ", n_distinct(npq_long$SampleName), " of ", ncol(expr))

target_by_plate <- npq_long %>%
  group_by(Target, PlateID) %>%
  summarise(n             = n(),
            median_npq    = round(median(NPQ, na.rm = TRUE), 3),
            detectability = round(mean(NPQ > LOD, na.rm = TRUE), 3),
            n_zero        = sum(!is.na(NPQ) & NPQ == 0),
            .groups = "drop") %>%
  group_by(Target) %>%
  mutate(delta_median = round(median_npq - median(median_npq, na.rm = TRUE), 3)) %>%
  ungroup()

write.csv(target_by_plate, file.path(RESULTS_04_DIR, "qc_target_by_plate_Neuro220.csv"),
          row.names = FALSE)


# --- PCA and sample table -----------------------------------------------------
pca     <- prcomp(t(expr), scale. = TRUE, center = TRUE)
pct_var <- 100 * pca$sdev^2 / sum(pca$sdev^2)
n_pc    <- min(10, ncol(pca$x))

pc_df <- as.data.frame(pca$x[, 1:n_pc])
pc_df$SampleName <- colnames(expr)
pc_meta <- left_join(pc_df, meta, by = "SampleName")

qc_sample <- meta %>%
  select(SampleName, DONOR_ID, PlateID, SampleQC, sample_qc_flag,
         pct_above_lod, detectability_flag, phenotype_clean, age, sex_clean) %>%
  left_join(pc_df %>% select(SampleName, PC1:PC5), by = "SampleName")

write.csv(qc_sample, file.path(RESULTS_04_DIR, "qc_sample_Neuro220.csv"), row.names = FALSE)


# --- Plate table --------------------------------------------------------------
# run detectability = percent of targets detectable in more than half the samples on a plate
run_detect <- target_by_plate %>%
  group_by(PlateID) %>%
  summarise(run_detectability = round(100 * mean(detectability > 0.5, na.rm = TRUE), 1),
            .groups = "drop")

qc_plate <- meta %>%
  group_by(PlateID) %>%
  summarise(n_samples            = n(),
            n_PD                 = sum(phenotype_clean == "PD"),
            n_Control            = sum(phenotype_clean == "Control"),
            pct_PD               = round(100 * mean(phenotype_clean == "PD"), 1),
            n_qc_warn            = sum(sample_qc_flag, na.rm = TRUE),
            median_sample_detect = round(median(pct_above_lod, na.rm = TRUE), 1),
            median_age           = round(median(age, na.rm = TRUE), 1),
            .groups = "drop") %>%
  left_join(run_detect, by = "PlateID") %>%
  mutate(run_detect_pass = run_detectability >= RUN_DETECT_MIN)

# Is phenotype spread evenly across plates? If not, plate effects partly
# reflect phenotype and cannot be read as batch alone.
balance <- suppressWarnings(chisq.test(table(meta$PlateID, meta$phenotype_clean)))
qc_plate$phenotype_plate_chisq_p <- signif(balance$p.value, 4)
message("Phenotype by plate chi-squared p: ", signif(balance$p.value, 3),
        " | plates below ", RUN_DETECT_MIN, "% run detectability: ",
        sum(!qc_plate$run_detect_pass), " of ", nrow(qc_plate))

write.csv(qc_plate, file.path(RESULTS_04_DIR, "qc_plate_Neuro220.csv"), row.names = FALSE)


# --- Variance in each PC explained by each covariate --------------------------
pc_r2 <- function(pc, covariate) {
  d <- data.frame(pc = pc, x = covariate)
  d <- d[complete.cases(d), ]
  if (nrow(d) < 10 || length(unique(d$x)) < 2) return(NA_real_)
  tryCatch(summary(lm(pc ~ x, data = d))$r.squared, error = function(e) NA_real_)
}

covars <- intersect(CANDIDATE_COVARIATES, colnames(pc_meta))
cov_r2 <- expand.grid(covariate = covars, PC = paste0("PC", 1:n_pc), stringsAsFactors = FALSE) %>%
  mutate(r2 = round(map2_dbl(PC, covariate, ~ pc_r2(pc_meta[[.x]], pc_meta[[.y]])), 4))

write.csv(cov_r2, file.path(RESULTS_04_DIR, "qc_covariate_pc_r2_Neuro220.csv"), row.names = FALSE)


# --- Summary ------------------------------------------------------------------
qc_summary <- data.frame(
  panel                 = "Neuro220",
  n_targets             = nrow(qc_target),
  n_sig                 = sum(qc_target$sig, na.rm = TRUE),
  n_high_confidence     = sum(qc_target$high_confidence, na.rm = TRUE),
  n_batch_effect        = sum(qc_target$batch_effect_target, na.rm = TRUE),
  n_icc_over_thr        = sum(qc_target$ICC > ICC_MAX, na.rm = TRUE),
  n_intra_cv_fail       = sum(qc_target$intra_cv >= INTRA_CV_MAX, na.rm = TRUE),
  n_inter_cv_fail       = sum(qc_target$inter_cv >= INTER_CV_MAX, na.rm = TRUE),
  n_cv_unmeasurable     = sum(!qc_target$cv_measurable),
  n_low_detect          = sum(qc_target$detectability < DET_THRESH, na.rm = TRUE),
  n_zero_imbalance      = sum(qc_target$zero_imbalance_flag, na.rm = TRUE),
  n_detect_unmeasurable = sum(!qc_target$detect_measurable)
)

write.csv(qc_summary, file.path(RESULTS_04_DIR, "qc_summary.csv"), row.names = FALSE)
print(qc_summary)


# --- Figures ------------------------------------------------------------------
theme_set(theme_bw(base_size = 11))

# 01. target shift by plate, all targets and the 30 with the highest ICC
hm_df <- target_by_plate %>%
  left_join(qc_target %>% select(Target, ICC), by = "Target") %>%
  mutate(Target = reorder(Target, ICC))

p01 <- ggplot(hm_df, aes(PlateID, Target, fill = delta_median)) +
  geom_tile() +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato",
                       midpoint = 0, name = "median NPQ\n- target median") +
  labs(title = "Neuro220: target shift by plate",
       subtitle = "Targets ordered by ICC (highest at top). A colored stripe = plate effect.",
       x = "Plate", y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 5),
        axis.text.y = element_text(size = 4))
save_png(p01, "01_target_by_plate_heatmap_all", 11, 12)

top_icc <- qc_target %>% arrange(desc(ICC)) %>% head(30) %>% pull(Target)

p01b <- ggplot(hm_df %>% filter(Target %in% top_icc), aes(PlateID, Target, fill = delta_median)) +
  geom_tile() +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato",
                       midpoint = 0, name = "median NPQ\n- target median") +
  labs(title = "Neuro220: 30 targets with the largest plate effects", x = "Plate", y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
save_png(p01b, "01b_target_by_plate_heatmap_top30", 10, 8)

# 02 and 03. Q-Q plots: NPQ against normal quantiles, colored by plate,
# with a reference line through the quartiles.
make_qq <- function(targets, title, subtitle, fname) {
  d <- long %>%
    filter(Target %in% targets, !is.na(NPQ)) %>%
    group_by(Target) %>%
    mutate(theoretical = qnorm(ppoints(n()))[rank(NPQ, ties.method = "first")]) %>%
    ungroup()
  refs <- d %>%
    group_by(Target) %>%
    summarise(y1 = quantile(NPQ, .25), y2 = quantile(NPQ, .75),
              x1 = qnorm(.25), x2 = qnorm(.75), .groups = "drop") %>%
    mutate(slope = (y2 - y1) / (x2 - x1), intercept = y1 - slope * x1)
  p <- ggplot(d, aes(theoretical, NPQ)) +
    geom_point(aes(color = PlateID), size = 0.6, alpha = 0.7) +
    geom_abline(data = refs, aes(slope = slope, intercept = intercept),
                color = "red", linewidth = 0.5) +
    facet_wrap(~ Target, scales = "free_y", ncol = 3) +
    labs(title = title, subtitle = subtitle, x = "Theoretical quantiles", y = "NPQ") +
    theme(legend.position = "none")
  save_png(p, fname, 10, 9)
}

top_hits <- qc_target %>% filter(sig) %>% arrange(P.Value) %>% head(9) %>% pull(Target)
if (length(top_hits) > 0) {
  make_qq(top_hits, "Neuro220: Q-Q for the top DA hits",
          "Points colored by plate; red line through the quartiles", "02_qq_top_hits")
}

least_detected <- qc_target %>% arrange(detectability) %>% head(9) %>% pull(Target)
make_qq(least_detected, "Neuro220: Q-Q for the 9 least detectable targets",
        "A spike at the floor means the model's normality assumption does not hold for that target",
        "03_qq_worst_detectability")

# 04. PCA colored by plate, phenotype and sex
pc_long <- pc_meta %>%
  select(PC1, PC2, Plate = PlateID, Phenotype = phenotype_clean, Sex = sex_clean) %>%
  pivot_longer(c(Plate, Phenotype, Sex), names_to = "variable", values_to = "value")

p04 <- ggplot(pc_long, aes(PC1, PC2, color = value)) +
  geom_point(size = 1.6, alpha = 0.7) +
  facet_wrap(~ variable) +
  labs(x = paste0("PC1 (", round(pct_var[1], 1), "%)"),
       y = paste0("PC2 (", round(pct_var[2], 1), "%)"),
       title = "Neuro220: PCA", color = NULL)
save_png(p04, "04_pca_panels", 12, 5)

# 05. NPQ distribution per sample, grouped by plate
p05 <- ggplot(long, aes(SampleName, NPQ, fill = PlateID)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.2) +
  facet_grid(~ PlateID, scales = "free_x", space = "free_x") +
  labs(title = "Neuro220: NPQ distribution per sample, grouped by plate",
       subtitle = "After normalization these should sit at similar medians", x = NULL) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "none", strip.text.x = element_text(size = 4, angle = 90))
save_png(p05, "05_sample_boxplots_by_plate", 16, 6)

# 06. sample detectability by plate
p06 <- ggplot(meta, aes(PlateID, pct_above_lod)) +
  geom_boxplot(outlier.size = 0.4, fill = "grey90") +
  geom_hline(yintercept = SAMPLE_DET_MIN * 100, linetype = "dashed", color = "tomato") +
  labs(title = "Neuro220: sample detectability by plate",
       subtitle = paste0("Dashed line = Alamar ", MATRIX_TYPE, " minimum (", SAMPLE_DET_MIN * 100, "%)"),
       x = "Plate", y = "% of targets above LOD") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
save_png(p06, "06_sample_detect_by_plate", 11, 6)

# 07. plate ICC: all targets, then the DA hits (or the 12 highest if there are no hits)
p07 <- ggplot(qc_target, aes(ICC)) +
  geom_histogram(binwidth = 1, fill = "grey70", color = "white") +
  geom_vline(xintercept = ICC_MAX, linetype = "dashed", color = "tomato") +
  labs(title = "Neuro220: plate ICC per target",
       subtitle = paste0("Dashed line = user guide limit (", ICC_MAX, "%)"),
       x = "ICC (% of variance from plate)", y = "Targets")
save_png(p07, "07_icc_distribution", 9, 5)

icc_top   <- qc_target %>% filter(sig) %>% arrange(desc(ICC)) %>% head(20)
icc_title <- "Neuro220: DA hits ordered by plate ICC"
if (nrow(icc_top) == 0) {
  icc_top   <- qc_target %>% arrange(desc(ICC)) %>% head(12)
  icc_title <- "Neuro220: 12 most batch-sensitive targets (no DA hits)"
}

p07b <- ggplot(icc_top, aes(reorder(Target, ICC), ICC, fill = ICC > ICC_MAX)) +
  geom_col() + coord_flip() +
  geom_hline(yintercept = ICC_MAX, linetype = "dashed", color = "tomato") +
  scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "tomato"),
                    name = paste0("ICC > ", ICC_MAX, "%")) +
  labs(title = icc_title, subtitle = "Red = plate effect; treat hits with caution",
       x = NULL, y = "ICC (%)")
save_png(p07b, "07b_icc_top_targets", 8, 5)

# 08. SC CV against target detectability
cv_long <- qc_target %>%
  select(Target, detectability, intra_cv, inter_cv, sig) %>%
  pivot_longer(c(intra_cv, inter_cv), names_to = "cv_type", values_to = "cv")

p08 <- ggplot(cv_long, aes(detectability * 100, cv, color = sig)) +
  geom_point(size = 1.4, alpha = 0.7) +
  facet_wrap(~ cv_type, scales = "free_y") +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "tomato"), name = "DA significant") +
  labs(title = "Neuro220: CV vs detectability",
       subtitle = "CV is measured on SC wells (pooled plasma controls), not on samples",
       x = "Target detectability (%)", y = "CV (%)")
save_png(p08, "08_cv_vs_detectability", 10, 5)

# 09. covariate by PC heatmap
p09 <- ggplot(cov_r2, aes(factor(PC, levels = paste0("PC", 1:n_pc)),
                          reorder(covariate, r2, function(z) max(z, na.rm = TRUE)),
                          fill = r2)) +
  geom_tile() +
  geom_text(aes(label = ifelse(r2 > 0.05, sprintf("%.2f", r2), "")), size = 2.6) +
  scale_fill_gradient(low = "white", high = "darkred", name = "R-squared", limits = c(0, 1)) +
  labs(title = "Neuro220: variance in each PC explained by each covariate", x = NULL, y = NULL)
save_png(p09, "09_covariate_pc_r2", 10, 6)

# 10. violins for the significant targets that meet every QC criterion
hc <- qc_target %>% filter(sig, high_confidence) %>% arrange(adj.P.Val) %>% head(12)
if (nrow(hc) > 0) {
  vd <- as.data.frame(expr[hc$Target, , drop = FALSE]) %>%
    rownames_to_column("Target") %>%
    pivot_longer(-Target, names_to = "SampleName", values_to = "NPQ") %>%
    left_join(meta %>% select(SampleName, phenotype_clean), by = "SampleName") %>%
    left_join(hc %>% select(Target, logFC, adj.P.Val), by = "Target") %>%
    mutate(lab = paste0(Target, "  logFC ", sprintf("%+.2f", logFC), ", FDR ", signif(adj.P.Val, 2)),
           phenotype_clean = factor(phenotype_clean, levels = c("Control", "PD")))

  p10 <- ggplot(vd, aes(phenotype_clean, NPQ, fill = phenotype_clean)) +
    geom_violin(alpha = 0.45, trim = FALSE) +
    geom_boxplot(width = 0.13, outlier.shape = NA, fill = "white") +
    geom_jitter(width = 0.09, alpha = 0.3, size = 0.9) +
    facet_wrap(~ lab, scales = "free_y") +
    scale_fill_manual(values = c(Control = "tomato", PD = "steelblue")) +
    labs(title = paste0(toupper(COHORT), ": significant targets passing all QC criteria"),
         subtitle = paste0(sum(meta$phenotype_clean == "PD"), " PD vs ",
                           sum(meta$phenotype_clean == "Control"), " Control | plate ", PLATE_CORRECTION),
         x = NULL, y = "NPQ (log2)") +
    theme(legend.position = "none")
  save_png(p10, "10_violin_high_confidence", 11, 8)
}