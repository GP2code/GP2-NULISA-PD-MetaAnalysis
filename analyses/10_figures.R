# --- 10_figures.R -------------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Manuscript figures from pipeline outputs
#   Figure 2   meta-analysis volcano and forest plots of the nine reportable proteins
#   Figure 3   replication in PPMI (V10 and baseline)
#   eFigure 1  sample control CVs and detectability by cohort
#   eFigure 2  NPQ of the nine proteins by cohort and diagnosis
#   eFigure 4  sex and age interactions with PD status
#   eFigure 5  plate-adjusted vs unadjusted, and random vs fixed effects
#   eFigure 6  residual Q-Q plots for the nine proteins
# Figure 1 and eFigure 3 are flow diagrams made outside R. Figure 4 is made by script 08.
# Run after scripts 01 to 03 for the five cohorts and both PPMI visits, script 05,
# script 06a with both META_INPUT values, script 06b and script 09.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(ggrepel)
library(patchwork)

source("00_config.R")

ms_dir <- file.path(PROJECT_DIR, "manuscript")
dir.create(ms_dir, showWarnings = FALSE)

# Arial if your machine has it (JAMA Neurol requirement) otherwise the default font
font <- if (any(grepl("Arial", suppressWarnings(system("fc-list : family", intern = TRUE))))) "Arial" else ""
message("Font: ", if (font == "") "default (Arial not found)" else font)
theme_set(theme_bw(base_size = 10, base_family = font))

save_fig <- function(plot, name, width, height) {
  ggsave(file.path(ms_dir, paste0(name, ".png")),  plot, width = width, height = height, dpi = 300)
  ggsave(file.path(ms_dir, paste0(name, ".pdf")),  plot, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(ms_dir, paste0(name, ".tiff")), plot, width = width, height = height, dpi = 300, compression = "lzw")
}

# P values for figure labels (note, no leading zero for JAMA Neurol) 
fmt_p <- function(p, digits = 3) {
  ifelse(p < 0.001, "P < .001", paste0("P = ", sub("^0", "", sprintf(paste0("%.", digits, "f"), p))))
}

# the five cohorts in the meta-analysis with labels used in the manuscript
cohorts   <- c(p111 = "Cohort 1", p118 = "Cohort 2", p121 = "Cohort 3", p136 = "Cohort 4", p149 = "Cohort 5")
# whether plate is in each cohort's model (the plate_adj rule in script 05)
use_plate <- c(p111 = TRUE, p118 = TRUE, p121 = FALSE, p136 = TRUE, p149 = TRUE)

pheno_cols <- c(Control = "#3E7CA6", PD = "#6BBF8A")
dir_cols   <- c("Up in PD" = "#6BBF8A", "Down in PD" = "#3E7CA6", "Not significant" = "grey80")

# meta-analysis results (script 06a) with and without plate adjustment
meta <- read.csv(file.path(PROJECT_DIR, "06a_meta_plate_adj",  "meta_results_plate_adj.csv"))
none <- read.csv(file.path(PROJECT_DIR, "06a_meta_plate_none", "meta_results_plate_none.csv"))

# the nine reportable hits
hits <- meta %>% filter(FDR_z < FDR_THRESHOLD, reportable_all) %>% arrange(P_z) %>% pull(Target)
stopifnot(length(hits) == 9)

# cohort estimates that went into the meta-analysis (script 05)
da <- read.csv(file.path(PROJECT_DIR, "DA_all_cohorts_combined_plate_adj.csv")) %>%
  filter(cohort %in% names(cohorts)) %>%
  mutate(study = cohorts[cohort])
stopifnot(n_distinct(da$cohort) == 5)

# samples analyzed in one cohort: the same filters as script 03
load_cohort <- function(co) {
  se <- readRDS(file.path(PROJECT_DIR, paste0("results_", co, "_v2_filter_none"), "02_merge_gp2",
                          paste0("se_", co, "_Neuro220_with_metadata.rds")))
  m  <- as.data.frame(colData(se))
  keep <- m$phenotype_clean %in% c("PD", "Control") & !m$SampleName %in% IDENTITY_EXCLUDE &
          complete.cases(m[, c("age", "sex_clean")])
  x <- assay(se, "npq")[setdiff(rownames(se), "APOE4"), keep]
  m <- m[keep, ]
  stopifnot(identical(colnames(x), m$SampleName), all(m$sex_clean %in% c("Female", "Male")))
  list(x = x, m = m)
}

dat <- lapply(names(cohorts), load_cohort)
names(dat) <- names(cohorts)

# one row per participant and cohort, with NPQ for the proteins asked for
long_npq <- function(targets) {
  bind_rows(lapply(names(cohorts), function(co) {
    m <- dat[[co]]$m
    bind_cols(tibble(cohort = cohorts[[co]],
                     phenotype = factor(m$phenotype_clean, levels = c("Control", "PD")),
                     sex = factor(m$sex_clean, levels = c("Female", "Male")), age = m$age),
              as_tibble(t(dat[[co]]$x[targets, , drop = FALSE])))
  }))
}


# --- Figure 2: volcano and forest plots ---------------------------------------

vol <- meta %>%
  mutate(y = -log10(P_z),
         direction = case_when(FDR_z < FDR_THRESHOLD & logFC > 0 ~ "Up in PD",
                               FDR_z < FDR_THRESHOLD & logFC < 0 ~ "Down in PD",
                               TRUE ~ "Not significant"))
fdr_line <- -log10(max(vol$P_z[vol$FDR_z < FDR_THRESHOLD]))

# an asterisk marks proteins below the detectability threshold in at least one cohort
vol_lab <- vol %>% filter(FDR_z < FDR_THRESHOLD) %>%
  mutate(label = ifelse(reportable_all, Target, paste0(Target, "*")))

p_volcano <- ggplot(vol, aes(logFC, y, color = direction)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
  geom_hline(yintercept = fdr_line, linetype = "dashed", color = "grey30") +
  geom_point(size = 2.4, alpha = 0.8) +
  geom_label_repel(data = vol_lab, aes(label = label), color = "black", fill = "white",
                   family = font, size = 3.4, label.size = 0.2, label.padding = 0.15,
                   max.overlaps = Inf, min.segment.length = 0, seed = 1) +
  scale_color_manual(values = dir_cols, name = NULL) +
  labs(x = "log2 fold change (PD vs control)", y = expression(-log[10]~italic(P))) +
  theme(legend.position = "bottom")

# cohort estimates and the pooled estimate for each of the nine proteins
forest <- bind_rows(
  da %>% filter(Target %in% hits) %>%
    transmute(Target, study, est = logFC, lo = logFC - 1.96 * SE, hi = logFC + 1.96 * SE, type = "Cohort"),
  meta %>% filter(Target %in% hits) %>%
    transmute(Target, study = "Pooled", est = logFC, lo = ci_lb, hi = ci_ub, type = "Pooled")) %>%
  mutate(study  = factor(study, levels = rev(c(unname(cohorts), "Pooled"))),
         Target = factor(Target, levels = hits))
stopifnot(nrow(forest) == 54, !anyNA(forest$study))       # 9 proteins x (5 cohorts + pooled)

# heterogeneity in the panel headers
het <- meta %>% filter(Target %in% hits) %>%
  mutate(strip = sprintf("%s\nI\u00b2 = %.0f%%; \u03c4 = %.2f\nQ = %.1f (df = %d); %s",
                         Target, I2, tau, Q, Q_df, fmt_p(P_Q, ifelse(P_Q < 0.01, 3, 2))))

p_forest <- ggplot(forest, aes(est, study)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y", color = "grey60", linewidth = 0.5) +
  geom_point(aes(shape = type, size = type, fill = type)) +
  scale_shape_manual(values = c(Cohort = 21, Pooled = 23)) +
  scale_size_manual(values = c(Cohort = 2.2, Pooled = 3.4)) +
  scale_fill_manual(values = c(Cohort = "#3E7CA6", Pooled = "#D98C3F")) +
  scale_x_continuous(n.breaks = 3, expand = expansion(mult = 0.1)) +
  scale_y_discrete(expand = expansion(add = 0.8)) +
  facet_wrap(~ Target, ncol = 3, scales = "free_x", labeller = as_labeller(setNames(het$strip, het$Target))) +
  labs(x = "log2 fold change (PD vs control)", y = NULL) +
  theme(legend.position = "none", panel.spacing.x = unit(1.2, "lines"),
        strip.background = element_rect(fill = "white"), strip.text = element_text(size = 8.5))

fig2 <- p_volcano + p_forest +
  plot_layout(widths = c(1, 1.15)) + plot_annotation(tag_levels = "A") &
  theme(text = element_text(size = 11), plot.tag = element_text(size = 14, face = "bold"))
save_fig(fig2, "Figure2_meta_volcano_forest", 12.5, 8)


# --- Figure 3: replication in PPMI --------------------------------------------

ppmi_da <- function(cohort) {
  read.csv(file.path(PROJECT_DIR, paste0("results_", cohort, "_v2_filter_none"),
                     "03_differential_abundance_plate_adj", "DA_results_all_Neuro220.csv"))
}
ppmi_v10 <- ppmi_da("p_ppmi_v10")
ppmi_bl  <- ppmi_da("p_ppmi")
stopifnot(all(hits %in% ppmi_v10$Target), all(hits %in% ppmi_bl$Target))

# A: meta-analysis estimate against the PPMI V10 estimate
rep9 <- meta %>% filter(Target %in% hits) %>% select(Target, logFC_meta = logFC) %>%
  inner_join(select(ppmi_v10, Target, logFC_ppmi = logFC), by = "Target") %>%
  mutate(direction = ifelse(logFC_meta > 0, "Up in PD", "Down in PD"))

# the axes are fixed, so stop if a protein would fall outside them and not be drawn
x_lim <- c(-0.55, 0.55); y_lim <- c(-0.4, 0.7)
stopifnot(nrow(rep9) == 9, abs(rep9$logFC_meta) < 0.55, rep9$logFC_ppmi > -0.4, rep9$logFC_ppmi < 0.7)

theme_fig3 <- theme(panel.grid.minor = element_blank(), axis.text = element_text(size = 9, color = "black"),
                    legend.position = "bottom", legend.text = element_text(size = 9),
                    legend.margin = margin(0, 0, 0, 0), plot.tag = element_text(size = 12, face = "bold"))

fig3a <- ggplot(rep9, aes(logFC_meta, logFC_ppmi)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
  geom_abline(linetype = "dashed", color = "grey70") +
  geom_point(aes(color = direction), size = 2.5) +
  geom_text_repel(aes(label = Target), size = 3.2, seed = 1, family = font,
                  box.padding = 0.4, min.segment.length = 0, segment.color = "grey40") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.2, vjust = 1.8, size = 3.2, family = font,
           label = sprintf("r = %.2f", cor(rep9$logFC_meta, rep9$logFC_ppmi))) +
  scale_color_manual(values = dir_cols[1:2], name = NULL) +
  scale_x_continuous(limits = x_lim) + scale_y_continuous(limits = y_lim) +
  labs(x = "Meta-analysis (log2 fold change)", y = "PPMI follow-up (log2 fold change)") +
  theme_fig3

# B: the three estimates for each protein
studies <- c("Meta-analysis", "PPMI follow-up", "PPMI baseline")
one_ppmi <- function(d, label) {
  d %>% filter(Target %in% hits) %>%
    transmute(Target, study = label, est = logFC, lo = logFC - 1.96 * SE, hi = logFC + 1.96 * SE)
}
rep_forest <- bind_rows(
  meta %>% filter(Target %in% hits) %>% transmute(Target, study = studies[1], est = logFC, lo = ci_lb, hi = ci_ub),
  one_ppmi(ppmi_v10, studies[2]), one_ppmi(ppmi_bl, studies[3])) %>%
  mutate(Target = factor(Target, levels = rev(hits)), study = factor(study, levels = studies))
stopifnot(nrow(rep_forest) == 27)

fig3b <- ggplot(rep_forest, aes(est, Target, color = study, shape = study)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.7), size = 0.35, linewidth = 0.5) +
  scale_color_manual(values = c("Meta-analysis" = "#D98C3F", "PPMI follow-up" = "grey30",
                                "PPMI baseline" = "grey65"), name = NULL) +
  scale_shape_manual(values = c("Meta-analysis" = 16, "PPMI follow-up" = 16, "PPMI baseline" = 15), name = NULL) +
  labs(x = "log2 fold change (PD vs control)", y = NULL) +
  theme_fig3

fig3 <- fig3a + fig3b +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", legend.box = "horizontal")
save_fig(fig3, "Figure3_ppmi_replication", 7.5, 5)


# --- eFigure 1: sample control CVs and detectability --------------------------

# eTable 4 from script 09 holds the values plotted here
etable4 <- read.csv(file.path(ms_dir, "eTable4_cv_detectability.csv"))

cv_long <- etable4 %>%
  pivot_longer(c(intra_plate_CV, inter_plate_CV), names_to = "type", values_to = "cv") %>%
  mutate(type = factor(type, levels = c("intra_plate_CV", "inter_plate_CV"),
                       labels = c("Intra-plate CV", "Inter-plate CV"))) %>%
  filter(!is.na(cv))

# dashed lines: Alamar's thresholds of 10% (intra-plate) and 15% (inter-plate)
benchmark <- data.frame(type = factor(levels(cv_long$type), levels = levels(cv_long$type)), y = c(10, 15))

# the y axis stops at 40%, so say how many points lie above it
message("eFigure 1: CVs above 40% (not drawn): ", sum(cv_long$cv > 40), " of ", nrow(cv_long))

p_cv <- ggplot(cv_long, aes(Cohort, cv)) +
  geom_boxplot(outliers = FALSE, fill = "grey90", linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 0.4, alpha = 0.3, color = "#3E7CA6") +
  geom_hline(data = benchmark, aes(yintercept = y), linetype = "dashed", color = "grey30") +
  facet_wrap(~ type) +
  coord_cartesian(ylim = c(0, 40)) +
  labs(x = NULL, y = "CV of sample control wells (%)")

# dashed line: Alamar's 50% detectability threshold. Targets with no LOD are not shown.
p_detect <- ggplot(filter(etable4, !is.na(detectability_pct)), aes(Cohort, detectability_pct)) +
  geom_boxplot(outliers = FALSE, fill = "grey90", linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 0.4, alpha = 0.3, color = "#3E7CA6") +
  geom_hline(yintercept = 50, linetype = "dashed", color = "grey30") +
  labs(x = NULL, y = "Samples above LOD per protein (%)")

save_fig(p_cv / p_detect + plot_annotation(tag_levels = "A"), "eFigure1_assay_qc", 7, 6)


# --- eFigure 2: NPQ of the nine proteins by cohort and diagnosis --------------

box_df <- long_npq(hits) %>%
  pivot_longer(all_of(hits), names_to = "Target", values_to = "NPQ") %>%
  mutate(Target = factor(Target, levels = hits), cohort = sub("Cohort ", "", cohort))

# points beyond the 0.5th and 99.5th percentiles are not drawn; the boxes use all values
box_pts <- box_df %>% group_by(Target) %>%
  filter(between(NPQ, quantile(NPQ, 0.005), quantile(NPQ, 0.995))) %>% ungroup()

p_box <- ggplot(box_df, aes(cohort, NPQ, fill = phenotype)) +
  geom_boxplot(outliers = FALSE, alpha = 0.5, width = 0.7, linewidth = 0.3,
               position = position_dodge(0.8), key_glyph = "rect") +
  geom_point(data = box_pts, aes(color = phenotype), size = 0.3, alpha = 0.15, show.legend = FALSE,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  scale_fill_manual(values = pheno_cols, name = NULL) +
  scale_color_manual(values = pheno_cols) +
  facet_wrap(~ Target, ncol = 3, scales = "free_y") +
  labs(x = "Cohort", y = "NPQ (log2)") +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "white"),
        strip.text = element_text(face = "bold"), legend.position = "bottom")
save_fig(p_box, "eFigure2_boxplots_9_proteins", 7, 6.5)


# --- eFigure 4: sex and age interactions --------------------------------------

# interaction results from script 06b
int_dir  <- file.path(PROJECT_DIR, "06b_interaction")
meta_sex <- read.csv(file.path(int_dir, "meta_interaction_sex.csv")) %>% arrange(P)
meta_age <- read.csv(file.path(int_dir, "meta_interaction_age.csv")) %>% arrange(P)

# script 06b labels cohorts by name; match them to the cohort codes through the script 05 table
per_int <- read.csv(file.path(int_dir, "interaction_per_cohort.csv"))
per_int$study <- cohorts[da$cohort[match(per_int$cohort, da$cohort_label)]]
stopifnot(!anyNA(per_int$study))

# proteins shown: the three smallest P values for sex; NEFL and the two smallest for age
sex_top     <- head(meta_sex$Target, 3)
age_targets <- c("NEFL", head(setdiff(meta_age$Target, "NEFL"), 2))

# A, B: volcano of the pooled interaction estimates (nominal P only)
int_volcano <- function(m, xlab, title) {
  m <- m %>% mutate(group = case_when(P < 0.05 & estimate > 0 ~ "Positive (P < 0.05)",
                                      P < 0.05 & estimate < 0 ~ "Negative (P < 0.05)",
                                      TRUE ~ "Not significant"))
  lab <- m %>% filter(P < 0.05) %>% arrange(P) %>% head(6)
  ggplot(m, aes(estimate, -log10(P), color = group)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "grey50") +
    geom_point(size = 1.6, alpha = 0.8) +
    geom_label_repel(data = lab, aes(label = Target), color = "black", fill = "white",
                     size = 3.5, label.size = 0.2, label.padding = 0.12, family = font,
                     max.overlaps = Inf, min.segment.length = 0, seed = 1) +
    scale_color_manual(values = c("Positive (P < 0.05)" = "#B2182B", "Negative (P < 0.05)" = "#2166AC",
                                  "Not significant" = "grey80"),
                       limits = c("Positive (P < 0.05)", "Negative (P < 0.05)", "Not significant"), name = NULL) +
    labs(x = xlab, y = expression(-log[10]~italic(P)), title = title) +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5, face = "bold", size = 10))
}

# C, D: cohort and pooled interaction estimates
int_forest <- function(term, m, targets, xlab) {
  est <- per_int[[paste0(term, "_est")]]; se <- per_int[[paste0(term, "_se")]]
  fp <- bind_rows(
    per_int %>% mutate(est = est, lo = est - 1.96 * se, hi = est + 1.96 * se, type = "Cohort") %>%
      filter(Target %in% targets) %>% select(Target, study, est, lo, hi, type),
    m %>% filter(Target %in% targets) %>%
      transmute(Target, study = "Pooled", est = estimate, lo = ci_lb, hi = ci_ub, type = "Pooled")) %>%
    mutate(study  = factor(study, levels = rev(c(unname(cohorts), "Pooled"))),
           Target = factor(Target, levels = targets))
  stopifnot(nrow(fp) == 18)
  strips <- m %>% filter(Target %in% targets) %>%
    mutate(s = sprintf("%s\n%s\nI\u00b2 = %.0f%%", Target, fmt_p(P), I2))
  ggplot(fp, aes(est, study)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_segment(aes(x = lo, xend = hi, yend = study), color = "grey60", linewidth = 0.5) +
    geom_point(aes(shape = type, size = type, fill = type)) +
    scale_shape_manual(values = c(Cohort = 21, Pooled = 23)) +
    scale_size_manual(values = c(Cohort = 1.8, Pooled = 3)) +
    scale_fill_manual(values = c(Cohort = "#3E7CA6", Pooled = "#D98C3F")) +
    scale_x_continuous(n.breaks = 3, guide = guide_axis(check.overlap = TRUE)) +
    facet_wrap(~ Target, ncol = 3, scales = "free_x", labeller = as_labeller(setNames(strips$s, strips$Target))) +
    labs(x = xlab, y = NULL) +
    theme(legend.position = "none", strip.text = element_text(lineheight = 0.9), panel.spacing.x = unit(0.9, "lines"))
}

# the sex volcano has no key: the shared key comes from the age panel
v_sex <- int_volcano(meta_sex, "Estimate, log2 (men minus women)", "Sex x PD interaction") + theme(legend.position = "none")
v_age <- int_volcano(meta_age, "Estimate, log2 per 10 years", "Age x PD interaction")
f_sex <- int_forest("sex", meta_sex, sex_top, "Estimate, log2 (men minus women)")
f_age <- int_forest("age", meta_age, age_targets, "Estimate, log2 per 10 years")

# E, F: unadjusted NPQ, centered within cohort, for the same proteins
int_long <- long_npq(unique(c(sex_top, age_targets))) %>%
  pivot_longer(-c(cohort, phenotype, sex, age), names_to = "Target", values_to = "NPQ") %>%
  group_by(cohort, Target) %>% mutate(NPQ_c = NPQ - mean(NPQ)) %>% ungroup()

# points beyond the 0.5th and 99.5th percentiles are not drawn; boxes and lines use all values
int_pts <- int_long %>% group_by(Target) %>%
  filter(between(NPQ_c, quantile(NPQ_c, 0.005), quantile(NPQ_c, 0.995))) %>% ungroup()

pick <- function(d, targets) d %>% filter(Target %in% targets) %>% mutate(Target = factor(Target, levels = targets))
strip_theme <- theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "white"),
                     strip.text = element_text(face = "bold"), legend.position = "bottom")

b_sex <- ggplot(pick(int_long, sex_top), aes(sex, NPQ_c, fill = phenotype)) +
  geom_boxplot(outliers = FALSE, alpha = 0.5, width = 0.7, linewidth = 0.3,
               position = position_dodge(0.8), key_glyph = "rect") +
  geom_point(data = pick(int_pts, sex_top), aes(color = phenotype), size = 0.3, alpha = 0.15, show.legend = FALSE,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8)) +
  scale_fill_manual(values = pheno_cols, name = NULL) +
  scale_color_manual(values = pheno_cols) +
  facet_grid(cohort ~ Target, scales = "free_y") +
  scale_x_discrete(labels = c(Female = "F", Male = "M")) +
  scale_y_continuous(n.breaks = 3) +
  labs(x = NULL, y = "NPQ, centered within cohort (log2)") +
  strip_theme

s_age <- ggplot(pick(int_long, age_targets), aes(age, NPQ_c, color = phenotype, fill = phenotype)) +
  geom_point(data = pick(int_pts, age_targets), size = 0.4, alpha = 0.2) +
  geom_smooth(method = "lm", formula = y ~ x, linewidth = 0.8, alpha = 0.2) +
  scale_color_manual(values = pheno_cols, name = NULL) +
  scale_fill_manual(values = pheno_cols, name = NULL) +
  facet_grid(cohort ~ Target, scales = "free_y") +
  scale_x_continuous(breaks = c(40, 60, 80)) +
  scale_y_continuous(n.breaks = 3) +
  labs(x = "Age (years)", y = "NPQ, centered within cohort (log2)") +
  strip_theme + theme(legend.position = "none")

efig4 <- wrap_plots(v_sex, v_age, f_sex, f_age, b_sex, s_age, ncol = 2, byrow = TRUE, heights = c(1, 1, 2.1)) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A", theme = theme(legend.position = "bottom")) &
  theme(text = element_text(size = 10, family = font), axis.text = element_text(size = 10),
        strip.text = element_text(size = 10), legend.text = element_text(size = 10),
        plot.tag = element_text(size = 12, face = "bold"),
        legend.direction = "horizontal", legend.key.size = unit(0.4, "cm"))
save_fig(efig4, "eFigure4_sex_age_interactions", 7.5, 10)


# --- eFigure 5: robustness of the meta-analysis -------------------------------

plate_cmp <- inner_join(meta, none, by = "Target", suffix = c("_adj", "_none")) %>%
  mutate(lp_adj = -log10(P_z_adj), lp_none = -log10(P_z_none))
re_fe <- meta %>% mutate(lp_re = -log10(P_z), lp_fe = -log10(P_FE))
stopifnot(nrow(plate_cmp) == nrow(meta))

scatter <- function(d, x, y, xlab, ylab, method = "pearson") {
  r <- cor(d[[x]], d[[y]], method = method)
  ggplot(d, aes(.data[[x]], .data[[y]])) +
    geom_abline(linetype = "dashed", color = "grey50") +
    geom_point(alpha = 0.6, color = "#3E7CA6") +
    annotate("text", x = -Inf, y = Inf, hjust = -0.2, vjust = 1.5, family = font,
             label = sprintf("%s = %.2f", ifelse(method == "pearson", "r", "rho"), r)) +
    labs(x = xlab, y = ylab)
}

efig5 <- scatter(plate_cmp, "logFC_adj", "logFC_none", "log2FC, plate-adjusted", "log2FC, no plate term") +
  scatter(plate_cmp, "lp_adj", "lp_none", "-log10 P, plate-adjusted", "-log10 P, no plate term", "spearman") +
  scatter(re_fe, "logFC", "logFC_FE", "log2FC, random effects", "log2FC, fixed effect") +
  scatter(re_fe, "lp_re", "lp_fe", "-log10 P, random effects", "-log10 P, fixed effect", "spearman") +
  plot_layout(ncol = 2) + plot_annotation(tag_levels = "A")
save_fig(efig5, "eFigure5_robustness", 7.5, 7.5)


# --- eFigure 6: residual Q-Q plots, nine proteins -----------------------------

# residuals of the primary model for each protein and cohort 
resid_df <- bind_rows(lapply(names(cohorts), function(co) {
  m <- dat[[co]]$m
  d <- data.frame(pheno = factor(m$phenotype_clean, levels = c("Control", "PD")),
                  age = m$age, sex = factor(m$sex_clean), plate = factor(m$PlateID))
  f <- if (use_plate[[co]]) y ~ pheno + age + sex + plate else y ~ pheno + age + sex
  bind_rows(lapply(hits, function(tg) {
    d$y <- dat[[co]]$x[tg, ]
    tibble(cohort = cohorts[[co]], Target = tg, residual = residuals(lm(f, data = d)))
  }))
})) %>% mutate(Target = factor(Target, levels = hits))

p_qq <- ggplot(resid_df, aes(sample = residual)) +
  stat_qq(size = 0.3, alpha = 0.4) + stat_qq_line(color = "grey40") +
  facet_grid(Target ~ cohort, scales = "free_y") +
  labs(x = "Theoretical quantiles", y = "Residual quantiles") +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 8))
save_fig(p_qq, "eFigure6_residual_qq", 7.5, 10)