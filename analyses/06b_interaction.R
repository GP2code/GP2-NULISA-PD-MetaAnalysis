# --- 06b_interaction.R --------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Tests whether the PD vs control difference depends on sex or on age. For each
# cohort and target, two models are fitted: the main model with a phenotype x
# sex term, and the main model with a phenotype x age term. The interaction
# estimates are then pooled across cohorts as in script 06 (random effects, REML).

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(metafor)

source("00_config.R")

# the output folder keeps its original name, "06b_interaction"
OUT_DIR <- file.path(PROJECT_DIR, "06b_interaction")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Cohorts in the meta-analysis, and whether plate is in each cohort's model.
cohorts   <- c(p111 = "ELPD", p118 = "UMKLM_KUL", p121 = "NTUH", p136 = "TRAPCAF", p149 = "CANDAS-SMPD")
use_plate <- c(p111 = TRUE,   p118 = TRUE,        p121 = FALSE,  p136 = TRUE,      p149 = TRUE)


# --- Interaction models for one cohort ----------------------------------------
fit_cohort <- function(co) {
  se <- readRDS(file.path(PROJECT_DIR, paste0("results_", co, "_v2_filter_", FILTER_MODE),
                          "02_merge_gp2", paste0("se_", co, "_Neuro220_with_metadata.rds")))

  # same samples as script 03: PD and control, without the probable sample swaps
  meta <- as.data.frame(colData(se))
  keep <- meta$phenotype_clean %in% c("PD", "Control") & !meta$SampleName %in% IDENTITY_EXCLUDE
  meta <- meta[keep, ]
  expr <- assay(se, "npq")[setdiff(rownames(se), "APOE4"), keep]   # APOE4 is not modeled

  # every sample needs age and sex, and every target a value in every sample
  stopifnot(!anyNA(meta$age), !anyNA(meta$sex_clean), !anyNA(expr))

  d <- data.frame(phenotype = factor(meta$phenotype_clean, levels = c("Control", "PD")),
                  sex       = factor(meta$sex_clean, levels = c("Female", "Male")),
                  age10     = (meta$age - mean(meta$age)) / 10,
                  plate     = factor(meta$PlateID))
  stopifnot(!anyNA(d$sex))

  plate_term <- if (use_plate[[co]]) "+ plate" else ""
  f_sex <- as.formula(paste("y ~ phenotype * sex + age10", plate_term))
  f_age <- as.formula(paste("y ~ phenotype * age10 + sex", plate_term))

  # estimate and standard error of each interaction term, per target
  bind_rows(lapply(rownames(expr), function(tg) {
    d$y <- expr[tg, ]
    cs <- summary(lm(f_sex, data = d))$coefficients["phenotypePD:sexMale", ]
    ca <- summary(lm(f_age, data = d))$coefficients["phenotypePD:age10", ]
    tibble(Target = tg, sex_est = cs[1], sex_se = cs[2], age_est = ca[1], age_se = ca[2])
  })) %>%
    mutate(cohort = cohorts[[co]], n = nrow(d), .before = 1)
}

per_cohort <- bind_rows(lapply(names(cohorts), fit_cohort))

# every target must have an estimate from every cohort
stopifnot(all(table(per_cohort$Target) == length(cohorts)))

print(per_cohort %>% distinct(cohort, n))
write.csv(per_cohort, file.path(OUT_DIR, "interaction_per_cohort.csv"), row.names = FALSE)


# --- Meta-analysis of each interaction term -----------------------------------
meta_term <- function(est, se) {
  per_cohort %>%
    group_by(Target) %>%
    group_modify(~ {
      fit <- rma(yi = .x[[est]], sei = .x[[se]], method = "REML")
      tibble(estimate = as.numeric(fit$b), ci_lb = fit$ci.lb, ci_ub = fit$ci.ub,
             P = fit$pval, I2 = fit$I2, tau2 = fit$tau2, tau = sqrt(fit$tau2),
             Q = fit$QE, Q_df = fit$k - 1, P_Q = fit$QEp)
    }) %>%
    ungroup() %>%
    mutate(FDR = p.adjust(P, method = "BH")) %>%
    arrange(P)
}

meta_sex <- meta_term("sex_est", "sex_se")
meta_age <- meta_term("age_est", "age_se")

write.csv(meta_sex, file.path(OUT_DIR, "meta_interaction_sex.csv"), row.names = FALSE)
write.csv(meta_age, file.path(OUT_DIR, "meta_interaction_age.csv"), row.names = FALSE)

message("Sex x phenotype | FDR < ", FDR_THRESHOLD, ": ", sum(meta_sex$FDR < FDR_THRESHOLD),
        " | nominal p < 0.05: ", sum(meta_sex$P < 0.05), " of ", nrow(meta_sex))
message("Age x phenotype | FDR < ", FDR_THRESHOLD, ": ", sum(meta_age$FDR < FDR_THRESHOLD),
        " | nominal p < 0.05: ", sum(meta_age$P < 0.05), " of ", nrow(meta_age))