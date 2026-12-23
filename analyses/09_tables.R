# --- 09_tables.R --------------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Manuscript tables that are not written by an earlier script.
#   Table 1   participants by cohort
#   eTable 4  sample control CVs and detectability by protein and cohort
#   eTable 6  residual shape and rank-based refit for the nine reportable proteins
#   eTables 1g and 1h  pooled sex and age interactions with the detectability flag
# eTables 1 and 2 are the outputs of scripts 03, 05, 06a, 06b and 07.
# eTables 3 and 5 are written by script 08.
# Run after scripts 01 to 05 for the five cohorts and after script 06a.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)

source("00_config.R")

ms_dir <- file.path(PROJECT_DIR, "manuscript")
dir.create(ms_dir, showWarnings = FALSE)

# the five cohorts in the meta-analysis, with the labels used in the manuscript
cohorts <- c(p111 = "Cohort 1", p118 = "Cohort 2", p121 = "Cohort 3", p136 = "Cohort 4", p149 = "Cohort 5")

# predominant self-reported ancestry of each cohort (entered by hand, not read from the data)
ancestry <- c(p111 = "EUR, SAS", p118 = "EAS", p121 = "EAS", p136 = "AFR", p149 = "EUR")

# whether plate is in each cohort's model (the plate_adj rule in script 05)
use_plate <- c(p111 = TRUE, p118 = TRUE, p121 = FALSE, p136 = TRUE, p149 = TRUE)

# the nine reportable hits from the meta-analysis (script 06a), most significant first
meta <- read.csv(file.path(PROJECT_DIR, "06a_meta_plate_adj", "meta_results_plate_adj.csv"))
hits <- meta %>% filter(FDR_z < FDR_THRESHOLD, reportable_all) %>% arrange(P_z) %>% pull(Target)
stopifnot(length(hits) == 9)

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


# --- Table 1: participants by cohort ------------------------------------------

mean_sd <- function(v) sprintf("%.1f (%.1f)", mean(v), sd(v))
n_pct   <- function(v) sprintf("%d (%.0f)", sum(v), 100 * mean(v))

table1_row <- function(m, label, anc) {
  pd <- m[m$phenotype_clean == "PD", ]
  ct <- m[m$phenotype_clean == "Control", ]
  tibble(Cohort = label, Ancestry = anc,
         PD_n = nrow(pd), Control_n = nrow(ct), Total_n = nrow(m),
         Age_PD_mean_SD = mean_sd(pd$age), Age_control_mean_SD = mean_sd(ct$age),
         Women_PD_n_pct = n_pct(pd$sex_clean == "Female"),
         Women_control_n_pct = n_pct(ct$sex_clean == "Female"))
}

all_m  <- bind_rows(lapply(dat, function(d) d$m[, c("phenotype_clean", "age", "sex_clean")]))
table1 <- bind_rows(
  lapply(names(cohorts), function(co) table1_row(dat[[co]]$m, cohorts[[co]], ancestry[[co]])),
  table1_row(all_m, "Overall", "SAS, EAS, AFR, EUR"))
print(table1, width = Inf)
write.csv(table1, file.path(ms_dir, "table1_cohorts.csv"), row.names = FALSE)


# --- eTable 4: sample control CVs and detectability ---------------------------

# CVs of the sample control wells from script 02b
sc <- bind_rows(lapply(names(cohorts), function(co) {
  read.csv(file.path(PROJECT_DIR, paste0("results_", co, "_v2_filter_none"), "02b_sc_drift",
                     paste0("sc_drift_", co, ".csv"))) %>%
    transmute(Target, cohort = cohorts[[co]], intra_plate_CV = intra_cv_median, inter_plate_CV = inter_cv)
}))

# percent of samples above LOD for each protein, from the combined table of script 05
det <- read.csv(file.path(PROJECT_DIR, "DA_all_cohorts_combined_plate_adj.csv")) %>%
  filter(cohort %in% names(cohorts)) %>%
  transmute(Target, cohort = cohorts[cohort], detectability_pct = 100 * detectability)
stopifnot(n_distinct(det$cohort) == 5, !anyDuplicated(det[, c("Target", "cohort")]),
          !anyDuplicated(sc[, c("Target", "cohort")]))

etable4 <- full_join(sc, det, by = c("Target", "cohort")) %>%
  arrange(Target, cohort) %>%
  rename(Protein = Target, Cohort = cohort)

# Missing values are expected in two cases: no CV when the sample control wells were
# below LOD, and no detectability for high-abundance targets that have no LOD
# (and for APOE4, which is not tested).
message("eTable 4: ", nrow(etable4), " rows | no intra-plate CV: ", sum(is.na(etable4$intra_plate_CV)),
        " | no inter-plate CV: ", sum(is.na(etable4$inter_plate_CV)),
        " | no detectability: ", sum(is.na(etable4$detectability_pct)))
write.csv(etable4, file.path(ms_dir, "eTable4_cv_detectability.csv"), row.names = FALSE)


# --- eTable 6: residual shape and rank-based refit, nine proteins --------------
# For each protein and cohort: skewness and excess kurtosis of the residuals of the
# primary model, and the PD vs control t statistic from the primary model and from
# the same model fitted to rank-based inverse normal transformed values.

skewness <- function(r) mean((r - mean(r))^3) / sd(r)^3
kurtosis <- function(r) mean((r - mean(r))^4) / sd(r)^4 - 3 # 0 for a normal distribution

etable6 <- bind_rows(lapply(names(cohorts), function(co) {
  m <- dat[[co]]$m
  d <- data.frame(pheno = factor(m$phenotype_clean, levels = c("Control", "PD")),
                  age = m$age, sex = factor(m$sex_clean), plate = factor(m$PlateID))
  f <- if (use_plate[[co]]) y ~ pheno + age + sex + plate else y ~ pheno + age + sex
  bind_rows(lapply(hits, function(tg) {
    d$y <- dat[[co]]$x[tg, ]
    fit <- lm(f, data = d)
    d$y <- qnorm((rank(d$y) - 0.5) / nrow(d)) # rank-based inverse normal
    fit_rank <- lm(f, data = d)
    r <- residuals(fit)
    tibble(Cohort = cohorts[[co]], Protein = tg, n = length(r),
           skewness = skewness(r), excess_kurtosis = kurtosis(r),
           t_linear = coef(summary(fit))["phenoPD", "t value"],
           t_rank   = coef(summary(fit_rank))["phenoPD", "t value"])
  }))
}))
stopifnot(nrow(etable6) == 45, !anyNA(etable6))

# numbers in the Results
etable6 %>% group_by(Cohort) %>% summarise(median_abs_skewness = round(median(abs(skewness)), 2))
message("eTable 6: correlation of t_linear and t_rank ", round(cor(etable6$t_linear, etable6$t_rank), 3),
        " | same sign in ", sum(sign(etable6$t_linear) == sign(etable6$t_rank)), " of 45")
write.csv(etable6, file.path(ms_dir, "eTable6_residuals_rank_sensitivity.csv"), row.names = FALSE)

# --- eTables 1g and 1h: pooled interactions with the detectability flag -------
# The pooled sex and age interactions from script 06b, with reportable_all from
# script 06a (TRUE when the protein met the detectability rule in every cohort).

for (term in c("sex", "age")) {
  pooled <- read.csv(file.path(PROJECT_DIR, "06b_interaction", paste0("meta_interaction_", term, ".csv"))) %>%
    left_join(select(meta, Target, reportable_all), by = "Target") %>%
    arrange(P)
  stopifnot(nrow(pooled) == nrow(meta), !anyNA(pooled$reportable_all))
  write.csv(pooled, file.path(ms_dir, paste0("eTable1", if (term == "sex") "g" else "h", "_interaction_", term, ".csv")),
            row.names = FALSE)
}
