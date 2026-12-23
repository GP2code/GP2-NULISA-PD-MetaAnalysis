# --- 07_replication.R ---------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Replication of the nine reportable meta-analysis hits in PPMI Project 312
# (Neuro220 plasma).
#   eTable 2a  the meta-analysis estimates beside PPMI visit 10 (V10)
#   eTable 2d  the nine proteins at V10 and at baseline for three comparisons:
#              PD vs all controls, PD vs healthy controls only, and controls
#              from PPMI genetic subgroups vs healthy controls
# The results for all 219 proteins (eTables 2b and 2c) come from script 03, run
# with COHORT set to "p_ppmi_v10" and "p_ppmi" in the config.
# Run after scripts 01 to 03 for both PPMI cohorts and after script 06a.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(readxl)

source("00_config.R")

ms_dir  <- file.path(PROJECT_DIR, "manuscript")
rep_dir <- file.path(PROJECT_DIR, "replication")
dir.create(ms_dir,  showWarnings = FALSE)
dir.create(rep_dir, showWarnings = FALSE)


# --- The nine reportable proteins from the meta-analysis ----------------------
meta  <- read.csv(file.path(PROJECT_DIR, "06a_meta_plate_adj", "meta_results_plate_adj.csv"))
meta9 <- meta %>% filter(FDR_z < FDR_THRESHOLD, reportable_all) %>% arrange(P_z)
hits  <- meta9$Target
message("Meta-analysis hits: ", paste(hits, collapse = ", "))
stopifnot(length(hits) == 9)


# --- PPMI enrollment group ----------------------------------------------------
# COHORT in the PPMI curated file: 1 PD, 2 Healthy Control, 3 SWEDD, 4 Prodromal.
# It is called ppmi_group here so it is not confused with the manuscript's
# Cohorts 1 to 5. The baseline row gives each participant's group.
curated    <- read_excel(PPMI_CURATED_FILE, sheet = "20260511")
curated_bl <- curated[curated$EVENT_ID == "BL", ]
stopifnot(!any(duplicated(curated_bl$PATNO)))


# --- Functions ----------------------------------------------------------------
# Fits NPQ ~ group + age + sex + plate for each of the nine proteins.
# first and ref each hold TRUE or FALSE for every sample: first marks the group
# of interest and ref marks the reference group. Samples in neither are left out.
# A positive log2FC means the protein is higher in the first group.
fit9 <- function(x, m, first, ref, label) {
  use <- first | ref
  d   <- data.frame(g = first[use], age = m$age[use], sex = factor(m$sex_clean[use]),
                    plate = factor(m$PlateID[use]))
  bind_rows(lapply(hits, function(tg) {
    d$y <- x[tg, use]
    co  <- coef(summary(lm(y ~ g + age + sex + plate, data = d)))
    est <- co["gTRUE", "Estimate"]
    se  <- co["gTRUE", "Std. Error"]
    tibble(contrast = label, Target = tg, n_group1 = sum(d$g), n_group2 = sum(!d$g),
           log2FC = est, SE = se, ci_lb = est - 1.96 * se, ci_ub = est + 1.96 * se,
           P = co["gTRUE", "Pr(>|t|)"])
  })) %>%
    mutate(FDR_9 = p.adjust(P, "BH"), bonferroni_9 = p.adjust(P, "bonferroni"))
}

run_visit <- function(visit, folder, se_file) {
  se <- readRDS(file.path(PROJECT_DIR, folder, "02_merge_gp2", se_file))
  m  <- as.data.frame(colData(se))
  stopifnot(identical(colnames(se), as.character(m$SampleName)))

  i <- match(as.character(m$DONOR_ID), as.character(curated_bl$PATNO))
  m$ppmi_group <- curated_bl$COHORT[i]
  m$subgroup   <- curated_bl$subgroup[i]

  # same sample rules as script 03: every sample keeps a row and a note
  m$status <- case_when(!m$phenotype_clean %in% c("PD", "Control")  ~ "no PD or control phenotype",
                        m$SampleName %in% IDENTITY_EXCLUDE          ~ "failed APOE4 check",
                        !complete.cases(m[, c("age", "sex_clean")]) ~ "missing age or sex",
                        TRUE                                        ~ "analyzed")

  ok      <- m$status == "analyzed"
  pd      <- ok & m$phenotype_clean == "PD"
  ctrl    <- ok & m$phenotype_clean == "Control"
  healthy <- ctrl & m$ppmi_group %in% 2
  genetic <- ctrl & m$ppmi_group %in% 4

  message(sprintf("%s: %d PD, %d controls (%d healthy, %d genetic-subgroup), %d not analyzed",
                  visit, sum(pd), sum(ctrl), sum(healthy), sum(genetic), sum(!ok)))

  # every control must be in PPMI group 2 or 4 (not PD, not SWEDD, not unmatched)
  stopifnot(sum(healthy) + sum(genetic) == sum(ctrl))

  x   <- assay(se, "npq")[hits, ]
  res <- bind_rows(
    fit9(x, m, pd, ctrl,         "PD vs all controls"),
    fit9(x, m, pd, healthy,      "PD vs healthy controls"),
    fit9(x, m, genetic, healthy, "Genetic-subgroup controls vs healthy controls")) %>%
    mutate(visit = visit, .before = 1)

  # the all-controls rows must equal script 03's results for this visit
  da  <- read.csv(file.path(PROJECT_DIR, folder, "03_differential_abundance_plate_adj",
                            "DA_results_all_Neuro220.csv"))
  chk <- res %>% filter(contrast == "PD vs all controls") %>%
    left_join(da[, c("Target", "logFC", "n")], by = "Target")
  stopifnot(all(chk$n_group1 + chk$n_group2 == chk$n), max(abs(chk$log2FC - chk$logFC)) < 1e-6)

  # who is in each comparison
  m$visit <- visit
  m$in_PD_vs_all_controls     <- pd | ctrl
  m$in_PD_vs_healthy_controls <- pd | healthy
  m$in_control_comparison     <- ctrl
  who <- m %>% select(any_of(c("visit", "DONOR_ID", "SampleName", "PlateID", "phenotype_clean", "diagnosis",
                               "ppmi_group", "subgroup", "status", "in_PD_vs_all_controls",
                               "in_PD_vs_healthy_controls", "in_control_comparison")))
  list(res = res, who = who, da = da)
}


# --- Run for both visits ------------------------------------------------------
# Expected for this data: V10 56 PD, 47 healthy and 155 genetic-subgroup
# controls; baseline 253 PD, 83 and 325.
v10 <- run_visit("V10",      "results_p_ppmi_v10_v2_filter_none", "se_p_ppmi_v10_Neuro220_with_metadata.rds")
bl  <- run_visit("Baseline", "results_p_ppmi_v2_filter_none",     "se_p_ppmi_Neuro220_with_metadata.rds")

who <- bind_rows(v10$who, bl$who)

message("Participants analyzed at both visits: ",
        length(intersect(v10$who$DONOR_ID[v10$who$in_PD_vs_all_controls],
                         bl$who$DONOR_ID[bl$who$in_PD_vs_all_controls])))

# every sample by status, GP2 diagnosis, PPMI group and PPMI subgroup
who_counts <- who %>%
  count(across(any_of(c("visit", "status", "phenotype_clean", "diagnosis", "ppmi_group", "subgroup"))))


# --- eTable 2a ----------------------------------------------------------------
# A protein is counted as replicated when PPMI V10 has the same direction as
# the meta-analysis and p < 0.05 after Bonferroni correction for nine tests.
e2a <- meta9 %>%
  transmute(Target, meta_log2FC = logFC, meta_ci_lb = ci_lb, meta_ci_ub = ci_ub, meta_FDR = FDR_z) %>%
  left_join(v10$da %>% transmute(Target, PPMI_log2FC = logFC, PPMI_ci_lb = logFC - 1.96 * SE,
                                 PPMI_ci_ub = logFC + 1.96 * SE, PPMI_p = P.Value,
                                 PPMI_FDR_219 = adj.P.Val, PPMI_n = n), by = "Target") %>%
  mutate(PPMI_FDR_9        = p.adjust(PPMI_p, "BH"),
         PPMI_bonferroni_9 = p.adjust(PPMI_p, "bonferroni"),
         same_direction    = sign(meta_log2FC) == sign(PPMI_log2FC),
         replicated        = same_direction & PPMI_bonferroni_9 < 0.05) %>%
  select(Target, starts_with("meta"), PPMI_log2FC, PPMI_ci_lb, PPMI_ci_ub, PPMI_p, PPMI_FDR_9,
         PPMI_bonferroni_9, PPMI_FDR_219, same_direction, replicated, PPMI_n)
stopifnot(nrow(e2a) == 9, !any(is.na(e2a$PPMI_log2FC)))

message("Same direction in PPMI V10: ", sum(e2a$same_direction), " of 9 | replicated: ",
        paste(e2a$Target[e2a$replicated], collapse = ", "))


# --- eTable 2d ----------------------------------------------------------------
# nine proteins x three comparisons x two visits
e2d <- bind_rows(v10$res, bl$res)
stopifnot(nrow(e2d) == 54)


# --- Save ---------------------------------------------------------------------
write.csv(e2a, file.path(ms_dir, "eTable2a_ppmi_replication_9_proteins.csv"), row.names = FALSE)
write.csv(e2d, file.path(ms_dir, "eTable2d_ppmi_control_sensitivity_9_proteins.csv"), row.names = FALSE)

# participant-level files stay in the results folder and are not shared
write.csv(who, file.path(rep_dir, "ppmi_replication_participants.csv"), row.names = FALSE)
write.csv(who_counts, file.path(rep_dir, "ppmi_replication_participant_counts.csv"), row.names = FALSE)