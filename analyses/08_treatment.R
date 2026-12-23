# --- 08_treatment.R -----------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Treatment analyses for the nine reportable meta-analysis hits.
#   De novo vs treated PD in Cohort 2 and Cohort 4 
#   LEDD dose in Cohort 4 and levodopa dose in an additional PD-only cohort 
#   PPMI baseline (de novo vs treated) and within-person change baseline to V10
# Each model is NPQ ~ group + age + sex + plate, as in script 03.
# Writes eTable 3, eTable 5 and the panels of Figure 4.
# Run after scripts 01 to 03 for relevant cohorts and after script 06a.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(readxl)

source("00_config.R")

# the nine reportable hits, in the order used in the tables and figures
hits    <- c("NEFL", "DDC", "ITGAV", "CSF1R", "GLP1R", "MAG", "VGF", "SERPINA3", "NPTX1")

# they must be the nine reportable hits from the meta-analysis (script 06a)
meta <- read.csv(file.path(PROJECT_DIR, "06a_meta_plate_adj", "meta_results_plate_adj.csv"))
stopifnot(setequal(hits, meta$Target[meta$FDR_z < FDR_THRESHOLD & meta$reportable_all]))

groups  <- c("Control", "De novo PD", "Treated PD")
contrast_order <- c("De novo PD vs control", "Treated PD vs control", "Treated vs de novo PD")
out_dir <- file.path(PROJECT_DIR, "treatment")
dir.create(out_dir, showWarnings = FALSE)

# --- Functions ----------------------------------------------------------------

# same sample filters as the main analysis and adds disease duration if available
load_cohort <- function(folder, file) {
  se <- readRDS(file.path(PROJECT_DIR, folder, "02_merge_gp2", file))
  m  <- as.data.frame(colData(se))
  keep <- m$phenotype_clean %in% c("PD", "Control") & !m$SampleName %in% IDENTITY_EXCLUDE &
          complete.cases(m[, c("age", "sex_clean")])
  x <- assay(se, "npq")[setdiff(rownames(se), "APOE4"), keep]
  m <- m[keep, ]
  stopifnot(identical(colnames(x), m$SampleName))
  m$duration <- if ("age_at_diagnosis" %in% names(m)) m$age - as.numeric(m$age_at_diagnosis) else NA_real_
  list(x = x, m = m)
}

# three contrasts for every protein
fit_groups <- function(x, m, plate = TRUE) {
  ok <- !is.na(m$group)
  d  <- data.frame(group = factor(m$group[ok], levels = groups), age = m$age[ok],
                   sex = factor(m$sex_clean[ok]), plate = factor(m$PlateID[ok]))
  x  <- x[, ok]
  one <- function(ref) {
    d$group <- relevel(d$group, ref)
    bind_rows(lapply(rownames(x), function(tg) {
      d$y <- x[tg, ]
      fit <- lm(if (plate) y ~ group + age + sex + plate else y ~ group + age + sex, data = d)
      co  <- coef(summary(fit))
      rows <- grep("^group", rownames(co))
      tibble(Target = tg, term = rownames(co)[rows], logFC = co[rows, 1], SE = co[rows, 2],
             P = co[rows, 4], df = df.residual(fit))
    }))
  }
  bind_rows(
    one("Control") %>%
      mutate(contrast = ifelse(term == "groupDe novo PD", "De novo PD vs control", "Treated PD vs control")),
    one("De novo PD") %>% filter(term == "groupTreated PD") %>%
      mutate(contrast = "Treated vs de novo PD")) %>%
    group_by(contrast) %>%
    mutate(FDR = p.adjust(P, "BH"),
           lo = logFC - qt(0.975, df) * SE, hi = logFC + qt(0.975, df) * SE) %>%
    ungroup() %>% select(-term)
}

group_summary <- function(m) {
  m %>% filter(!is.na(group)) %>% group_by(group) %>%
    summarise(n = n(), mean_age = round(mean(age), 1),
              with_duration = sum(!is.na(duration)),
              median_duration = median(duration, na.rm = TRUE),
              negative_duration = sum(duration < 0, na.rm = TRUE))
}

# how many of the proteins differ in each contrast and in which direction
contrast_check <- function(res) {
  res %>% group_by(cohort, contrast) %>%
    summarise(n_fdr = sum(FDR < 0.05), n_fdr_down = sum(FDR < 0.05 & logFC < 0),
              median_logFC = round(median(logFC), 2), .groups = "drop")
}

# treated vs de novo within PD with and without disease duration (same participants in both)
within_pd <- function(x, m) {
  pd <- which(m$group %in% c("De novo PD", "Treated PD") & !is.na(m$duration))
  if (length(pd) == 0) { message("No disease duration available"); return(NULL) }
  d <- data.frame(treated = m$group[pd] == "Treated PD", age = m$age[pd], sex = factor(m$sex_clean[pd]),
                  plate = factor(m$PlateID[pd]), duration = m$duration[pd])
  message("PD with duration: ", nrow(d), " | treated: ", sum(d$treated), " | de novo: ", sum(!d$treated))
  bind_rows(lapply(hits, function(tg) {
    d$y <- x[tg, pd]
    a <- coef(summary(lm(y ~ treated + age + sex + plate, data = d)))
    b <- coef(summary(lm(y ~ treated + age + sex + plate + duration, data = d)))
    tibble(Target = tg, logFC = a["treatedTRUE", 1], P = a["treatedTRUE", 4],
           logFC_dur = b["treatedTRUE", 1], SE_dur = b["treatedTRUE", 2], P_dur = b["treatedTRUE", 4])
  })) %>%
    mutate(FDR = p.adjust(P, "BH"), FDR_dur = p.adjust(P_dur, "BH")) %>%
    relocate(FDR, .after = P)
}


# --- Cohort 2 (P118) ----------------------------------------------------------

c2 <- load_cohort("results_p118_v2_filter_none", "se_p118_Neuro220_with_metadata.rds")
x2 <- c2$x; m2 <- c2$m
message("Cohort 2: ", nrow(x2), " proteins, ", ncol(x2), " samples")

denovo_ids <- trimws(read_excel(file.path(BUCKET_DIR, "P118 GP2", "clinical_metadata", "denovo_pd_list.xlsx"))$GP2ID)
m2$group <- case_when(m2$phenotype_clean == "Control" ~ "Control",
                      m2$DONOR_ID %in% denovo_ids     ~ "De novo PD",
                      TRUE                            ~ "Treated PD")
table(m2$group, useNA = "ifany")
table(m2$PlateID, m2$group)                          # de novo sit on two plates with few controls
group_summary(m2)

res2 <- fit_groups(x2, m2) %>% mutate(cohort = "Cohort 2")

# --- Cohort 4 (TRAPCAF, P136) -------------------------------------------------

c4 <- load_cohort("results_p136_v2_filter_none", "se_p136_Neuro220_with_metadata.rds")
x4 <- c4$x; m4 <- c4$m
message("Cohort 4: ", nrow(x4), " proteins, ", ncol(x4), " samples")

ledd <- read.csv(file.path(BUCKET_DIR, "P136 GP2", "clinical_metadata",
                           "proteomics_results_inventory_p136_p143_p145_ids_LEDD and LEDD comments VERIFIED.csv"),
                 check.names = FALSE, na.strings = c("", "NA"))

ledd <- ledd[, names(ledd) != ""]
stopifnot(all(c("study", "GP2ID", "Phenotype", "LEDD") %in% names(ledd)))
ledd <- ledd %>% filter(study == "TRAPCAF")
ledd$LEDD <- as.numeric(ledd$LEDD)
stopifnot(!any(duplicated(ledd$GP2ID)))
table(ledd$Phenotype, LEDD_missing = is.na(ledd$LEDD))

# link on GP2ID (sample suffix _s1 removed): try DONOR_ID, then GP2ID, then SampleName
strip <- function(v) sub("_s[0-9]+$", "", as.character(v))
idx <- match(strip(m4$DONOR_ID), ledd$GP2ID)
if ("GP2ID" %in% names(m4)) idx <- coalesce(idx, match(strip(m4$GP2ID), ledd$GP2ID))
idx <- coalesce(idx, match(strip(m4$SampleName), ledd$GP2ID))
message("Cohort 4 samples matched to the LEDD file: ", sum(!is.na(idx)), " of ", nrow(m4))

m4$file_pheno <- ledd$Phenotype[idx]
m4$LEDD       <- ledd$LEDD[idx]

# our phenotype against the phenotype in the LEDD file
table(ours = m4$phenotype_clean, file = m4$file_pheno, useNA = "ifany")

m4$group <- case_when(m4$phenotype_clean == "Control"   ~ "Control",
                      !is.na(m4$LEDD) & m4$LEDD == 0    ~ "De novo PD",
                      !is.na(m4$LEDD) & m4$LEDD > 0     ~ "Treated PD")
table(m4$group, useNA = "ifany")                     # NA = PD with no LEDD; these are left out of the models
table(m4$PlateID, m4$group, useNA = "ifany")
group_summary(m4)

res4 <- fit_groups(x4, m4) %>% mutate(cohort = "Cohort 4")

# --- The two cohorts side by side ---------------------------------------------

both <- bind_rows(res2, res4)

# number of proteins at FDR < 0.05 in each comparison, by cohort
contrast_check(both)

# the nine proteins in Cohort 4, FDR across the nine within each contrast
c4_hits <- res4 %>% filter(Target %in% hits) %>%
  group_by(contrast) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup() %>%
  select(contrast, Target, logFC, lo, hi, P, FDR_9) %>%
  mutate(Target = factor(Target, levels = hits)) %>% arrange(contrast, Target)

# Fixed-effect (inverse-variance) pooling of the two cohorts. With two cohorts a
# random-effects variance cannot be estimated. P_het tests whether they disagree.
pool_fe <- function(d) {
  d %>% group_by(contrast, Target) %>%
    summarise(k = n(),
              logFC_pooled = sum(logFC / SE^2) / sum(1 / SE^2),
              SE_pooled    = sqrt(1 / sum(1 / SE^2)),
              Q            = sum((logFC - logFC_pooled)^2 / SE^2), .groups = "drop") %>%
    mutate(lo = logFC_pooled - 1.96 * SE_pooled, hi = logFC_pooled + 1.96 * SE_pooled,
           P = 2 * pnorm(-abs(logFC_pooled / SE_pooled)),
           P_het = pchisq(Q, k - 1, lower.tail = FALSE))
}

pooled <- pool_fe(both) %>%
  group_by(contrast) %>% mutate(FDR_219 = p.adjust(P, "BH")) %>% ungroup()
stopifnot(all(pooled$k == 2))

# proteins where the two cohorts disagree (about 11 of 219 expected by chance)
pooled %>% group_by(contrast) %>% summarise(n_het = sum(P_het < 0.05))

pooled_hits <- pooled %>% filter(Target %in% hits) %>%
  group_by(contrast) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup()

# the nine proteins: each cohort beside the pooled estimate
hits_tab <- both %>% filter(Target %in% hits) %>%
  select(contrast, Target, cohort, logFC) %>%
  pivot_wider(names_from = cohort, values_from = logFC) %>%
  left_join(pooled_hits %>% select(contrast, Target, logFC_pooled, lo, hi, P, FDR_9, P_het),
            by = c("contrast", "Target")) %>%
  mutate(Target = factor(Target, levels = hits)) %>% arrange(contrast, Target)

# --- Disease duration (within PD) ---------------------------------------------

dur2 <- within_pd(x2, m2)
dur4 <- within_pd(x4, m4)

# --- LEDD dose, treated PD in Cohort 4 ----------------------------------------

tr <- which(m4$group == "Treated PD")
dt <- data.frame(ledd100 = m4$LEDD[tr] / 100, age = m4$age[tr], sex = factor(m4$sex_clean[tr]),
                 plate = factor(m4$PlateID[tr]))
table(dt$plate); summary(m4$LEDD[tr])
dose4 <- bind_rows(lapply(hits, function(tg) {
  dt$y <- x4[tg, tr]
  co <- coef(summary(lm(y ~ ledd100 + age + sex + plate, data = dt)))
  tibble(Target = tg, per_100mg = co["ledd100", 1], SE = co["ledd100", 2], P = co["ledd100", 4])
}))

# --- Save ---------------------------------------------------------------------

write.csv(both,     file.path(out_dir, "treatment_contrasts_cohort2_cohort4_all_proteins.csv"), row.names = FALSE)
write.csv(pooled,   file.path(out_dir, "treatment_contrasts_pooled_all_proteins.csv"), row.names = FALSE)
write.csv(hits_tab, file.path(out_dir, "treatment_contrasts_9_hits.csv"), row.names = FALSE)
write.csv(c4_hits,  file.path(out_dir, "treatment_contrasts_cohort4_9_hits.csv"), row.names = FALSE)
write.csv(dose4,    file.path(out_dir, "treatment_ledd_dose_cohort4_9_hits.csv"), row.names = FALSE)
if (!is.null(dur2)) write.csv(dur2, file.path(out_dir, "treatment_duration_adjusted_cohort2.csv"), row.names = FALSE)
if (!is.null(dur4)) write.csv(dur4, file.path(out_dir, "treatment_duration_adjusted_cohort4.csv"), row.names = FALSE)


# --- Without plate adjustment -------------------------------------------------

both_np <- bind_rows(fit_groups(x2, m2, plate = FALSE) %>% mutate(cohort = "Cohort 2"),
                     fit_groups(x4, m4, plate = FALSE) %>% mutate(cohort = "Cohort 4"))
pooled_np <- pool_fe(both_np)

contrast_check(both_np)

plate_cmp <- bind_rows(
  both    %>% filter(Target %in% hits) %>% transmute(contrast, Target, source = cohort, model = "plate", logFC),
  both_np %>% filter(Target %in% hits) %>% transmute(contrast, Target, source = cohort, model = "no_plate", logFC),
  pooled    %>% filter(Target %in% hits) %>% transmute(contrast, Target, source = "Pooled", model = "plate", logFC = logFC_pooled),
  pooled_np %>% filter(Target %in% hits) %>% transmute(contrast, Target, source = "Pooled", model = "no_plate", logFC = logFC_pooled)) %>%
  pivot_wider(names_from = c(source, model), values_from = logFC) %>%
  mutate(Target = factor(Target, levels = hits)) %>% arrange(contrast, Target)

write.csv(both_np,   file.path(out_dir, "treatment_contrasts_cohort2_cohort4_all_proteins_noplate.csv"), row.names = FALSE)
write.csv(pooled_np, file.path(out_dir, "treatment_contrasts_pooled_all_proteins_noplate.csv"), row.names = FALSE)
write.csv(plate_cmp, file.path(out_dir, "treatment_9_hits_plate_vs_noplate.csv"), row.names = FALSE)

# --- Group summary function (used for eTable 3) -------------------------------

med_iqr <- function(v) {
  if (all(is.na(v))) return("")
  sprintf("%.0f (%.0f to %.0f)", median(v, na.rm = TRUE), quantile(v, 0.25, na.rm = TRUE), quantile(v, 0.75, na.rm = TRUE))
}

cohort_table <- function(m, label) {
  m <- m[!is.na(m$group), ]
  main <- m %>% group_by(group) %>%
    summarise(n = n(), age_mean_sd = sprintf("%.1f (%.1f)", mean(age), sd(age)),
              plates = n_distinct(PlateID),
              n_with_duration = sum(!is.na(duration)), duration_yrs_median_iqr = med_iqr(duration),
              LEDD_median_iqr = med_iqr(LEDD))
  sex <- m %>% count(group, sex_clean) %>%
    pivot_wider(names_from = sex_clean, values_from = n, values_fill = 0, names_prefix = "n_")
  left_join(main, sex, by = "group") %>% mutate(cohort = label, .before = 1)
}

m2$LEDD <- NA_real_                                  # Cohort 2 sent a de novo list, no doses


# --- PPMI ---------------------------------------------------------------------

cur  <- read_excel(PPMI_CURATED_FILE, sheet = "20260511")
curb <- cur[cur$EVENT_ID == "BL", ]
curv <- cur[cur$EVENT_ID == "V10", ]

pb <- load_cohort("results_p_ppmi_v2_filter_none",     "se_p_ppmi_Neuro220_with_metadata.rds")
pv <- load_cohort("results_p_ppmi_v10_v2_filter_none", "se_p_ppmi_v10_Neuro220_with_metadata.rds")
xb <- pb$x; mb <- pb$m; xv <- pv$x; mv <- pv$m
stopifnot(all(hits %in% rownames(xb)), all(hits %in% rownames(xv)))
xb <- xb[intersect(rownames(xb), rownames(x2)), ]    # same proteins as the discovery cohorts
message("PPMI baseline: ", nrow(xb), " proteins, ", ncol(xb), " samples | V10: ", ncol(xv), " samples")

i <- match(as.character(mb$DONOR_ID), as.character(curb$PATNO))
mb$COHORT   <- curb$COHORT[i]
mb$trt      <- curb$PDTRTMNT[i]
mb$ledd       <- as.numeric(curb$LEDD[i])
mb$discordant <- !(mb$trt %in% 1) & mb$ledd > 0     # not recorded as treated but has a dose: status unclear, left out
mb$treated_bl <- ifelse(mb$discordant, NA, mb$trt == 1)
table(discordant = mb$discordant, phenotype = mb$phenotype_clean, useNA = "ifany")
table(PDTRTMNT = mb$trt, LEDD_above_0 = mb$ledd > 0, useNA = "ifany")
mb$duration <- as.numeric(curb$duration_yrs[i])
table(V10_controls_by_COHORT = curb$COHORT[match(as.character(mv$DONOR_ID[mv$phenotype_clean == "Control"]),
                                                 as.character(curb$PATNO))], useNA = "ifany")

pd_group <- case_when(mb$phenotype_clean == "PD" & mb$COHORT == 1 & !mb$treated_bl ~ "De novo PD",
                      mb$phenotype_clean == "PD" & mb$COHORT == 1 &  mb$treated_bl ~ "Treated PD")

# PD without a group are left out: treatment status unclear or missing, or not in PPMI group 1
message("PPMI baseline PD: ", sum(mb$phenotype_clean == "PD"), " | de novo: ", sum(pd_group %in% "De novo PD"),
        " | treated: ", sum(pd_group %in% "Treated PD"),
        " | left out: ", sum(mb$phenotype_clean == "PD" & is.na(pd_group)))

# A. baseline, healthy controls only
mb$group <- ifelse(mb$phenotype_clean == "Control" & mb$COHORT == 2, "Control", pd_group)
table(mb$group, useNA = "ifany")
table(mb$PlateID, mb$group, useNA = "ifany")
group_summary(mb)
res_ppmi_hc <- fit_groups(xb, mb) %>% mutate(cohort = "PPMI baseline, healthy controls")
contrast_check(res_ppmi_hc)
dur_ppmi <- within_pd(xb, mb)

# B. baseline, all participants labeled Control (healthy + carriers without PD)
mb$group <- ifelse(mb$phenotype_clean == "Control" & !mb$discordant, "Control", pd_group)
table(mb$group, useNA = "ifany")
res_ppmi_all <- fit_groups(xb, mb) %>% mutate(cohort = "PPMI baseline, all controls")

ppmi_hits <- bind_rows(res_ppmi_hc, res_ppmi_all) %>% filter(Target %in% hits) %>%
  group_by(cohort, contrast) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup() %>%
  select(cohort, contrast, Target, logFC, lo, hi, P, FDR_9) %>%
  mutate(Target = factor(Target, levels = hits)) %>% arrange(cohort, contrast, Target)

# C. within-person change, baseline to V10
ids <- intersect(mb$DONOR_ID, mv$DONOR_ID)
ib <- match(ids, mb$DONOR_ID); iv <- match(ids, mv$DONOR_ID)
trt_b <- as.integer(mb$treated_bl[ib])
trt_v <- curv$PDTRTMNT[match(as.character(ids), as.character(curv$PATNO))]
pair <- data.frame(pheno = mb$phenotype_clean[ib], age = mb$age[ib], sex = factor(mb$sex_clean[ib]),
                   same_plate = mb$PlateID[ib] == mv$PlateID[iv])
pair$change_group <- case_when(pair$pheno == "Control" & mv$phenotype_clean[iv] == "Control" & !mb$discordant[ib] ~ "Control",
                               pair$pheno == "PD" & trt_b == 0 & trt_v == 1 ~ "Started treatment",
                               pair$pheno == "PD" & trt_b == 1 & trt_v == 1 ~ "Treated at both visits")
pair$change_group <- factor(pair$change_group, levels = c("Control", "Started treatment", "Treated at both visits"))
table(pair$change_group, useNA = "ifany")
table(pair$change_group, pair$same_plate, useNA = "ifany")

delta <- xv[hits, iv] - xb[hits, ib]                 # V10 minus baseline, one column per participant

# DDC change by group (raw)
data.frame(group = pair$change_group, d = delta["DDC", ]) %>% filter(!is.na(group)) %>%
  group_by(group) %>% summarise(n = n(), mean_change = mean(d), sd = sd(d), median_change = median(d))

# change in each PD group compared with the change in controls adjusted for age and sex
paired_tab <- bind_rows(lapply(hits, function(tg) {
  pair$y <- delta[tg, ]
  fit  <- lm(y ~ change_group + age + sex, data = pair)
  co   <- coef(summary(fit))
  rows <- grep("^change_group", rownames(co))
  tibble(Target = tg, group = sub("change_group", "", rownames(co)[rows]),
         change_vs_controls = co[rows, 1], SE = co[rows, 2],
         lo = co[rows, 1] - qt(0.975, df.residual(fit)) * co[rows, 2],
         hi = co[rows, 1] + qt(0.975, df.residual(fit)) * co[rows, 2], P = co[rows, 4])
})) %>% group_by(group) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup()

# checks on the paired result
started <- which(pair$change_group == "Started treatment")
ctrl    <- which(pair$change_group == "Control")

# rank-based test and direction of change for DDC
wilcox.test(delta["DDC", started], delta["DDC", ctrl])
table(DDC_went_up = delta["DDC", ] > 0, pair$change_group)

# DDC again, leaving out the pair whose 2 samples were on different plates
pair$y <- delta["DDC", ]
round(coef(summary(lm(y ~ change_group + age + sex, data = pair[pair$same_plate, ])))[2:3, ], 3)

# sample-wide shift: each person's median change across all proteins, by group
common <- intersect(rownames(xb), rownames(xv))
pair$median_change <- apply(xv[common, iv] - xb[common, ib], 2, median)
pair$detect_change <- mv$pct_above_lod[iv] - mb$pct_above_lod[ib]
pair %>% filter(!is.na(change_group)) %>% group_by(change_group) %>%
  summarise(n = n(), median_change_all_proteins = round(mean(median_change), 3),
            sd = round(sd(median_change), 3), detectability_change = round(mean(detect_change), 3))

write.csv(bind_rows(res_ppmi_hc, res_ppmi_all), file.path(out_dir, "treatment_contrasts_ppmi_baseline_all_proteins.csv"), row.names = FALSE)
write.csv(ppmi_hits,  file.path(out_dir, "treatment_contrasts_ppmi_baseline_9_hits.csv"), row.names = FALSE)
write.csv(paired_tab, file.path(out_dir, "treatment_ppmi_paired_change_9_hits.csv"), row.names = FALSE)
if (!is.null(dur_ppmi)) write.csv(dur_ppmi, file.path(out_dir, "treatment_duration_adjusted_ppmi_baseline.csv"), row.names = FALSE)


# --- Additional PD-only cohort (P146): DDC against levodopa dose --------------

lp <- load_cohort("results_p144_p146_v2_filter_none", "se_p144_p146_Neuro220_with_metadata.rds")
xl <- lp$x; ml <- lp$m
table(ml$phenotype_clean, useNA = "ifany")

pdg <- read.delim(file.path(BUCKET_DIR, "P144 GP2", "clinical_metadata", "Cohort_Data",
                            "p144-p146-MocaMedication", "manualReview_PDGNRTN_nulisa_moca.tsv"),
                  check.names = FALSE)
key <- strip(pdg$GP2ID)

# the sample metadata column that matches the most IDs in the medication file is used for the link
text_cols <- names(ml)[sapply(ml, function(v) is.character(v) | is.factor(v))]
n_match   <- sapply(text_cols, function(cn) sum(strip(ml[[cn]]) %in% key))
best <- names(which.max(n_match))
j <- match(strip(ml[[best]]), key)
message("P146 linked on ", best, " | PD matched: ", sum(!is.na(j) & ml$phenotype_clean == "PD"), " of ", sum(ml$phenotype_clean == "PD"))

ml$levodopa <- pdg$span_part2_currently_on_levodopa[j]
ml$agonist  <- pdg$span_part2_currently_on_dopamine_agonist[j]
ml$ldopa_mg <- suppressWarnings(as.numeric(pdg$mg_day_levodope[j]))

on <- which(ml$phenotype_clean == "PD" & ml$levodopa == 1 & !is.na(ml$ldopa_mg))
message("P146 PD on levodopa: ", sum(ml$phenotype_clean == "PD" & ml$levodopa %in% 1),
        " | with a numeric dose (analyzed): ", length(on))
summary(ml$ldopa_mg[on]); table(ml$PlateID[on])

dl <- data.frame(dose100 = ml$ldopa_mg[on] / 100, agonist = ml$agonist[on] == 1, age = ml$age[on],
                 sex = factor(ml$sex_clean[on]), plate = factor(ml$PlateID[on]))
dose_pdg <- bind_rows(lapply(hits, function(tg) {
  dl$y <- xl[tg, on]
  co <- coef(summary(lm(y ~ dose100 + agonist + age + sex + plate, data = dl)))
  tibble(Target = tg, per_100mg = co["dose100", 1], SE = co["dose100", 2], P = co["dose100", 4])
}))
write.csv(dose_pdg, file.path(out_dir, "treatment_levodopa_dose_pdgnrtn_9_hits.csv"), row.names = FALSE)


# --- eTable 3: characteristics of the groups in each analysis -----------------

# PPMI baseline with healthy controls only, as in analysis A
mb$group_hc <- ifelse(mb$phenotype_clean == "Control" & mb$COHORT == 2, "Control", pd_group)
ppmi_bl <- data.frame(group = mb$group_hc, age = mb$age, sex_clean = mb$sex_clean, PlateID = mb$PlateID,
                      duration = mb$duration, LEDD = mb$ledd)

# PPMI longitudinal groups, described by their values at baseline
ppmi_long <- data.frame(group = as.character(pair$change_group), age = mb$age[ib], sex_clean = mb$sex_clean[ib],
                        PlateID = mb$PlateID[ib], duration = mb$duration[ib], LEDD = mb$ledd[ib])

# additional PD-only cohort: the dose column holds levodopa mg/day, not LEDD
pd_only <- data.frame(group = "PD on levodopa", age = ml$age[on], sex_clean = ml$sex_clean[on],
                      PlateID = ml$PlateID[on], duration = ml$duration[on], LEDD = ml$ldopa_mg[on])

etable3 <- bind_rows(cohort_table(m2, "Cohort 2"), cohort_table(m4, "Cohort 4"),
                     cohort_table(ppmi_bl, "PPMI baseline"),
                     cohort_table(ppmi_long, "PPMI longitudinal (values at baseline)"),
                     cohort_table(pd_only, "Additional PD cohort (dose column is levodopa mg/day)")) %>%
  mutate(pct_female = round(100 * n_Female / n))
stopifnot(!anyNA(etable3$n_Female), !anyNA(etable3$n_Male), etable3$n == etable3$n_Female + etable3$n_Male)
write.csv(etable3, file.path(out_dir, "eTable3_treatment_group_characteristics.csv"), row.names = FALSE)


# --- eTable 5: treatment results for the nine proteins ------------------------
# FDR_9 is BH across the nine proteins within each comparison and dataset

c2_hits <- res2 %>% filter(Target %in% hits) %>%
  group_by(contrast) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup() %>%
  mutate(Target = factor(Target, levels = hits)) %>% arrange(contrast, Target)

etable5 <- bind_rows(
  c4_hits %>% transmute(dataset = "Cohort 4", comparison = contrast, Target = as.character(Target),
                        estimate = logFC, lo, hi, P, FDR_9),
  c2_hits %>% transmute(dataset = "Cohort 2", comparison = contrast, Target = as.character(Target),
                        estimate = logFC, lo, hi, P, FDR_9),
  ppmi_hits %>% filter(cohort == "PPMI baseline, healthy controls") %>%
    transmute(dataset = "PPMI baseline", comparison = contrast, Target = as.character(Target),
              estimate = logFC, lo, hi, P, FDR_9),
  paired_tab %>% arrange(group, match(Target, hits)) %>%
    transmute(dataset = "PPMI longitudinal", comparison = paste0(group, " vs controls, change from baseline to V10"), Target,
              estimate = change_vs_controls, lo, hi, P, FDR_9)) %>%
  mutate(note = ifelse(dataset == "Cohort 2" & grepl("de novo", comparison, ignore.case = TRUE),
                       "De novo samples concentrated on 2 plates; interpret with caution", ""))
# Cohort 2 is listed last because its de novo comparisons carry the plate caution
etable5 <- etable5 %>% arrange(match(dataset, c("Cohort 4", "PPMI baseline", "PPMI longitudinal", "Cohort 2")))
stopifnot(nrow(etable5) == 99, !anyNA(etable5$estimate))
write.csv(etable5, file.path(out_dir, "eTable5_treatment_results_9_proteins.csv"), row.names = FALSE)


# --- Manuscript figures (treatment) -------------------------------------------

col_group <- c("Control" = "#C4C9CC", "De novo PD" = "#2E9E6E", "Treated PD" = "#255F80")   # fills
col_point <- c("Control" = "#8E959A", "De novo PD" = "#2E9E6E", "Treated PD" = "#255F80")   # points
ink <- "#22272B"

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))

# P value for figure labels: no leading zero, 2 decimals (1 significant figure below .01)
fmt_p <- function(p) sub("^0", "", sapply(p, function(v) {
  if (is.na(v)) NA else if (v < 0.01) format(signif(v, 1), scientific = FALSE) else sprintf("%.2f", v)
}))

theme_ms <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.background = element_rect(fill = "white", color = NA),
        strip.text = element_text(face = "bold", color = ink),
        axis.text = element_text(color = ink), legend.position = "bottom")

save_fig <- function(p, name, w, h) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
}

# Panel A: DDC by group in each dataset (raw NPQ; stars from the adjusted models, FDR across the nine)

ddc_all <- bind_rows(
  data.frame(dataset = "Cohort 2",      group = m2$group,    DDC = x2["DDC", ]),
  data.frame(dataset = "Cohort 4",      group = m4$group,    DDC = x4["DDC", ]),
  data.frame(dataset = "PPMI baseline", group = mb$group_hc, DDC = xb["DDC", ])) %>%
  filter(!is.na(group)) %>% mutate(group = factor(group, levels = groups))

rng <- ddc_all %>% group_by(dataset) %>%
  summarise(top = max(DDC), bottom = min(DDC), step = 0.09 * (max(DDC) - min(DDC)))

ddc_fdr <- bind_rows(res2 %>% mutate(dataset = "Cohort 2"), res4 %>% mutate(dataset = "Cohort 4"),
                     res_ppmi_hc %>% mutate(dataset = "PPMI baseline")) %>%
  filter(Target %in% hits) %>%
  group_by(dataset, contrast) %>% mutate(FDR_9 = p.adjust(P, "BH")) %>% ungroup() %>%
  filter(Target == "DDC")

# brackets: control-de novo and de novo-treated on the first level, control-treated above them
br <- ddc_fdr %>% left_join(rng, by = "dataset") %>%
  mutate(k = match(contrast, contrast_order),
         x1 = c(1, 1, 2)[k] + 0.06, x2 = c(2, 3, 3)[k] - 0.06,
         y = top + step * c(1, 2.2, 1)[k], label = stars(FDR_9))
n_lab <- ddc_all %>% count(dataset, group) %>% left_join(rng, by = "dataset") %>%
  mutate(y = bottom - step, label = paste0("n = ", n))

p_a <- ggplot(ddc_all, aes(group, DDC)) +
  geom_jitter(aes(color = group), width = 0.18, height = 0, size = 0.45, alpha = 0.5) +
  geom_boxplot(aes(fill = group), outliers = FALSE, width = 0.55, linewidth = 0.35, alpha = 0.6, color = ink) +
  geom_segment(data = br, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.3, color = ink, inherit.aes = FALSE) +
  geom_text(data = br, aes(x = (x1 + x2) / 2, y = y + 0.15 * step, label = label),
            size = 2.6, color = ink, vjust = 0, inherit.aes = FALSE) +
  geom_text(data = n_lab, aes(group, y, label = label), size = 2.3, color = "grey30") +
  facet_wrap(~ dataset, scales = "free_y") +
  scale_fill_manual(values = col_group, guide = "none") +
  scale_color_manual(values = col_point, guide = "none") +
  scale_x_discrete(labels = c("Control", "De novo\nPD", "Treated\nPD")) +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.08))) +
  labs(x = NULL, y = "Plasma DDC (NPQ)") +
  theme_ms
save_fig(p_a, "figS_treatment_A_ddc_by_group", 7, 3.3)

# Panel B: the nine proteins, three comparisons, each dataset shown separately (no pooled estimate)

forest_all <- bind_rows(
  both %>% filter(Target %in% hits) %>% transmute(source = cohort, contrast, Target, logFC, lo, hi),
  res_ppmi_hc %>% filter(Target %in% hits) %>% transmute(source = "PPMI baseline", contrast, Target, logFC, lo, hi)) %>%
  mutate(Target = factor(Target, levels = rev(hits)),
         contrast = factor(contrast, levels = contrast_order))

# B for the figure: Cohort 4 and PPMI baseline
forest_simple <- forest_all %>% filter(source %in% c("Cohort 4", "PPMI baseline")) %>%
  mutate(source = factor(source, levels = c("PPMI baseline", "Cohort 4")))

p_b2 <- ggplot(forest_simple, aes(Target, logFC, color = source, shape = source)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.55), linewidth = 0.45) +
  geom_point(position = position_dodge(width = 0.55), size = 1.8) +
  coord_flip() +
  facet_wrap(~ contrast) +
  scale_color_manual(values = c("Cohort 4" = "#255F80", "PPMI baseline" = "#2E9E6E"),
                      breaks = c("Cohort 4", "PPMI baseline"), name = NULL) +
  scale_shape_manual(values = c("Cohort 4" = 16, "PPMI baseline" = 15),
                     breaks = c("Cohort 4", "PPMI baseline"), name = NULL) +
  labs(x = NULL, y = "Difference in NPQ (log2 scale), 95% CI") +
  theme_ms + theme(panel.grid.major.y = element_line(linewidth = 0.2, color = "grey92"),
                   panel.grid.major.x = element_line(linewidth = 0.2))
save_fig(p_b2, "figS_treatment_B_forest_simple", 7, 3.8)

# B, backup version: Cohort 2 shown beside Cohort 4 and PPMI
src_levels <- c("Cohort 2", "Cohort 4", "PPMI baseline")
forest_three <- forest_all %>% mutate(source = factor(source, levels = rev(src_levels)))

p_b <- ggplot(forest_three, aes(Target, logFC, color = source, shape = source)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.7), linewidth = 0.35) +
  geom_point(position = position_dodge(width = 0.7), size = 1.4, fill = "white", stroke = 0.5) +
  coord_flip() +
  facet_wrap(~ contrast) +
  scale_color_manual(values = c("Cohort 2" = "#8E959A", "Cohort 4" = "#255F80", "PPMI baseline" = "#2E9E6E"),
                      breaks = src_levels, name = NULL) +
  scale_shape_manual(values = c("Cohort 2" = 21, "Cohort 4" = 16, "PPMI baseline" = 15),
                     breaks = src_levels, name = NULL) +
  labs(x = NULL, y = "Difference in NPQ (log2 scale), 95% CI") +
  theme_ms + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(linewidth = 0.2))
save_fig(p_b, "figS_treatment_B_forest", 7, 5)

# Panel C: PPMI, change in DDC from baseline to V10, one dot per participant

n_grp     <- table(pair$change_group)
facet_lab <- setNames(paste0(names(n_grp), "\n(n = ", as.integer(n_grp), ")"), names(n_grp))

mean_change <- tapply(delta["DDC", ], pair$change_group, mean)
ddc_pair    <- paired_tab %>% filter(Target == "DDC")
ann <- tibble(grp = names(n_grp)) %>%
  left_join(ddc_pair %>% select(grp = group, est = change_vs_controls, P), by = "grp") %>%
  mutate(label = ifelse(grp == "Control",
                        sprintf("Mean change %+.2f", mean_change[grp]),
                        sprintf("Mean change %+.2f\nvs controls %+.2f, %s", mean_change[grp], est,
                                paste0("P = ", fmt_p(P)))),
         facet = factor(facet_lab[grp], levels = facet_lab))

chg <- data.frame(grp = pair$change_group, change = delta["DDC", ]) %>% filter(!is.na(grp))
chg_lab <- ann %>% filter(grp != "Control") %>%
  mutate(grp = factor(grp, levels = levels(pair$change_group)),
         label = sub(", P", "\nP", sub("^Mean change [^\n]*\n", "", label)),
         y = max(chg$change) + 0.14 * diff(range(chg$change)))

p_c2 <- ggplot(chg, aes(grp, change)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_jitter(aes(color = grp == "Control"), width = 0.15, height = 0, size = 0.7, alpha = 0.6) +
  geom_boxplot(aes(fill = grp == "Control"), outliers = FALSE, width = 0.5, linewidth = 0.35, alpha = 0.5, color = ink) +
  geom_text(data = chg_lab, aes(grp, y, label = label), size = 2.4, color = ink, lineheight = 0.95) +
  scale_color_manual(values = c("TRUE" = "#8E959A", "FALSE" = "#255F80"), guide = "none") +
  scale_fill_manual(values = c("TRUE" = "#C4C9CC", "FALSE" = "#255F80"), guide = "none") +
  scale_x_discrete(labels = facet_lab) +
  labs(x = NULL, y = "Change in plasma DDC\nbaseline to V10 (NPQ)") +
  theme_ms
save_fig(p_c2, "figS_treatment_C_ppmi_change_simple", 4.5, 3.3)

# C, backup version: each participant's two values joined by a line
pair_long <- bind_rows(
  data.frame(id = seq_along(ib), visit = "Baseline", DDC = xb["DDC", ib], grp = as.character(pair$change_group)),
  data.frame(id = seq_along(iv), visit = "V10",      DDC = xv["DDC", iv], grp = as.character(pair$change_group))) %>%
  filter(!is.na(grp)) %>%
  mutate(facet = factor(facet_lab[grp], levels = facet_lab), is_control = grp == "Control")

p_c <- ggplot(pair_long, aes(visit, DDC)) +
  geom_line(aes(group = id, color = is_control), linewidth = 0.25, alpha = 0.45) +
  geom_point(aes(color = is_control), size = 0.5, alpha = 0.6) +
  stat_summary(aes(group = 1), fun = mean, geom = "line", linewidth = 0.9, color = ink) +
  stat_summary(fun = mean, geom = "point", size = 1.8, color = ink) +
  geom_text(data = ann, aes(x = 1.5, y = Inf, label = label), vjust = 1.3, size = 2.4, color = ink,
            lineheight = 0.95, inherit.aes = FALSE) +
  facet_wrap(~ facet) +
  scale_color_manual(values = c("TRUE" = "#8E959A", "FALSE" = "#255F80"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Plasma DDC (NPQ)") +
  theme_ms
save_fig(p_c, "figS_treatment_C_ppmi_paired", 6, 3.3)

# Panel D: DDC against dose within treated PD (Cohort 4 LEDD; additional PD-only cohort, levodopa dose)
# the lines are unadjusted fits through the raw points; the label is the adjusted slope
d_names <- c("Cohort 4 (LEDD)", "Additional PD cohort (levodopa)")
dose_d <- bind_rows(
  data.frame(dataset = d_names[1], dose = m4$LEDD[tr], DDC = x4["DDC", tr]),
  data.frame(dataset = d_names[2], dose = ml$ldopa_mg[on], DDC = xl["DDC", on])) %>%
  mutate(dataset = factor(dataset, levels = d_names))
dose_lab <- bind_rows(dose4 %>% filter(Target == "DDC") %>% mutate(dataset = d_names[1]),
                      dose_pdg %>% filter(Target == "DDC") %>% mutate(dataset = d_names[2])) %>%
  mutate(dataset = factor(dataset, levels = d_names)) %>%
  left_join(dose_d %>% count(dataset), by = "dataset") %>%
  mutate(label = sprintf("  n = %d\n  %+.3f per 100 mg/day, P = %s", n, per_100mg, fmt_p(P)))

p_d <- ggplot(dose_d, aes(dose, DDC)) +
  geom_point(size = 0.7, alpha = 0.6, color = "#255F80") +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = ink, fill = "grey80", linewidth = 0.6) +
  geom_text(data = dose_lab, aes(x = -Inf, y = Inf, label = label), hjust = 0, vjust = 1.3, size = 2.4,
            color = ink, lineheight = 0.95) +
  facet_wrap(~ dataset, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(x = "Dose (mg/day)", y = "Plasma DDC (NPQ)") +
  theme_ms + theme(panel.grid.major.x = element_line(linewidth = 0.2, color = "grey92"))
save_fig(p_d, "figS_treatment_D_dose", 6, 3.2)

# all panels in one file, if patchwork is installed (otherwise assemble the PDFs in Illustrator)
if (requireNamespace("patchwork", quietly = TRUE)) {
  try({
    p_all <- patchwork::wrap_plots(p_a, p_b2, p_c2, p_d, ncol = 1, heights = c(1, 1.2, 1, 1)) +
      patchwork::plot_annotation(tag_levels = "A")
    save_fig(p_all, "figS_treatment_combined", 7, 13)
  })
} else message("patchwork not installed, panels saved separately")