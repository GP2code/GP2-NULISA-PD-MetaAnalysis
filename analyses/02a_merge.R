# --- 02a_merge.R --------------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Adds clinical metadata to the SummarizedExperiment saved by script 01.
# Each sample's donor ID is matched to the GP2 release to get diagnosis,
# age, sex and ancestry. Phenotype is then set to PD or Control; every other
# diagnosis is left as NA and is not analyzed.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)

source("00_config.R")

dir.create(RESULTS_02_DIR, showWarnings = FALSE, recursive = TRUE)


# --- Load the master key ------------------------------------------------------
# keep this cohort's rows and the columns used later
master_key <- read.csv(file.path(DATA_DIR, MASTER_KEY_FILE), stringsAsFactors = FALSE)

study_key <- master_key %>%
  filter(study %in% STUDY_FILTER) %>%
  mutate(clinical_id = as.character(clinical_id)) %>%
  select(clinical_id, GP2ID, GP2sampleID, study,
         diagnosis, GP2_PHENO, GP2_phenotype, study_arm, study_type,
         biological_sex_for_qc, age, age_of_onset, age_at_diagnosis,
         age_at_death, age_at_last_follow_up, GP2_phenotype_for_qc,
         family_history_pd, nba_label, nba, wgs_label,
         race_for_qc, region_for_qc) %>%
  mutate(join_key = .data[[GP2_JOIN_KEY]]) %>%
  filter(!is.na(join_key), trimws(join_key) != "")

message("Release (master key) rows for this cohort: ", nrow(study_key))
stopifnot(nrow(study_key) > 0)

# the join key must be unique, or the join would add rows
if (any(duplicated(study_key$join_key))) {
  stop("Duplicate ", GP2_JOIN_KEY, " in the release for this cohort")
}


# --- Join the master key to the samples ---------------------------------------
se <- readRDS(SE_FILTERED)

meta <- as.data.frame(colData(se)) %>%
  mutate(DONOR_ID = as.character(DONOR_ID)) %>%
  left_join(study_key, by = c("DONOR_ID" = "join_key"))

# Some donors are not in the release yet. For those cohorts, their
# phenotype, age and sex are taken from the manifest. The release is used
# wherever it has a value.
if (!is.null(MANIFEST_FILES)) {
  manifest <- bind_rows(lapply(seq_along(MANIFEST_FILES), function(i) {
    m   <- read.csv(file.path(MANIFEST_DIR, MANIFEST_FILES[i]), stringsAsFactors = FALSE)
    col <- if (length(MANIFEST_SAMPLE_COL) > 1) MANIFEST_SAMPLE_COL[i] else MANIFEST_SAMPLE_COL
    m %>% transmute(SampleName    = trimws(gsub("'", "", as.character(.data[[col]]))),
                    man_phenotype = GP2_phenotype,
                    man_age       = age,
                    man_sex       = biological_sex_for_qc)
  })) %>%
    distinct()

  # a sample must have one phenotype, age and sex across the manifests
  conflicts <- unique(manifest$SampleName[duplicated(manifest$SampleName)])
  if (length(conflicts) > 0) {
    print(manifest %>% filter(SampleName %in% conflicts) %>% arrange(SampleName))
    stop(length(conflicts), " SampleName(s) have conflicting phenotype/age/sex in the manifests")
  }

  meta <- meta %>%
    left_join(manifest, by = "SampleName") %>%
    mutate(across(c(GP2_phenotype, biological_sex_for_qc),
                  ~ ifelse(trimws(.x) == "", NA_character_, .x)),
           metadata_source = ifelse(is.na(GP2ID), "manifest", "master_key"),
           GP2_phenotype = coalesce(GP2_phenotype, man_phenotype),
           age           = coalesce(age, man_age),
           biological_sex_for_qc = coalesce(biological_sex_for_qc, man_sex))
}

# the joins must not add or drop samples
stopifnot(nrow(meta) == ncol(se))

n_matched <- sum(!is.na(meta$GP2ID))
message("Samples matched to the master key: ", n_matched, " of ", nrow(meta))


# --- Clean sex, phenotype and ancestry ----------------------------------------
meta <- meta %>%
  mutate(
    sex_clean = case_when(
      trimws(biological_sex_for_qc) %in% c("F", "Female") ~ "Female",
      trimws(biological_sex_for_qc) %in% c("M", "Male")   ~ "Male",
      TRUE ~ NA_character_),
    # only PD and Control are analyzed
    phenotype_clean = case_when(
      trimws(GP2_phenotype) == "PD"      ~ "PD",
      trimws(GP2_phenotype) == "Control" ~ "Control",
      TRUE ~ NA_character_),
    # genetic ancestry: array (NBA) label first, then WGS label
    ancestry = case_when(
      !is.na(nba_label) & nba_label != "" ~ nba_label,
      !is.na(wgs_label) & wgs_label != "" ~ wgs_label,
      TRUE ~ NA_character_),
    ancestry_source = case_when(
      !is.na(nba_label) & nba_label != "" ~ "NBA",
      !is.na(wgs_label) & wgs_label != "" ~ "WGS",
      TRUE ~ NA_character_)
  )

# prodromal diagnoses (EXCLUDE_DIAGNOSES in the config) are not counted as controls
prodromal <- !is.na(meta$diagnosis) & meta$diagnosis %in% EXCLUDE_DIAGNOSES
meta$phenotype_clean[prodromal] <- NA

# samples that will not be analyzed, and why
not_analyzed <- meta %>% filter(is.na(phenotype_clean))
message("Samples without a PD or Control phenotype (not analyzed): ", nrow(not_analyzed))
if (nrow(not_analyzed) > 0) {
  print(not_analyzed %>%
          count(across(any_of(c("metadata_source", "GP2_phenotype", "diagnosis"))), sort = TRUE))
}


# --- Save ---------------------------------------------------------------------
# sample order must be unchanged before the metadata is put back
stopifnot(identical(as.character(meta$SampleName), colnames(se)))
rownames(meta) <- meta$SampleName
colData(se) <- DataFrame(meta)

saveRDS(se, SE_MERGED)

# Samples not in the release. For manifest cohorts they are still analyzed;
# this list tracks who still needs a genotyping release (ancestry, variants).
not_in_key <- meta %>%
  filter(is.na(GP2ID)) %>%
  select(SampleName, DONOR_ID, PlateID, SampleQC, pct_above_lod)

if (nrow(not_in_key) > 0) {
  write.csv(not_in_key, file.path(RESULTS_02_DIR, paste0("not_in_r12_", COHORT, "_Neuro220.csv")),
            row.names = FALSE)
}


# --- Summary ------------------------------------------------------------------
summary_df <- data.frame(
  panel            = "Neuro220",
  n_samples        = nrow(meta),
  n_matched        = n_matched,
  match_pct        = round(100 * n_matched / nrow(meta), 1),
  n_PD             = sum(meta$phenotype_clean == "PD", na.rm = TRUE),
  n_Control        = sum(meta$phenotype_clean == "Control", na.rm = TRUE),
  n_unmatched      = sum(is.na(meta$GP2ID)),
  n_from_manifest  = if ("metadata_source" %in% names(meta)) sum(meta$metadata_source == "manifest") else 0L,
  n_ancestry_known = sum(!is.na(meta$ancestry)),
  # PD or Control with age and sex present
  n_da_ready       = sum(meta$phenotype_clean %in% c("PD", "Control") &
                           complete.cases(meta[, DA_COVARIATES, drop = FALSE]))
)

write.csv(summary_df, file.path(RESULTS_02_DIR, paste0(COHORT, "_merge_summary.csv")),
          row.names = FALSE)
print(summary_df)