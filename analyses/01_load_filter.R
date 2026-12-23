# --- 01_load_filter.R ---------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Loads the NPQ file for the cohort set in the config, keeps plasma study
# samples, links each sample to a donor ID, and saves a SummarizedExperiment
# with sample and target QC flags. No sample or target is removed for low
# detectability here but both are flagged. 

# Last updated: December 15, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(readxl)

source("00_config.R")

dir.create(RESULTS_01_DIR, showWarnings = FALSE, recursive = TRUE)

ha_targets   <- HIGH_ABUNDANCE_TARGETS$Neuro220
rare_targets <- RARE_CASE_TARGETS$Neuro220


# --- Load NPQ data ------------------------------------------------------------
# NPQ_FILE can list more than one file. Everything is read as text first.
npq_long <- bind_rows(lapply(file.path(NPQ_DIR, NPQ_FILE), function(f)
  read_excel(f, sheet = 1, skip = NPQ_SKIP, na = "NA", col_types = "text")))
message("Rows read: ", nrow(npq_long))

npq_long$Target <- fix_target_names(npq_long$Target)

# Column names differ between sites, so rename to one set
npq_long <- rename(npq_long, any_of(c(Biofluid       = "SampleMatrixType",
                                      LOD            = "targetLOD_NPQ",
                                      CLINICAL_EVENT = "ClinicalEvent")))


# --- Link each sample to a donor ID -------------------------------------------
# Three routes, set by ID_METHOD in the config:
#   "column"        the NPQ file already has a participant ID column
#   "strip_suffix"  SampleName minus the "_s2" aliquot suffix is the GP2ID
#   "manifest"      SampleName is a site ID; the manifest maps it to a GP2ID
if (ID_METHOD == "column") {
  npq_long$DONOR_ID <- as.character(npq_long[[ID_COLUMN]])

} else if (ID_METHOD == "strip_suffix") {
  npq_long$DONOR_ID <- sub("_s[0-9]+$", "", npq_long$SampleName)

} else if (ID_METHOD == "manifest") {
  lookup <- bind_rows(lapply(seq_along(MANIFEST_FILES), function(i) {
    m   <- read.csv(file.path(MANIFEST_DIR, MANIFEST_FILES[i]), stringsAsFactors = FALSE)
    col <- if (length(MANIFEST_SAMPLE_COL) > 1) MANIFEST_SAMPLE_COL[i] else MANIFEST_SAMPLE_COL
    data.frame(SampleName = trimws(gsub("'", "", as.character(m[[col]]))),
               DONOR_ID   = trimws(as.character(m[[MANIFEST_GP2ID_COL]])))
  })) %>%
    filter(SampleName != "", DONOR_ID != "") %>%
    distinct()

  # a sample name must map to one donor
  conflicts <- unique(lookup$SampleName[duplicated(lookup$SampleName)])
  if (length(conflicts) > 0) {
    print(lookup %>% filter(SampleName %in% conflicts) %>% arrange(SampleName))
    stop(length(conflicts), " SampleName(s) map to more than one donor ID in the manifests")
  }

  npq_long <- npq_long %>%
    mutate(SampleName = trimws(SampleName)) %>%
    left_join(lookup, by = "SampleName")
}


# --- Keep plasma study samples ------------------------------------------------
# toupper() because sites write "PLASMA", "plasma", "Sample", "SAMPLE"
npq_samples <- npq_long %>%
  filter(toupper(SampleType) == "SAMPLE",
         toupper(Biofluid) == toupper(MATRIX_TYPE))

if (!is.null(VISIT_KEEP)) {
  npq_samples <- npq_samples %>% filter(CLINICAL_EVENT %in% VISIT_KEEP)
}
message("Plasma study wells: ", n_distinct(npq_samples$SampleName))

# wells that could not be linked to a donor are dropped
no_donor <- is.na(npq_samples$DONOR_ID) | npq_samples$DONOR_ID == "NA"
message("Wells with no donor ID (dropped): ", n_distinct(npq_samples$SampleName[no_donor]))
npq_samples <- npq_samples[!no_donor, ]

# Control wells that are labeled as a "Sample" (in P121, three plasma 
# QC wells named "PQC_Lot...") are dropped
if (!is.null(SAMPLE_ID_PATTERN)) {
  bad_id <- !grepl(SAMPLE_ID_PATTERN, npq_samples$SampleName)
  message("Wells not matching the sample ID pattern (dropped): ",
          n_distinct(npq_samples$SampleName[bad_id]))
  npq_samples <- npq_samples[!bad_id, ]
}

# Donors with more than one sample are dropped. The visit labels are not
# defined, so we do not pick between samples. The list is saved.
pairs         <- distinct(npq_samples, SampleName, DONOR_ID)
repeat_donors <- unique(pairs$DONOR_ID[duplicated(pairs$DONOR_ID)])

if (length(repeat_donors) > 0) {
  write.csv(npq_samples %>%
              filter(DONOR_ID %in% repeat_donors) %>%
              distinct(SampleName, DONOR_ID, PlateID),
            file.path(RESULTS_01_DIR, "repeat_donors_Neuro220.csv"), row.names = FALSE)
  npq_samples <- npq_samples %>% filter(!DONOR_ID %in% repeat_donors)
}
message("Donors with more than one sample (dropped): ", length(repeat_donors))
message("Samples kept: ", n_distinct(npq_samples$SampleName))

npq_samples <- npq_samples %>%
  mutate(NPQ = as.numeric(NPQ), LOD = as.numeric(LOD))

# each sample must have one value per target
dups <- npq_samples %>% count(SampleName, Target) %>% filter(n > 1)
if (nrow(dups) > 0) {
  stop(nrow(dups), " SampleName x Target pairs have more than one measurement")
}


# --- Sample detectability -----------------------------------------------------
# Percent of targets above the LOD in each sample 
# High-abundance and rare-case targets are left out
# Samples below SAMPLE_DET_MIN are flagged, not dropped
sample_det <- npq_samples %>%
  filter(!Target %in% c(ha_targets, rare_targets)) %>%
  group_by(SampleName) %>%
  summarise(pct_above_lod = round(100 * mean(NPQ > LOD, na.rm = TRUE), 1),
            .groups = "drop") %>%
  mutate(detectability_flag = pct_above_lod < SAMPLE_DET_MIN * 100)

message("Samples flagged below ", SAMPLE_DET_MIN * 100, "% detectability: ",
        sum(sample_det$detectability_flag))

write.csv(sample_det, file.path(RESULTS_01_DIR, "sample_detectability_Neuro220.csv"),
          row.names = FALSE)

# one row per sample
sample_meta <- npq_samples %>%
  select(SampleName, PlateID, SampleQC, DONOR_ID, any_of("CLINICAL_EVENT"), Biofluid) %>%
  distinct(SampleName, .keep_all = TRUE) %>%
  left_join(sample_det, by = "SampleName") %>%
  mutate(sample_qc_flag = !tolower(SampleQC) %in% c("passed", "pass")) %>%
  arrange(SampleName)


# --- Target detectability and status ------------------------------------------
# Percent of samples below the LOD, per target. High-abundance targets have no
# LOD, so their value is NaN.
lod_report <- npq_samples %>%
  mutate(high_abundance = Target %in% ha_targets,
         rare_case      = Target %in% rare_targets) %>%
  group_by(Target, high_abundance, rare_case) %>%
  summarise(pct_below_lod = round(100 * mean(NPQ < LOD, na.rm = TRUE), 1),
            .groups = "drop") %>%
  arrange(desc(pct_below_lod))

write.csv(lod_report, file.path(RESULTS_01_DIR, "lod_report_Neuro220.csv"), row.names = FALSE)

#   na_prop       = proportion of values that are NA
#   zero_prop     = proportion of non-missing values that are exactly 0 (zero reads)
#   detectability = proportion of non-missing values above the LOD
target_status <- npq_samples %>%
  group_by(Target) %>%
  summarise(
    n_values      = n(),
    n_present     = sum(!is.na(NPQ)),
    n_zero        = sum(!is.na(NPQ) & NPQ == 0),
    na_prop       = mean(is.na(NPQ)),
    zero_prop     = ifelse(n_present > 0, n_zero / n_present, NA_real_),
    detectability = ifelse(n_present > 0,
                           sum(!is.na(NPQ) & !is.na(LOD) & NPQ > LOD) /
                             sum(!is.na(NPQ) & !is.na(LOD)), NA_real_),
    .groups = "drop"
  ) %>%
  mutate(
    category = case_when(Target %in% ha_targets   ~ "high_abundance",
                         Target %in% rare_targets ~ "rare_case",
                         TRUE                     ~ "standard"),
    exempt   = category == "rare_case",
    # only targets with no data at all are dropped
    status   = case_when(n_present == 0 ~ "dropped_no_data",
                         exempt         ~ "kept_rare_case",
                         TRUE           ~ "kept"),
    low_detect_flag = !is.na(detectability) & detectability < DET_THRESH
  )

write.csv(target_status, file.path(RESULTS_01_DIR, "target_status_Neuro220.csv"),
          row.names = FALSE)

targets_pass <- target_status$Target[target_status$status != "dropped_no_data"]

message("Targets kept: ", length(targets_pass),
        " | dropped (no data): ", sum(target_status$status == "dropped_no_data"),
        " | kept and flagged under ", DET_THRESH * 100, "% detectable: ",
        sum(target_status$low_detect_flag & target_status$status != "dropped_no_data"))

# a target with no data should be a high-abundance target
unexpected <- target_status$Target[target_status$status == "dropped_no_data" &
                                     target_status$category != "high_abundance"]
if (length(unexpected) > 0) {
  message("Check: no data for target(s) that are not high-abundance: ",
          paste(unexpected, collapse = ", "))
}


# --- Build the SummarizedExperiment -------------------------------------------
# targets as rows, samples as columns
npq_wide <- npq_samples %>%
  select(SampleName, Target, NPQ) %>%
  pivot_wider(names_from = SampleName, values_from = NPQ) %>%
  filter(Target %in% targets_pass)

npq_matrix <- as.matrix(select(npq_wide, -Target))
rownames(npq_matrix) <- npq_wide$Target

col_data <- as.data.frame(sample_meta[match(colnames(npq_matrix), sample_meta$SampleName), ])
rownames(col_data) <- col_data$SampleName

row_data <- as.data.frame(target_status[match(rownames(npq_matrix), target_status$Target), ])
rownames(row_data) <- row_data$Target

se <- SummarizedExperiment(assays  = list(npq = npq_matrix),
                           colData = col_data,
                           rowData = row_data)

# samples and targets must line up with their metadata
stopifnot(identical(colnames(se), colData(se)$SampleName),
          identical(rownames(se), rowData(se)$Target),
          !anyNA(colData(se)$DONOR_ID))

saveRDS(se, SE_FILTERED)


# --- Summary ------------------------------------------------------------------
summary_df <- data.frame(
  panel            = "Neuro220",
  n_samples        = ncol(se),
  n_targets_passed = nrow(se),
  n_sampleqc_flag  = sum(colData(se)$sample_qc_flag, na.rm = TRUE),
  n_sampledet_flag = sum(colData(se)$detectability_flag, na.rm = TRUE),
  n_lowdetect_kept = sum(rowData(se)$low_detect_flag, na.rm = TRUE)
)

write.csv(summary_df, file.path(RESULTS_01_DIR, paste0(COHORT, "_load_summary.csv")),
          row.names = FALSE)
print(summary_df)