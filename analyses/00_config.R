# --- 00_config.R -------------------------------------------------------------

# GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis 
# Last updated: December 14, 2026

# Houses paths and settings for the full pipeline. Every script sources the config.
# For each cohort: set COHORT and PLATE_CORRECTION below, save, then run scripts 01 to 04. 
# Scripts 05 onward are run once, after all cohorts are complete. 


# --- Paths --------------------------------------------------------------------
# Replace the three placeholders with your own paths, or put the same three lines
# in a file named paths_local.R in this folder. That file is read here if it
# exists and is not shared (it is listed in .gitignore).
BUCKET_DIR  <- "path/to/input_data"      # NPQ files and metadata
PROJECT_DIR <- "path/to/results"         # results are written here
# samples excluded as probable swaps (APOE4 readout disagrees with APOE genotype)
IDENTITY_EXCLUDE_FILE <- "path/to/identity_flagged_samples.csv"
if (file.exists("paths_local.R")) source("paths_local.R")

DATA_DIR     <- file.path(BUCKET_DIR, "metadata")
MANIFEST_DIR <- file.path(DATA_DIR, "GP2_nulisa_manifests")


# --- Settings to change for each run ----------------------------------------
COHORT           <- "p_ppmi_v10"
PLATE_CORRECTION <- "covariate"  # "covariate" = plate in the model; "none" = no plate term
FILTER_MODE      <- "none"       # part of the results folder names; no target filtering is applied


# --- Meta-analysis -----------------------------------------------------------
META_COHORTS    <- c("ELPD", "UMKLM_KUL", "NTUH", "TRAPCAF", "CANDAS-SMPD")
META_INPUT      <- "plate_adj"   # "plate_adj" or "plate_none" (no plate term in any cohort)
LOGFC_THRESHOLD <- 0.20


# --- Cohort settings ---------------------------------------------------------
# Defaults shared by most cohorts. Each cohort block below sets its own files
# and overrides only what differs.
MATRIX_TYPE         <- "PLASMA"
SAMPLE_DET_MIN      <- 0.90         # samples below this detectability are flagged, not dropped
VISIT_KEEP          <- NULL         # visit to keep; NULL = file has no visit column
ID_METHOD           <- "manifest"   # how a sample is linked to a donor: "manifest", "strip_suffix" or "column"
ID_COLUMN           <- NULL         # donor ID column in the NPQ file (ID_METHOD "column" only)
SAMPLE_ID_PATTERN   <- NULL         # expected SampleName format; NULL = not checked
GP2_JOIN_KEY        <- "GP2ID"      # master key column that matches the donor ID
MANIFEST_FILES      <- NULL
MANIFEST_SAMPLE_COL <- "sample_id"  # manifest column that matches SampleName
MANIFEST_GP2ID_COL  <- "GP2ID"
EXCLUDE_FROM_DA     <- "APOE4"      # APOE4 not modeled due to binary output
NPQ_SKIP            <- 0            # rows to skip above the header of the NPQ file

if (COHORT == "p111") {
  STUDY_FILTER        <- "ELPD"
  NPQ_DIR             <- file.path(BUCKET_DIR, "P111 GP2", "nulisa")
  NPQ_FILE            <- "P111_BSHRI_NULISAseq_Neuro220_NPQ_06082026.xlsx"
  MANIFEST_FILES      <- "ELPD_selfQCV2_2026-01-07_m3.csv"
  MANIFEST_SAMPLE_COL <- "GP2sampleID"

} else if (COHORT == "p118") {
  STUDY_FILTER   <- c("UMKLM", "KUL")
  NPQ_DIR        <- file.path(BUCKET_DIR, "P118 GP2", "nulisa")
  NPQ_FILE       <- "P118_BSHRI_NULISAseq_Neuro220_NPQ_06082026.xlsx"
  MANIFEST_FILES <- c("UMKLM_selfQCV2_2026-01-23_m11.csv",
                      "KUL_selfQCV2_2026-01-23_m4.csv")

} else if (COHORT == "p121") {
  STUDY_FILTER      <- "NTUH"
  ID_METHOD         <- "strip_suffix"   # SampleName minus the "_s2" suffix is the GP2ID
  SAMPLE_ID_PATTERN <- "^NTUH_[0-9]+_s[0-9]+$"
  NPQ_DIR           <- file.path(BUCKET_DIR, "P121 GP2", "nulisa")
  NPQ_FILE          <- "P121_BSHRI_NULISAseq_Neuro220_NPQ_06092026.xlsx"

} else if (COHORT == "p136") {
  STUDY_FILTER   <- "TRAPCAF"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P136 GP2", "nulisa")
  NPQ_FILE       <- "P136_NEW_BSHRI_NULISAseq_Neuro220Panel_NPQ_0825262026.xlsx"
  MANIFEST_FILES <- c("TRAPCAF_selfQCV2_2026-02-26_m2.csv",
                      "TRAPCAF_selfQCV2_2026-02-26_m3.csv")

} else if (COHORT == "p143") {
  STUDY_FILTER   <- "Nigeria-PD"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P143 GP2", "nulisa")
  NPQ_FILE       <- "P143_BSHRI_NULISAseq_Neuro220Panel_NPQ_08112026.xlsx"
  MANIFEST_FILES <- c("Nigeria-PD_selfQCV2_2026-03-30_m5.csv",
                      "Nigeria-PD_selfQCV2_2026-01-07_m3.csv")

} else if (COHORT == "p144") {
  STUDY_FILTER   <- "LARGEPD"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P144 GP2", "nulisa")
  NPQ_FILE       <- "P144_BSHRI_NULISAseq_Neuro220Panel_NPQ_0814262026.xlsx"
  MANIFEST_FILES <- "LARGEPD_selfQCV2_2026-04-09_m3.csv"

} else if (COHORT == "p146") {
  STUDY_FILTER   <- "PDGNRTN"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P146 GP2", "nulisa")
  NPQ_FILE       <- "P146_BSHRI_NULISAseq_Neuro220Panel_NPQ_08122026.xlsx"
  MANIFEST_FILES <- "PDGNRTN_selfQCV2_2026-04-07_m23.csv"

} else if (COHORT == "p144_p146") {
  # two NPQ files and two manifests, each manifest with its own sample column
  STUDY_FILTER        <- c("LARGEPD", "PDGNRTN")
  NPQ_DIR             <- BUCKET_DIR
  NPQ_FILE            <- c("P144 GP2/nulisa/P144_BSHRI_NULISAseq_Neuro220Panel_NPQ_0814262026.xlsx",
                           "P146 GP2/nulisa/P146_BSHRI_NULISAseq_Neuro220Panel_NPQ_08122026.xlsx")
  MANIFEST_FILES      <- c("LARGEPD_selfQCV2_2026-04-09_m3.csv",
                           "PDGNRTN_selfQCV2_2026-04-07_m23.csv")
  MANIFEST_SAMPLE_COL <- c("sample_id", "alternative_id1")

} else if (COHORT == "p148") {
  STUDY_FILTER   <- "PROSPECT"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P148 GP2", "nulisa")
  NPQ_FILE       <- "P148_BSHRI_NULISAseq_Neuro220Panel_NPQ_08112026.xlsx"
  MANIFEST_FILES <- "PROSPECT_selfQCV2_2026-03-27_m19.csv"

} else if (COHORT == "p149") {
  STUDY_FILTER   <- "CANDAS-SMPD"
  NPQ_DIR        <- file.path(BUCKET_DIR, "P149 GP2", "nulisa")
  NPQ_FILE       <- "P149_BSHRI_NULISAseq_Neuro220Panel_NPQ_08112026.xlsx"
  MANIFEST_FILES <- "CANDAS-SMPD_selfQCV2_2026-04-09_m2.csv"

} else if (COHORT %in% c("p_ppmi", "p_ppmi_v10")) {
  # PPMI Project 312: baseline (p_ppmi) or visit 10 (p_ppmi_v10)
  VISIT_KEEP      <- if (COHORT == "p_ppmi") "BL" else "V10"
  STUDY_FILTER    <- c("PPMI-G", "PPMI-N")
  ID_METHOD       <- "column"
  ID_COLUMN       <- "PatNo"
  GP2_JOIN_KEY    <- "clinical_id"          # PatNo is clinical_id in the master key
  EXCLUDE_FROM_DA <- c("APOE4", "mCherry")  # mCherry is an internal control
  NPQ_DIR         <- file.path(BUCKET_DIR, "PPMI", "extracted")
  NPQ_FILE        <- "PPMI_Project_312_NULISAseq_Neuro_Panel_1-NPQ_Counts_Plasma_Cohort.xlsx"
  NPQ_SKIP        <- 1                      # one note row above the header

} else {
  stop("Unknown COHORT: ", COHORT)
}


# --- Results folders and files ----------------------------------------------
PLATE_SUFFIX <- switch(PLATE_CORRECTION, none = "_plate_none", covariate = "_plate_adj")
COHORT_DIR   <- paste0("results_", COHORT, "_v2")

RESULTS_BASE <- file.path(PROJECT_DIR, paste0(COHORT_DIR, "_filter_", FILTER_MODE))

RESULTS_01_DIR <- file.path(RESULTS_BASE, "01_load_filter")
RESULTS_02_DIR <- file.path(RESULTS_BASE, "02_merge_gp2")
RESULTS_03_DIR <- file.path(RESULTS_BASE, paste0("03_differential_abundance", PLATE_SUFFIX))
RESULTS_04_DIR <- file.path(RESULTS_BASE, paste0("04_qc_report", PLATE_SUFFIX))

# The SC drift step does not depend on the DA model, so it has no plate suffix
SC_DRIFT_DIR  <- file.path(RESULTS_BASE, "02b_sc_drift")
SC_DRIFT_FILE <- file.path(SC_DRIFT_DIR, paste0("sc_drift_", COHORT, ".csv"))

# SummarizedExperiment (SE) objects written by 01 and 02a, read by later scripts
SE_FILTERED <- file.path(RESULTS_01_DIR, paste0("se_", COHORT, "_Neuro220_filtered.rds"))
SE_MERGED   <- file.path(RESULTS_02_DIR, paste0("se_", COHORT, "_Neuro220_with_metadata.rds"))


# --- Metadata files (inside DATA_DIR) ---------------------------------------
MASTER_KEY_FILE     <- "R12/INTERNAL_USE_ONLY_master_key_release12_final_vwb.csv" # GP2 release 12
META6_FILE          <- file.path(DATA_DIR, "meta6_genes.csv") # GP2 Meta6 GWAS gene list
PPMI_CURATED_FILE   <- file.path(BUCKET_DIR, "PPMI", "clinical_metadata", "PPMI_Curated_Data_Cut_Public_20260511.xlsx")


# --- Thresholds --------------------------------------------------------------
FDR_THRESHOLD        <- 0.05
OUTLIER_SD_THRESHOLD <- 4


# Targets detectable in fewer than 50% of samples (Alamar's threshold) are
# flagged in the DA results. They are not removed.
DET_THRESH        <- 0.50
REPORT_MIN_DETECT <- 0.50

# Minimum non-missing samples for a target to be modeled (none fall below this in our data)
MIN_SAMPLES_PER_TARGET <- 20


# --- Sample handling ---------------------------------------------------------


if (!file.exists(IDENTITY_EXCLUDE_FILE)) {
  stop("sample swap file not found, check config path: ", IDENTITY_EXCLUDE_FILE)
}
identity_flags   <- read.csv(IDENTITY_EXCLUDE_FILE, stringsAsFactors = FALSE)
IDENTITY_EXCLUDE <- identity_flags$SampleName[identity_flags$APOE4_SAMPLE_CHECK == "FAIL"]


# --- DA model ----------------------------------------------------------------
# Covariates are age and sex. Plate included when appropriate. 
DA_COVARIATES <- c("age", "sex_clean")

# Diagnoses removed from the PD vs control comparison
EXCLUDE_DIAGNOSES <- c("Prodromal", "NMC Prodromal", "Prodromal motor PD",
                       "Prodromal non-motor PD", "Unaffected with hyposmia")


# --- Special target categories (NULISAseqR user guide) ----------------------

HIGH_ABUNDANCE_TARGETS <- list(
  Inflammation = c("CRP", "KNG1"),
  CNS_Disease  = c("APOE", "CRP"),
  Neuro220     = c("APOA1", "APOA2", "APOE", "APOH", "C1q",
                   "CRP", "PPBP", "PROS1", "SERPINA3")
)

RARE_CASE_TARGETS <- list(
  Inflammation = character(0),
  CNS_Disease  = character(0),
  Neuro220     = c("APOE4", "mHTT-exon1", "pLRRK2-S1292",
                   "pPRKN-S65", "pQ-ATXN3", "pQ-HTT", "pRAB10-T73",
                   "pRAB12-S106", "pRAB29-T71")
)


# --- Alamar QC flags (Neuro 220 data sheet, Table 3) ------------------------
# These are carried into the DA results as flags. None are used as a filter.

# Cross-reactivity above 1%. Values are the reported cross-reactivity (%).
CROSS_REACTIVE_TARGETS <- list(
  Neuro220 = c("CCL4" = 1438.1, "CCL3" = 294.3, "Oligo-SNCA" = 99.3,
               "PGK1" = 22.7, "pPRKN-S65" = 10.1, "VSNL1" = 9.9,
               "pQ-ATXN3" = 5.1, "pQ-HTT" = 1.8),
  CNS_Disease  = character(0),
  Inflammation = character(0)
)

# Cross-reactive targets whose partner is also on the panel
XR_PARTNER_ON_PANEL <- list(
  Neuro220 = c("Oligo-SNCA", "pPRKN-S65", "pQ-ATXN3", "pQ-HTT")
)

# Plasma detectability below 50% in normal controls (rare-case targets not listed)
VENDOR_LOW_DETECT <- list(
  Neuro220 = c("YWHAZ", "PTN", "SNCB", "SNAP25", "Aβ38", "CGRP",
               "FCGR2B", "UCHL1", "GSDMD", "PARP1", "UBB")
)

# Plasma CV above 20% (intra- or inter-plate)
VENDOR_HIGH_CV_PLASMA <- list(
  Neuro220 = c("pPRKN-S65", "pRAB29-T71", "pQ-HTT", "pRAB12-S106",
               "BASP1", "CGRP", "SNCB", "CST5", "pLRRK2-S1292",
               "pRAB10-T73", "pQ-ATXN3", "PARK7")
)

# Hemoglobin interference, from Alamar's Inflammation 250 validation. We assume
# the same targets behave the same on Neuro220 (not confirmed by the vendor).
# Values are the lowest hemoglobin concentration (g/L) with a deviation above 30%.
VENDOR_HEMOLYSIS_SENSITIVE <- list(
  Neuro220 = c("CCL5" = 2, "FLT1" = 2, "IL18" = 2, "S100A12" = 2, "IL16" = 10)
)


# --- Fix Target Names ---------------------------------------------------------
# Repair the garbled Aβ target names in the PPMI export
fix_target_names <- function(x) {
  replacements <- c(
   "AÎ²38" = "Aβ38",
   "AÎ²40" = "Aβ40",
    "AÎ²42" = "Aβ42"
    )
  hit <- x %in% names(replacements)
  x[hit] <- unname(replacements[x[hit]])
  x
}


# --- Checks ------------------------------------------------------------------
stopifnot(
  ID_METHOD %in% c("column", "strip_suffix", "manifest"),
  (ID_METHOD == "manifest") == !is.null(MANIFEST_FILES),
  is.null(SAMPLE_ID_PATTERN) || nzchar(SAMPLE_ID_PATTERN),
  length(SAMPLE_DET_MIN) == 1, SAMPLE_DET_MIN > 0, SAMPLE_DET_MIN <= 1,
  FILTER_MODE %in% c("default", "none"),
  PLATE_CORRECTION %in% c("none", "covariate")
)

message("CONFIG | cohort: ", COHORT, " | plate: ", PLATE_CORRECTION,
        " | filter: ", FILTER_MODE)