# --- 05_combine_da_results.R --------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Combines the per-cohort results into one table with one row per cohort and 
# target including the estimate from script 03 (logFC, SE, p) plus the QC
# columns from script 04. Script 06 runs the meta-analysis on these tables.

# Run after scripts 01 to 04 have been run for every cohort listed below, with
# each plate setting (plate_adj, plate_none) that the two models need.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
library(tidyverse)

source("00_config.R")

# Cohort labels used in the combined tables. 
cohorts <- c(p111 = "ELPD",
             p118 = "UMKLM_KUL",
             p121 = "NTUH",
             p136 = "TRAPCAF",
             p149 = "CANDAS-SMPD")

# which results folder to read for each cohort under each plate model
plate_rule <- list(
  plate_adj  = c(p111 = "_plate_adj",  p118 = "_plate_adj", p121 = "_plate_none",
                 p136 = "_plate_adj",  p149 = "_plate_adj"),
  plate_none = setNames(rep("_plate_none", length(cohorts)), names(cohorts))
)


# --- Read one cohort ----------------------------------------------------------
read_cohort <- function(co, sfx) {
  folder  <- file.path(PROJECT_DIR, paste0("results_", co, "_v2_filter_", FILTER_MODE))
  da_file <- file.path(folder, paste0("03_differential_abundance", sfx), "DA_results_all_Neuro220.csv")
  qc_file <- file.path(folder, paste0("04_qc_report", sfx), "qc_target_Neuro220.csv")

  # a missing file stops the script, so no cohort is left out without notice
  if (!file.exists(da_file)) stop("No DA results for ", co, sfx, ", run script 03: ", da_file)
  if (!file.exists(qc_file)) stop("No QC table for ", co, sfx, ", run script 04: ", qc_file)

  da <- read.csv(da_file, stringsAsFactors = FALSE)
  qc <- read.csv(qc_file, stringsAsFactors = FALSE)

  # the QC table must cover the same targets and come from the same DA results
  qc_p <- qc$adj.P.Val[match(da$Target, qc$Target)]
  if (anyNA(match(da$Target, qc$Target)) || !isTRUE(all.equal(qc_p, da$adj.P.Val))) {
    stop("The QC table for ", co, sfx, " does not match its DA results, rerun script 04")
  }

  # add the QC columns that the DA table does not already have
  da %>%
    left_join(select(qc, Target, !any_of(names(da))), by = "Target") %>%
    mutate(cohort = co, cohort_label = cohorts[[co]], plate_model = sfx, .before = 1)
}


# --- Combine and save ---------------------------------------------------------
for (model in names(plate_rule)) {
  combined <- bind_rows(lapply(names(cohorts), function(co)
    read_cohort(co, plate_rule[[model]][[co]])))

  message(model, ": ", nrow(combined), " rows from ", n_distinct(combined$cohort), " cohorts")
  write.csv(combined, file.path(PROJECT_DIR, paste0("DA_all_cohorts_combined_", model, ".csv")),
            row.names = FALSE)
}