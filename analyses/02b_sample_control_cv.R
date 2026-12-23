# --- 02b_sample_control_cv.R --------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Measures technical variation using the sample control (SC) wells. SC wells
# hold the same pooled plasma on every plate and are not used in normalization,
# so differences between them are technical, not biological. For each target
# this gives the SC median on each plate, how far each plate sits from the
# median across plates (drift), and the intra- and inter-plate CV.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
library(tidyverse)
library(readxl)

source("00_config.R")

dir.create(SC_DRIFT_DIR, showWarnings = FALSE, recursive = TRUE)


# --- Load SC wells ------------------------------------------------------------
npq <- bind_rows(lapply(file.path(NPQ_DIR, NPQ_FILE), function(f) {
  read_excel(f, sheet = 1, skip = NPQ_SKIP, na = "NA") %>%
    mutate(across(any_of(c("NPQ", "targetLOD_NPQ", "LOD")), as.numeric))
})) %>%
  rename(any_of(c(LOD = "targetLOD_NPQ")))

npq$Target <- fix_target_names(npq$Target)

# plates are labeled p1, p2, ... in sorted PlateID order
sc <- npq %>%
  filter(SampleType == "SC") %>%
  mutate(linear = 2^NPQ - 1,   # CV is calculated on the unlogged scale
         plate  = paste0("p", match(PlateID, sort(unique(PlateID)))))

message("SC wells: ", n_distinct(sc$SampleName), " across ", n_distinct(sc$plate), " plates")
if (nrow(sc) == 0) {
  message("No wells with SampleType 'SC' in this file. The SC tables will be empty.")
}

# SC values below the LOD are left out of the CV. High-abundance targets have
# no LOD, so all their values are kept.
ok <- sc %>% filter(is.na(LOD) | NPQ > LOD)


# --- Per-plate median, drift and intra-plate CV -------------------------------
# For each target on each plate: the median of the SC replicates, and the CV
# between them. Drift (delta_npq) is the plate median minus the median across plates.
per_plate <- ok %>%
  group_by(Target, plate) %>%
  summarise(n_sc_above_lod = n(),
            npq_median     = median(NPQ),
            npq_sd         = sd(NPQ),
            intra_cv       = if (n() >= 2) 100 * sd(linear) / mean(linear) else NA_real_,
            .groups = "drop") %>%
  group_by(Target) %>%
  mutate(delta_npq = npq_median - median(npq_median)) %>%
  ungroup()

# Intra-plate CV per target is summarized as the median across plates (our choice)
intra_summary <- per_plate %>%
  group_by(Target) %>%
  summarise(intra_cv_median = median(intra_cv, na.rm = TRUE),
            intra_cv_max = if (all(is.na(intra_cv))) NA_real_ else max(intra_cv, na.rm = TRUE),
            worst_plate  = if (all(is.na(intra_cv))) NA_character_ else plate[which.max(intra_cv)],
            .groups = "drop")

drift_max <- per_plate %>%
  group_by(Target) %>%
  summarise(max_abs_drift = max(abs(delta_npq)), .groups = "drop")


# --- Inter-plate CV -----------------------------------------------------------
# CV across all SC wells on all plates
inter <- ok %>%
  group_by(Target) %>%
  summarise(n_sc_total = n(),
            n_plates   = n_distinct(plate),
            inter_cv   = if (n() >= 2) 100 * sd(linear) / mean(linear) else NA_real_,
            .groups = "drop")

message("Median intra-plate CV across targets: ",
        round(median(intra_summary$intra_cv_median, na.rm = TRUE), 2),
        "% | median inter-plate CV: ", round(median(inter$inter_cv, na.rm = TRUE), 2), "%")


# --- Save ---------------------------------------------------------------------
# one row per target, with one set of columns per plate
sc_drift <- per_plate %>%
  pivot_wider(names_from  = plate,
              values_from = c(n_sc_above_lod, npq_median, npq_sd, delta_npq, intra_cv)) %>%
  left_join(intra_summary, by = "Target") %>%
  left_join(drift_max,     by = "Target") %>%
  left_join(inter,         by = "Target") %>%
  arrange(desc(max_abs_drift))

write.csv(sc_drift, SC_DRIFT_FILE, row.names = FALSE)

# one row per target and plate
write.csv(per_plate, file.path(SC_DRIFT_DIR, paste0("sc_drift_long_", COHORT, ".csv")),
          row.names = FALSE)

# which PlateID each plate label (p1, p2, ...) stands for
print(sc %>% distinct(plate, PlateID) %>% arrange(plate))