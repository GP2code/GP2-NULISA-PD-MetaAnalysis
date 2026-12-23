# --- 03_differential_abundance.R ----------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Differential abundance (PD vs control) for the cohort set in the config.
# One linear model per target: NPQ ~ phenotype + age + sex (+ plate when
# PLATE_CORRECTION is "covariate"). Results are saved with target QC flags,
# Neuro220 data sheet flags and the sample control (SC) CV from script 02b.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
# SummarizedExperiment must be loaded before tidyverse
library(SummarizedExperiment)
library(tidyverse)
library(limma)
library(ggrepel)

source("00_config.R")

dir.create(RESULTS_03_DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(SC_DRIFT_FILE)) {
  stop("SC drift file not found, run 02b first: ", SC_DRIFT_FILE)
}

# genes near PD GWAS loci (GP2 Meta6) - used to annotate the results
meta6_genes <- unique(read.csv(META6_FILE, stringsAsFactors = FALSE)$Meta6_Genes)


# --- Fit the model for every target -------------------------------------------
# Ordinary least squares per target (lmFit without eBayes), so the standard
# error, t and p-value are the same as from lm() and can be meta-analyzed.
fit_da <- function(se) {
  meta <- as.data.frame(colData(se))
  expr <- assay(se, "npq")
  form <- paste("~ phenotype_clean +", paste(DA_COVARIATES, collapse = " + "))
  if (PLATE_CORRECTION == "covariate") form <- paste(form, "+ PlateID")
  design <- model.matrix(as.formula(form), data = meta)
  stopifnot(nrow(design) == ncol(expr))   # a dropped row here means a missing covariate

  fit <- lmFit(expr, design)

  logfc <- fit$coefficients[, "phenotype_cleanPD"]
  se_fc <- fit$sigma * fit$stdev.unscaled[, "phenotype_cleanPD"]
  p     <- 2 * pt(-abs(logfc / se_fc), df = fit$df.residual)

  tibble(Target    = rownames(expr),
         logFC     = logfc,
         SE        = se_fc,
         t         = logfc / se_fc,
         P.Value   = p,
         adj.P.Val = p.adjust(p, "BH"),
         df        = fit$df.residual,
         n         = ncol(expr)) %>%
    arrange(P.Value)
}


# --- Build the analysis cohort ------------------------------------------------
se <- readRDS(SE_MERGED)
all_targets <- rownames(se)

# PD and control samples only, without the probable sample swaps
se <- se[, colData(se)$phenotype_clean %in% c("PD", "Control")]
se <- se[, !colnames(se) %in% IDENTITY_EXCLUDE]

# samples need age and sex
meta <- as.data.frame(colData(se))
se   <- se[, complete.cases(meta[, c("phenotype_clean", DA_COVARIATES), drop = FALSE])]

# targets need enough measured samples to be modeled
n_measured <- rowSums(!is.na(assay(se, "npq")))
se <- se[n_measured >= MIN_SAMPLES_PER_TARGET, ]

# targets not modeled (APOE4 is a binary readout)
se <- se[!rownames(se) %in% EXCLUDE_FROM_DA, ]

colData(se)$phenotype_clean <- factor(colData(se)$phenotype_clean, levels = c("Control", "PD"))
colData(se)$sex_clean       <- factor(colData(se)$sex_clean)
colData(se)$PlateID         <- droplevels(factor(colData(se)$PlateID))

meta <- as.data.frame(colData(se))
stopifnot(!any(duplicated(meta$DONOR_ID)))

message("Samples: ", ncol(se), " (PD ", sum(meta$phenotype_clean == "PD"),
        ", Control ", sum(meta$phenotype_clean == "Control"), ") | targets: ", nrow(se))

# plates that hold only one phenotype cannot inform a plate-adjusted comparison
plate_tab    <- table(meta$PlateID, meta$phenotype_clean)
single_pheno <- rowSums(plate_tab > 0) < 2
message("Plates: ", nrow(plate_tab), " | with only one phenotype: ", sum(single_pheno))
if (any(single_pheno)) print(plate_tab[single_pheno, , drop = FALSE])


# --- PCA outliers -------------------------------------------------------------
# An outlier is a sample whose distance from the center of PCs 1 to 5 is more
# than OUTLIER_SD_THRESHOLD SDs (4) above the mean distance. Outliers stay in the
# main model. A second fit without them is reported alongside.
pca         <- prcomp(t(assay(se, "npq")), scale. = TRUE, center = TRUE)
pct_var     <- 100 * pca$sdev^2 / sum(pca$sdev^2)
distances   <- sqrt(rowSums(pca$x[, 1:5]^2))
dist_cutoff <- mean(distances) + OUTLIER_SD_THRESHOLD * sd(distances)
outliers    <- names(distances)[distances > dist_cutoff]
message("PCA outliers: ", length(outliers), " of ", length(distances))

if (length(outliers) > 0) {
  write.csv(data.frame(SampleName = outliers,
                       distance   = round(distances[outliers], 3),
                       threshold  = round(dist_cutoff, 3)),
            file.path(RESULTS_03_DIR, "outliers_Neuro220.csv"), row.names = FALSE)
}

pheno      <- meta$phenotype_clean[match(names(distances), meta$SampleName)]
point_cols <- ifelse(pheno == "PD", "steelblue", "tomato")
point_cols[distances > dist_cutoff] <- "black"

png(file.path(RESULTS_03_DIR, "pca_outliers_Neuro220.png"),
    width = 10, height = 8, units = "in", res = 300)
plot(pca$x[, 1], pca$x[, 2], col = point_cols, pch = 16, cex = 1.2,
     xlab = paste0("PC1 (", round(pct_var[1], 1), "%)"),
     ylab = paste0("PC2 (", round(pct_var[2], 1), "%)"),
     main = "PCA Outlier Detection - Neuro220",
     sub  = paste0("Outliers (black) = >", OUTLIER_SD_THRESHOLD,
                   " SD beyond the mean distance from centroid (PCs 1-5)"))
legend("topright", legend = c("PD", "Control", "Outlier"),
       col = c("steelblue", "tomato", "black"), pch = 16)
dev.off()


# --- Main model and sensitivity fits ------------------------------------------
results <- fit_da(se)

# genomic inflation factor, reported only
p_ok   <- results$P.Value[!is.na(results$P.Value) & results$P.Value > 0]
lambda <- median(qchisq(1 - p_ok, 1)) / qchisq(0.5, 1)
message("Lambda: ", round(lambda, 3))

# fit again without samples that have a SampleQC warning
warned  <- colnames(se)[colData(se)$sample_qc_flag %in% TRUE]
sens_qc <- NULL
if (length(warned) > 0 && length(warned) < ncol(se) - 20) {
  sens_qc <- fit_da(se[, !colnames(se) %in% warned]) %>%
    select(Target, logFC_noQCwarn = logFC, P_noQCwarn = P.Value)
  message("Sensitivity fit without ", length(warned), " samples with a SampleQC warning")
}

# fit again without the PCA outliers
sens_out <- NULL
if (length(outliers) > 0) {
  sens_out <- fit_da(se[, !colnames(se) %in% outliers]) %>%
    select(Target, logFC_noOutlier = logFC, P_noOutlier = P.Value)
  message("Sensitivity fit without ", length(outliers), " PCA outliers")
}


# --- Add flags to the results -------------------------------------------------
# percent of samples with a non-zero value, by phenotype
expr  <- assay(se, "npq")
is_pd <- colData(se)$phenotype_clean == "PD"
nonzero <- tibble(Target           = rownames(expr),
                  pct_nonzero_pd   = round(100 * rowMeans(expr[, is_pd]  > 0), 1),
                  pct_nonzero_ctrl = round(100 * rowMeans(expr[, !is_pd] > 0), 1))

# target detectability from script 01
target_qc <- as.data.frame(rowData(se)) %>%
  select(Target, category, detectability, zero_prop, low_detect_flag)

results <- results %>%
  left_join(nonzero, by = "Target") %>%
  mutate(panel      = "Neuro220",
         bonferroni = p.adjust(P.Value, method = "bonferroni"),
         in_meta6   = Target %in% meta6_genes,
         direction  = case_when(adj.P.Val < FDR_THRESHOLD & logFC > 0 ~ "Up in PD",
                                adj.P.Val < FDR_THRESHOLD & logFC < 0 ~ "Down in PD",
                                TRUE ~ "Not significant")) %>%
  left_join(target_qc, by = "Target")

if (!is.null(sens_qc))  results <- results %>% left_join(sens_qc,  by = "Target")
if (!is.null(sens_out)) results <- results %>% left_join(sens_out, by = "Target")

# Alamar Neuro220 data sheet flags (lists are in the config)
results <- results %>%
  mutate(vendor_high_cv      = Target %in% VENDOR_HIGH_CV_PLASMA$Neuro220,
         vendor_low_detect   = Target %in% VENDOR_LOW_DETECT$Neuro220,
         cross_reactive      = Target %in% names(CROSS_REACTIVE_TARGETS$Neuro220),
         xr_partner_on_panel = Target %in% XR_PARTNER_ON_PANEL$Neuro220,
         hemolysis_sensitive = Target %in% names(VENDOR_HEMOLYSIS_SENSITIVE$Neuro220))

# Targets detectable in fewer than 50% of samples are modeled but not reported.
# High-abundance targets have no LOD and are always reportable.
results <- results %>%
  mutate(reportable = category == "high_abundance" |
           (!is.na(detectability) & detectability >= REPORT_MIN_DETECT))

# SC inter-plate CV and largest plate drift from script 02b matched by target name
sc_cv <- read.csv(SC_DRIFT_FILE) %>%
  select(Target, sc_inter_cv = inter_cv, sc_max_drift = max_abs_drift)

# target names in the SC file must match this cohort's target names
unmatched_sc <- setdiff(sc_cv$Target[!is.na(sc_cv$sc_inter_cv)], all_targets)
if (length(unmatched_sc) > 0) message("Check: SC targets not found in this cohort: ", 
paste(unmatched_sc, collapse = ", "))

results <- results %>% left_join(sc_cv, by = "Target")
message("Targets with no SC CV: ", sum(is.na(results$sc_inter_cv)))

# robust = significant in the main model and nominally significant (p < 0.05)
# in each sensitivity fit that was run. reportable = detectable in at least 50%
# of samples, or a high-abundance target (those have no LOD).
results$robust <- results$adj.P.Val < FDR_THRESHOLD
if ("P_noQCwarn" %in% names(results))  results$robust <- results$robust & results$P_noQCwarn < 0.05
if ("P_noOutlier" %in% names(results)) results$robust <- results$robust & results$P_noOutlier < 0.05

message("Significant at FDR < ", FDR_THRESHOLD, ": ", sum(results$adj.P.Val < FDR_THRESHOLD),
        " | reportable: ", sum(results$adj.P.Val < FDR_THRESHOLD & results$reportable, na.rm = TRUE),
        " | robust: ", sum(results$robust, na.rm = TRUE))


# --- Save results -------------------------------------------------------------
write.csv(results, file.path(RESULTS_03_DIR, "DA_results_all_Neuro220.csv"), row.names = FALSE)

write.csv(results %>% filter(adj.P.Val < FDR_THRESHOLD),
          file.path(RESULTS_03_DIR, "DA_significant_Neuro220.csv"), row.names = FALSE)

write.csv(results %>% filter(in_meta6) %>% arrange(adj.P.Val),
          file.path(RESULTS_03_DIR, "DA_meta6_Neuro220.csv"), row.names = FALSE)


# --- Volcano plot -------------------------------------------------------------
# points are colored by nominal p < 0.05 and the dashed line marks FDR < 0.05
volcano <- results %>%
  mutate(direction_nominal = case_when(P.Value < 0.05 & logFC > 0 ~ "Up in PD",
                                       P.Value < 0.05 & logFC < 0 ~ "Down in PD",
                                       TRUE ~ "Not significant"))

fdr_p    <- volcano$P.Value[volcano$adj.P.Val < FDR_THRESHOLD]
fdr_line <- if (length(fdr_p) > 0) -log10(max(fdr_p)) else NA

top_targets <- volcano %>% filter(adj.P.Val < FDR_THRESHOLD) %>%
  arrange(P.Value) %>% head(15) %>% pull(Target)
to_label <- volcano %>% filter(Target %in% top_targets | (in_meta6 & P.Value < 0.05))

p <- ggplot(volcano, aes(logFC, -log10(P.Value), color = direction_nominal)) +
  geom_point(alpha = 0.6, size = 2.5) +
  geom_point(data = filter(volcano, low_detect_flag),
             shape = 1, size = 4, color = "grey30", stroke = 0.6) +
  geom_point(data = filter(volcano, in_meta6),
             shape = 21, fill = "orange", color = "black", size = 3.5) +
  geom_text_repel(data = to_label, aes(label = Target), color = "black",
                  size = 3, max.overlaps = 30, box.padding = 0.5, show.legend = FALSE) +
  scale_color_manual(values = c("Up in PD" = "tomato", "Down in PD" = "steelblue",
                                "Not significant" = "gray80")) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray40") +
  labs(title = paste0("Neuro220: PD vs Control (", COHORT, ")"),
       subtitle = paste0("Orange = META6 | grey ring = <", DET_THRESH * 100,
                         "% detectable | dotted = p=0.05",
                         if (!is.na(fdr_line)) paste0(" | dashed = FDR<", FDR_THRESHOLD) else ""),
       x = "log2 Fold Change (PD vs Control)", y = "-log10(p-value)",
       color = "Direction (nominal p<0.05)") +
  theme_bw()

if (!is.na(fdr_line)) {
  p <- p + geom_hline(yintercept = fdr_line, linetype = "dashed", color = "gray20", linewidth = 0.7)
}

ggsave(file.path(RESULTS_03_DIR, "volcano_Neuro220.png"), p, width = 10, height = 8, units = "in")


# --- Summary ------------------------------------------------------------------
sig <- results$adj.P.Val < FDR_THRESHOLD

summary_df <- data.frame(
  panel                = "Neuro220",
  n_samples            = ncol(se),
  n_tested             = nrow(results),
  n_sig                = sum(sig),
  n_up                 = sum(results$direction == "Up in PD"),
  n_down               = sum(results$direction == "Down in PD"),
  n_sig_robust         = sum(results$robust, na.rm = TRUE),
  n_sig_lowdetect      = sum(sig & results$low_detect_flag, na.rm = TRUE),
  n_meta6_total        = sum(results$in_meta6),
  n_meta6_sig          = sum(results$in_meta6 & sig),
  n_bonf               = sum(results$bonferroni < 0.05),
  lambda               = round(lambda, 3),
  n_sig_lowdetect_std  = sum(sig & results$low_detect_flag & results$category == "standard", na.rm = TRUE),
  n_sig_lowdetect_rare = sum(sig & results$low_detect_flag & results$category == "rare_case", na.rm = TRUE),
  n_sig_sc_cv_over15   = sum(sig & results$sc_inter_cv > 15, na.rm = TRUE),
  n_sig_vendor_high_cv = sum(sig & results$vendor_high_cv, na.rm = TRUE),
  n_sig_reportable     = sum(sig & results$reportable, na.rm = TRUE),
  plate_correction     = PLATE_CORRECTION
)

write.csv(summary_df, file.path(RESULTS_03_DIR, "differential_abundance_summary.csv"),
          row.names = FALSE)
print(summary_df)