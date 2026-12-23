# --- 06a_meta.R ---------------------------------------------------------------

# Project: GP2 NULISA plasma proteomics (Neuro220), PD vs control meta-analysis

# Meta-analysis of the per-cohort results, one target at a time. The cohort
# estimates (logFC = PD minus control with its standard error) are pooled with
# a random-effects model (metafor::rma, REML). A fixed-effect estimate and a
# leave-one-cohort-out check are saved alongside. Cohorts are set by
# META_COHORTS and the input table by META_INPUT in the config.

# Last updated: December 16, 2026


# --- Setup --------------------------------------------------------------------
library(tidyverse)
library(metafor)
library(ggrepel)

source("00_config.R")

# the output folder keeps its original name, "06a_meta_..."
META_DIR <- file.path(PROJECT_DIR, paste0("06a_meta_", META_INPUT))
dir.create(META_DIR, showWarnings = FALSE, recursive = TRUE)


# --- Load the combined table from script 05 -----------------------------------
da_all <- read.csv(file.path(PROJECT_DIR, paste0("DA_all_cohorts_combined_", META_INPUT, ".csv")),
                   stringsAsFactors = FALSE)

missing <- setdiff(META_COHORTS, unique(da_all$cohort_label))
if (length(missing) > 0) stop("Cohort(s) not in the combined table: ", paste(missing, collapse = ", "))

da <- da_all %>% filter(cohort_label %in% META_COHORTS)

# every row needs an estimate and a standard error
unusable <- is.na(da$logFC) | is.na(da$SE) | da$SE <= 0
message("Rows without a usable estimate (dropped): ", sum(unusable))
da <- da[!unusable, ]

# one row per target and cohort
if (any(duplicated(da[, c("Target", "cohort_label")]))) {
  stop("A target appears more than once in a cohort")
}

# the QC flags must be complete, or a missing flag would count as "not flagged"
flags <- c("low_detect_flag", "vendor_high_cv", "zero_imbalance_flag", "hemolysis_sensitive", "reportable")
stopifnot(!anyNA(da[, flags]))

message("Input: ", META_INPUT, " | cohorts: ", paste(META_COHORTS, collapse = ", "),
        " | targets: ", n_distinct(da$Target))


# --- Meta-analysis for one target ---------------------------------------------
meta_one <- function(d) {
  fit    <- rma(yi = d$logFC, sei = d$SE, method = "REML")   # random effects
  fit_fe <- rma(yi = d$logFC, sei = d$SE, method = "FE")     # fixed effect
  pooled <- as.numeric(fit$b)
  loo    <- leave1out(fit)

  tibble(k        = nrow(d),              
         logFC    = pooled,
         ci_lb    = fit$ci.lb,
         ci_ub    = fit$ci.ub,
         P_z      = fit$pval,
         I2       = fit$I2,
         tau2     = fit$tau2,
         tau      = sqrt(fit$tau2),
         Q        = fit$QE,
         Q_df     = fit$k - 1,
         P_Q      = fit$QEp,
         logFC_FE = as.numeric(fit_fe$b),
         P_FE     = fit_fe$pval,
         # TRUE if the pooled direction stays the same whno mattter which cohort is left out
         loo_same_sign = all(sign(loo$estimate) == sign(pooled)),
         n_up     = sum(d$logFC > 0),
         n_down   = sum(d$logFC < 0))
}


# --- Run every target ---------------------------------------------------------
# pct_change converts the log2 difference to a percent difference.
# large_effect uses LOGFC_THRESHOLD from the config (our choice).
meta <- da %>%
  group_by(Target) %>%
  group_modify(~ meta_one(.x)) %>%
  ungroup() %>%
  mutate(FDR_z        = p.adjust(P_z,  method = "BH"),
         FDR_FE       = p.adjust(P_FE, method = "BH"),
         pct_change   = round((2^logFC - 1) * 100, 1),
         large_effect = abs(logFC) >= LOGFC_THRESHOLD,
         direction = case_when(FDR_z < FDR_THRESHOLD & logFC > 0 ~ "Up in PD",
                               FDR_z < FDR_THRESHOLD & logFC < 0 ~ "Down in PD",
                               TRUE ~ "Not significant")) %>%
  arrange(P_z)

# QC flags across cohorts: flagged in any cohort and reportable in all of them
qc_flags <- da %>%
  group_by(Target) %>%
  summarise(any_low_detect     = any(low_detect_flag),
            any_vendor_high_cv = any(vendor_high_cv),
            any_zero_imbalance = any(zero_imbalance_flag),
            any_hemolysis      = any(hemolysis_sensitive),
            reportable_all     = all(reportable),
            .groups = "drop")

meta <- meta %>% left_join(qc_flags, by = "Target") %>% mutate(meta_input = META_INPUT)
stopifnot(!any(duplicated(meta$Target)))

write.csv(meta, file.path(META_DIR, paste0("meta_results_", META_INPUT, ".csv")), row.names = FALSE)

message("Targets in fewer than ", length(META_COHORTS), " cohorts: ", sum(meta$k < length(META_COHORTS)))
message("FDR < ", FDR_THRESHOLD, " | random effects: ", sum(meta$FDR_z < FDR_THRESHOLD),
        " | fixed effect: ", sum(meta$FDR_FE < FDR_THRESHOLD),
        " | median I2: ", round(median(meta$I2), 1))
message("Random-effects hits that keep their direction when any one cohort is left out: ",
        sum(meta$FDR_z < FDR_THRESHOLD & meta$loo_same_sign))


# --- Figures ------------------------------------------------------------------
# forest plots for up to 12 significant, reportable targets
top <- meta %>% filter(FDR_z < FDR_THRESHOLD, reportable_all) %>% head(12) %>% pull(Target)

png(file.path(META_DIR, paste0("forest_top_hits_", META_INPUT, ".png")),
    width = 14, height = 10, units = "in", res = 200)
par(mfrow = c(3, 4), mar = c(4, 4, 3, 1))
for (tg in top) {
  d   <- da %>% filter(Target == tg)
  fit <- rma(yi = d$logFC, sei = d$SE, method = "REML")
  forest(fit, slab = d$cohort_label, xlab = "log2FC (PD vs Control)", main = tg, cex = 0.9)
}
dev.off()

# volcano plot of the pooled estimates
p_vol <- ggplot(meta, aes(logFC, -log10(P_z), color = direction)) +
  geom_point(alpha = 0.7, size = 2.2) +
  geom_point(data = filter(meta, I2 > 50), shape = 1, size = 4, color = "grey30") +
  geom_text_repel(data = filter(meta, FDR_z < FDR_THRESHOLD, reportable_all) %>% head(20),
                  aes(label = Target), color = "black", size = 3, max.overlaps = 30) +
  scale_color_manual(values = c("Up in PD" = "tomato", "Down in PD" = "steelblue",
                                "Not significant" = "grey80")) +
  labs(title = paste0("Meta-analysis (", META_INPUT, "): PD vs Control, ", length(META_COHORTS), " cohorts"),
       subtitle = "random effects; grey ring = I2 > 50%",
       x = "log2 fold change (PD vs Control)", y = "-log10(p)") +
  geom_vline(xintercept = c(-LOGFC_THRESHOLD, LOGFC_THRESHOLD), linetype = "dashed", color = "grey50") +
  theme_bw()
ggsave(file.path(META_DIR, paste0("volcano_meta_", META_INPUT, ".png")), p_vol,
       width = 9, height = 7, dpi = 150)

# per-cohort log2FC for the 10 reportable targets with the lowest p
top10 <- meta %>% filter(reportable_all) %>% arrange(P_z) %>% head(10) %>% pull(Target)
hm <- da %>% filter(Target %in% top10) %>%
  mutate(Target = factor(Target, levels = rev(top10)),
         sig_in_cohort = adj.P.Val < FDR_THRESHOLD)

p_hm <- ggplot(hm, aes(cohort_label, Target, fill = logFC)) +
  geom_tile() +
  geom_point(data = filter(hm, sig_in_cohort), shape = 8, size = 1.5) +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "tomato", midpoint = 0, name = "log2FC") +
  labs(title = "10 lowest-p reportable targets: per-cohort log2FC (* = FDR < 0.05 in that cohort)",
       x = NULL, y = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(META_DIR, paste0("heatmap_meta_top10_", META_INPUT, ".png")), p_hm,
       width = 8, height = max(4, 0.25 * length(top10) + 2), dpi = 150)