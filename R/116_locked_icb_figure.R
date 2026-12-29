# ============================================================
# 116_locked_icb_figure.R
# R-only figure for the locked-signature ICB reanalysis (final Figure S3b).
#   (A) GSE135222: PFS by median split of the locked score
#   (B) GSE91061 : locked score by response
#   (C) GSE243013: patient-level pseudo-bulk locked score by response
# All statistics shown in the panel captions are read or recomputed from the
# CSV outputs of 114_locked_icb_bulk.R and 115_locked_icb_gse243013.R.
# Inputs:  results/tables/icb_locked_gse135222_survival.csv
#          results/tables/icb_locked_gse135222_fixed.csv
#          results/tables/icb_locked_gse91061_response.csv
#          results/tables/icb_locked_gse91061_fixed.csv
#          results/tables/icb_locked_gse243013_patient_scores.csv
#          results/tables/icb_locked_gse243013_results.csv
# Output:  results/figures/FigureS3b.pdf + FigureS3b.png (written directly;
#          this figure is not assembled by figures/build_final_figures.py)
# Dependencies: ggplot2, survival, survminer, patchwork
# Run from the repository root after 114 and 115.
# ============================================================
suppressPackageStartupMessages({ library(ggplot2); library(survival); library(survminer); library(patchwork) })
base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

# ---------- (A) GSE135222: locked score and PFS ----------
df1 <- read.csv(file.path(tab_dir, "icb_locked_gse135222_survival.csv"), stringsAsFactors = FALSE)
res1 <- read.csv(file.path(tab_dir, "icb_locked_gse135222_fixed.csv"), stringsAsFactors = FALSE)
df1$group <- factor(ifelse(df1$fixed > median(df1$fixed), "High", "Low"), levels = c("Low", "High"))
fit1 <- survfit(Surv(time, event) ~ group, data = df1)
lr1 <- survdiff(Surv(time, event) ~ group, data = df1)$pvalue
hr1 <- exp(unname(coef(coxph(Surv(time, event) ~ group, data = df1))))
pA <- ggsurvplot(fit1, data = df1, pval = FALSE, risk.table = FALSE, censor = TRUE, censor.size = 2.8, size = 0.55,
                 palette = c("#2980B9", "#C0392B"), xlab = "PFS (days)", ylab = "Progression-free survival",
                 legend.title = "Locked score", legend.labs = c("Low", "High"), legend = c(0.85, 0.85),
                 ggtheme = theme_classic(base_size = 10), break.time.by = 100)
pA$plot <- pA$plot + labs(title = "(A) GSE135222 (NSCLC, PFS)",
                          caption = sprintf("Continuous HR/unit = %.2f, P = %.3f, C = %.3f\nMedian-split HR = %.3f, log-rank P = %.3f",
                                            res1$HR_unit, res1$P, res1$Cindex, hr1, lr1)) +
  theme(plot.title = element_text(size = 10, face = "bold"), plot.caption = element_text(size = 7.5, hjust = 0))

# ---------- (B) GSE91061: locked score and response ----------
df2 <- read.csv(file.path(tab_dir, "icb_locked_gse91061_response.csv"), stringsAsFactors = FALSE)
res2 <- read.csv(file.path(tab_dir, "icb_locked_gse91061_fixed.csv"), stringsAsFactors = FALSE)
df2$response <- factor(df2$response, levels = c("Non-responder", "Responder"))
pB <- ggplot(df2, aes(x = response, y = fixed, fill = response)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.5, color = "grey25") +
  scale_fill_manual(values = c("Non-responder" = "#C0392B", "Responder" = "#2980B9")) +
  labs(title = "(B) GSE91061 (melanoma, response)", x = NULL, y = "Locked signature score",
       caption = sprintf("AUC = %.3f; Wilcoxon P = %.3f\n(locked TCGA scale)",
                         res2$AUC_high_to_nonresponder, res2$P)) +
  theme(legend.position = "none", plot.title = element_text(size = 10, face = "bold"), plot.caption = element_text(size = 7.5, hjust = 0))

# ---------- (C) GSE243013: patient-level pseudo-bulk locked score ----------
df3 <- read.csv(file.path(tab_dir, "icb_locked_gse243013_patient_scores.csv"), stringsAsFactors = FALSE)
res3 <- read.csv(file.path(tab_dir, "icb_locked_gse243013_results.csv"), stringsAsFactors = FALSE)
r3_all <- res3[res3$version == "fixed_TCGA_scale" & res3$analysis == "all61", , drop = FALSE]
r3_ex3 <- res3[res3$version == "fixed_TCGA_scale" & res3$analysis == "exclude3", , drop = FALSE]
stopifnot(nrow(r3_all) == 1L, nrow(r3_ex3) == 1L)
df3$response <- factor(df3$response, levels = c("non-MPR", "MPR/pCR"))
pC <- ggplot(df3, aes(x = response, y = fixed, fill = response)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.2, alpha = 0.5, color = "grey25") +
  scale_fill_manual(values = c("non-MPR" = "#C0392B", "MPR/pCR" = "#2980B9")) +
  labs(title = "(C) GSE243013 (LUAD, response)", x = NULL, y = "Locked pseudo-bulk score",
       caption = sprintf("Locked pseudo-bulk: AUC = %.3f; P = %.3f\nExcl. 3 without confirmed anti-PD-1: AUC = %.3f, P = %.3f",
                         r3_all$AUC_high_to_nonMPR, r3_all$P,
                         r3_ex3$AUC_high_to_nonMPR, r3_ex3$P)) +
  theme(legend.position = "none", plot.title = element_text(size = 10, face = "bold"), plot.caption = element_text(size = 7.5, hjust = 0))

# ---------- assemble and save ----------
p <- pA$plot / (pB | pC) + plot_layout(heights = c(1.15, 1))
ggsave(file.path(fig_dir, "FigureS3b.pdf"), p, width = 180, height = 140, units = "mm", device = cairo_pdf)
ggsave(file.path(fig_dir, "FigureS3b.png"), p, width = 180, height = 140, units = "mm", dpi = 300)
cat("saved figure\n")
