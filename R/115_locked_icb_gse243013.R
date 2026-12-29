# ============================================================
# 115_locked_icb_gse243013.R
# Patient-level pseudo-bulk application of the locked seven-program signature
# to GSE243013 (61 patients, neoadjuvant ICB cohort).
#   - pseudo-bulk program score per patient: mean normalized expression of the
#     program's top-50 genes, genes z-scored across patients, then averaged;
#   - the same TCGA training means/SDs and LASSO coefficients as in 114 are used
#     (cohort-internal program scores and the original patient-level NMF usage
#     score are retained as sensitivity analyses).
# Inputs:  GSE243013_LUAD_TAM_clustered.rds (annotated TAM Seurat object at repo root)
#          program_score_per_patient.rds (61 x 10 patient-level NMF usage)
#          program_genes_top50.csv
#          results/rds/signature_results.rds
# Outputs: results/tables/icb_locked_gse243013_patient_scores.csv
#          results/tables/icb_locked_gse243013_results.csv
# Figure:  116_locked_icb_figure.R (Figure S3b)
# Dependencies: Seurat, survival (only the latter is attached for consistency;
#               the tests are Wilcoxon/AUC)
# Run from the repository root after the GSE243013 objects are in place.
# ============================================================
suppressPackageStartupMessages({ library(Seurat); library(survival) })
base    <- "."
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
rds_dir <- file.path(res_dir, "rds")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

sig  <- readRDS(file.path(rds_dir, "signature_results.rds"))
prog_df <- read.csv(file.path(base, "program_genes_top50.csv"), stringsAsFactors = FALSE, check.names = FALSE)
coefs <- sig$coef[names(sig$coef) %in% sig$sel]; mu <- sig$tr_mean[names(coefs)]; sdv <- sig$tr_sd[names(coefs)]
cat("selected:", paste(names(coefs), collapse = ","), "\n")
so <- readRDS(file.path(base, "GSE243013_LUAD_TAM_clustered.rds"))
meta <- so@meta.data
cat("cells", ncol(so), "patients", length(unique(meta$sampleID)), "\n")
progs <- paste0("P", 2:10)
genes <- unique(unlist(lapply(progs, function(p) prog_df[[p]])))
genes <- genes[!is.na(genes) & genes != ""]
genes <- intersect(genes, rownames(so))
cat("genes used:", length(genes), "\n")
mat <- GetAssayData(so, assay = "RNA", layer = "data")[genes, , drop = FALSE]
cat("matrix", paste(dim(mat), collapse = "x"), "\n")
groups <- factor(meta$sampleID)
tmat <- as.matrix(t(mat))
agg <- rowsum(tmat, group = groups, reorder = TRUE)
n <- as.numeric(table(groups)[rownames(agg)])
agg <- agg / n
cat("pseudo-bulk", paste(dim(agg), collapse = "x"), "\n")
score_program <- function(mat_pat, genes) {
  g <- intersect(genes, colnames(mat_pat))
  if (length(g) < 3) return(rep(NA_real_, nrow(mat_pat)))
  z <- scale(mat_pat[, g, drop = FALSE])
  rowMeans(z, na.rm = TRUE)
}
ps <- sapply(progs, function(p) score_program(agg, prog_df[[p]])); rownames(ps) <- rownames(agg)
# locked TCGA scale
progs_sel <- names(coefs)
zfix <- sweep(sweep(ps[, progs_sel, drop = FALSE], 2, mu[progs_sel], "-"), 2, sdv[progs_sel], "/")
risk_fixed <- as.numeric(zfix %*% coefs[progs_sel]); names(risk_fixed) <- rownames(ps)
# cohort-internal program score (sensitivity)
zint <- scale(ps[, progs_sel, drop = FALSE])
risk_internal <- as.numeric(zint %*% coefs[progs_sel]); names(risk_internal) <- rownames(ps)
# original patient-level NMF usage score (sensitivity; as in 31)
psp <- as.data.frame(readRDS(file.path(base, "program_score_per_patient.rds")))
nmf <- rep(0, nrow(psp)); names(nmf) <- rownames(psp)
for (i in seq_along(coefs)) { pp <- names(coefs)[i]; if (!pp %in% colnames(psp)) next; z <- scale(psp[, pp])[, 1]; z[is.na(z)] <- 0; nmf <- nmf + coefs[i] * z }
# patient metadata
pat <- meta[!duplicated(meta$sampleID), c("sampleID", "pathological_response", "anti-PD1_therapy")]
rownames(pat) <- pat$sampleID
common <- Reduce(intersect, list(names(risk_fixed), names(risk_internal), names(nmf), rownames(pat)))
pat <- pat[common, , drop = FALSE]
pat$response <- factor(ifelse(pat$pathological_response %in% c("MPR", "pCR"), "MPR/pCR", "non-MPR"), levels = c("non-MPR", "MPR/pCR"))
df <- data.frame(sampleID = common, response = pat$response, antiPD1 = pat[["anti-PD1_therapy"]], fixed = risk_fixed[common], internal = risk_internal[common], nmf = nmf[common], stringsAsFactors = FALSE)
run_test <- function(s, r) {
  w <- wilcox.test(s ~ r)
  a <- s[r == "non-MPR"]; b <- s[r == "MPR/pCR"]
  auc_nr <- mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))
  data.frame(N = length(s), n_nonMPR = length(a), n_MPRpCR = length(b), AUC_high_to_nonMPR = round(auc_nr, 3), P = signif(w$p.value, 3), median_nonMPR = round(median(a), 3), median_MPRpCR = round(median(b), 3), mean_nonMPR = round(mean(a), 3), mean_MPRpCR = round(mean(b), 3))
}
cat("\nALL 61:\n")
res_fixed <- run_test(df$fixed, df$response); res_internal <- run_test(df$internal, df$response); res_nmf <- run_test(df$nmf, df$response)
cat("fixed:\n"); print(res_fixed); cat("internal (pseudo-bulk, cohort z):\n"); print(res_internal); cat("original NMF usage:\n"); print(res_nmf)
bad <- df$antiPD1 %in% c("No", "unknowm")   # raw annotation values: "No" and the misspelled "unknowm"
cat("\nSensitivity excluding", sum(bad), "patients:\n")
cat("fixed:\n"); print(run_test(df$fixed[!bad], df$response[!bad])); cat("internal:\n"); print(run_test(df$internal[!bad], df$response[!bad])); cat("original NMF:\n"); print(run_test(df$nmf[!bad], df$response[!bad]))
cat("\nSpearman correlations:\n"); print(round(cor(df[, c("fixed", "internal", "nmf")], method = "spearman"), 3))
write.csv(df, file.path(tab_dir, "icb_locked_gse243013_patient_scores.csv"), row.names = FALSE)
res <- rbind(cbind(version = "fixed_TCGA_scale", analysis = "all61", res_fixed), cbind(version = "cohort_internal_pseudobulk", analysis = "all61", res_internal), cbind(version = "original_NMF_usage", analysis = "all61", res_nmf),
             cbind(version = "fixed_TCGA_scale", analysis = "exclude3", run_test(df$fixed[!bad], df$response[!bad])), cbind(version = "cohort_internal_pseudobulk", analysis = "exclude3", run_test(df$internal[!bad], df$response[!bad])), cbind(version = "original_NMF_usage", analysis = "exclude3", run_test(df$nmf[!bad], df$response[!bad])))
write.csv(res, file.path(tab_dir, "icb_locked_gse243013_results.csv"), row.names = FALSE)
cat("\nSaved patient scores and results to", tab_dir, "\n")
