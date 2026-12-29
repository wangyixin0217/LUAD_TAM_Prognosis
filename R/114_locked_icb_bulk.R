# ============================================================
# 114_locked_icb_bulk.R
# Apply the locked seven-program signature to external ICB cohorts.
#   GSE135222 (NSCLC, anti-PD-1/PD-L1): PFS -> Cox + median-split log-rank
#   GSE91061  (melanoma, anti-PD-1, pre-treatment): response -> Wilcoxon/AUC
# Signature score = sum(beta_program * program score). Each program score is the
# mean z-scored expression of its top-50 genes, and the program z-scores use the
# locked TCGA training mean/SD (no cohort re-standardization). Cohort-internal
# z-scored program scores are retained as a sensitivity analysis.
# Inputs:  program_genes_top50.csv
#          results/rds/signature_results.rds
#          GSE135222/, GSE91061/ (raw GEO files; see DATA.md)
# Outputs: results/tables/icb_locked_gse135222_fixed.csv
#          results/tables/icb_locked_gse135222_internal.csv
#          results/tables/icb_locked_gse91061_fixed.csv
#          results/tables/icb_locked_gse91061_internal.csv
#          results/tables/icb_locked_gse135222_survival.csv
#          results/tables/icb_locked_gse91061_response.csv
#          results/rds/icb_locked_bulk_scores.rds
# Figure:  116_locked_icb_figure.R (Figure S3b)
# Dependencies: org.Hs.eg.db, AnnotationDbi, survival
# Run from the repository root (about 1-2 minutes).
# ============================================================
suppressPackageStartupMessages({
  library(org.Hs.eg.db); library(AnnotationDbi); library(survival)
})

base    <- "."
res_dir <- file.path(base, "results")
tab_dir <- file.path(res_dir, "tables")
rds_dir <- file.path(res_dir, "rds")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rds_dir, recursive = TRUE, showWarnings = FALSE)

sig  <- readRDS(file.path(rds_dir, "signature_results.rds"))
prog_df <- read.csv(file.path(base, "program_genes_top50.csv"), stringsAsFactors = FALSE, check.names = FALSE)
coefs <- sig$coef[names(sig$coef) %in% sig$sel]
mu <- sig$tr_mean[names(coefs)]; sdv <- sig$tr_sd[names(coefs)]

fixed_of <- function(ps, coefs, mu, sdv) {
  progs <- names(coefs)
  z <- sweep(sweep(ps[, progs, drop = FALSE], 2, mu[progs], "-"), 2, sdv[progs], "/")
  as.numeric(z %*% coefs[progs])
}
internal_of <- function(ps, coefs) {
  progs <- names(coefs)
  z <- scale(ps[, progs, drop = FALSE])
  as.numeric(z %*% coefs[progs])
}
collapse_mean <- function(mat, group) {
  mat <- as.matrix(mat); g <- as.character(group)
  keep <- !is.na(g); mat <- mat[keep, , drop = FALSE]; g <- g[keep]
  gf <- factor(g); s <- rowsum(mat, gf, reorder = TRUE)
  n <- as.vector(table(gf)[rownames(s)]); s / n
}
read_series_matrix <- function(path) {
  con <- gzfile(path, "rt"); L <- readLines(con, warn = FALSE); close(con)
  L <- L[grepl("^!Sample_", L)]
  parts <- strsplit(L, "\t", fixed = TRUE)
  tag <- vapply(parts, function(p) p[1], character(1))
  ga <- parts[[which(tag == "!Sample_geo_accession")[1]]][-1]
  out <- data.frame(geo_accession = gsub('"', '', ga), stringsAsFactors = FALSE)
  ti <- which(tag == "!Sample_title")[1]
  if (length(ti)) out$title <- gsub('"', '', parts[[ti]][-1])
  for (i in which(tag == "!Sample_characteristics_ch1")) {
    v <- parts[[i]][-1]; v <- gsub('^"|"$', '', v)
    nm <- sub(":.*$", "", v[1]); out[[nm]] <- sub("^[^:]*:\\s*", "", v)
  }
  out
}
score_program <- function(mat_sym, genes) {
  g <- intersect(genes, rownames(mat_sym))
  if (length(g) < 3) return(rep(NA_real_, ncol(mat_sym)))
  z <- t(scale(t(mat_sym[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}
cat("selected:", paste(names(coefs), collapse = ","), "\n")
cat("TCGA tr_sd:", paste(round(sdv, 4), collapse = ","), "\n")

# ---------- GSE135222 ----------
dir1 <- file.path(base, "GSE135222")
exp1 <- read.delim(gzfile(file.path(dir1, "GSE135222_GEO_RNA-seq_omicslab_exp.tsv.gz")), row.names = 1, check.names = FALSE)
ens1 <- sub("\\..*$", "", rownames(exp1)); sym1 <- mapIds(org.Hs.eg.db, ens1, "SYMBOL", "ENSEMBL", multiVals = "first")
keep1 <- !is.na(sym1); mat1 <- log2(as.matrix(exp1[keep1, , drop = FALSE]) + 1); mat1 <- collapse_mean(mat1, sym1[keep1])
ps1 <- sapply(colnames(prog_df), function(p) score_program(mat1, prog_df[[p]])); rownames(ps1) <- colnames(mat1)
clin1 <- read_series_matrix(file.path(dir1, "GSE135222_series_matrix.txt.gz")); clin1$sample_key <- gsub(" ", "", clin1$title)
clin1$pfs <- as.numeric(clin1[["progression-free survival (pfs)"]]); clin1$pfs_time <- as.numeric(clin1[["pfs.time"]])
common1 <- intersect(colnames(mat1), clin1$sample_key); idx1 <- match(common1, clin1$sample_key)
cl1 <- clin1[idx1, ]; rownames(cl1) <- cl1$sample_key; cl1 <- cl1[common1, , drop = FALSE]
ps1c <- ps1[common1, , drop = FALSE]
sig1_fixed <- fixed_of(ps1c, coefs, mu, sdv); sig1_int <- internal_of(ps1c, coefs); names(sig1_fixed) <- common1; names(sig1_int) <- common1
ok1 <- !is.na(sig1_fixed) & !is.na(cl1$pfs_time) & !is.na(cl1$pfs) & cl1$pfs_time > 0
t1 <- cl1$pfs_time[ok1]; e1 <- cl1$pfs[ok1]
run_cox <- function(s) { fit <- coxph(Surv(t1, e1) ~ s); data.frame(N = length(s), events = sum(e1), HR_unit = round(exp(coef(fit)), 3), HR_per_SD = round(exp(coef(fit) * sd(s)), 3), P = signif(summary(fit)$coefficients[1, "Pr(>|z|)"], 3), Cindex = round(as.numeric(summary(fit)$concordance[1]), 3), SD_score = round(sd(s), 3)) }
res1_fixed <- run_cox(sig1_fixed[ok1]); res1_int <- run_cox(sig1_int[ok1])
cat("\nGSE135222 fixed:\n"); print(res1_fixed); cat("GSE135222 internal (original method):\n"); print(res1_int)
# median split for the locked (fixed) score
s1 <- sig1_fixed[ok1]; grp1 <- factor(ifelse(s1 > median(s1), "High", "Low"), levels = c("Low", "High"))
lr1 <- survdiff(Surv(t1, e1) ~ grp1)$pvalue; hr1b <- exp(coef(coxph(Surv(t1, e1) ~ grp1)))
cat("fixed median-split: logrank P", signif(lr1, 3), "HR", round(hr1b, 3), "\n")

# ---------- GSE91061 ----------
dir2 <- file.path(base, "GSE91061")
exp2 <- read.csv(gzfile(file.path(dir2, "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz")), row.names = 1, check.names = FALSE)
ent2 <- rownames(exp2); sym2 <- mapIds(org.Hs.eg.db, ent2, "SYMBOL", "ENTREZID", multiVals = "first")
keep2 <- !is.na(sym2); mat2 <- log2(as.matrix(exp2[keep2, , drop = FALSE]) + 1); mat2 <- collapse_mean(mat2, sym2[keep2])
ps2 <- sapply(colnames(prog_df), function(p) score_program(mat2, prog_df[[p]])); rownames(ps2) <- colnames(mat2)
clin2 <- read_series_matrix(file.path(dir2, "GSE91061_series_matrix.txt.gz")); clin2$response <- clin2[["response"]]; clin2$visit <- clin2[["visit (pre or on treatment)"]]
common2 <- intersect(colnames(mat2), clin2$title); idx2 <- match(common2, clin2$title)
cl2 <- clin2[idx2, ]; rownames(cl2) <- cl2$title; cl2 <- cl2[common2, , drop = FALSE]
ps2c <- ps2[common2, , drop = FALSE]
sig2_fixed <- fixed_of(ps2c, coefs, mu, sdv); sig2_int <- internal_of(ps2c, coefs); names(sig2_fixed) <- common2; names(sig2_int) <- common2
use2 <- cl2$visit == "Pre" & cl2$response %in% c("PRCR", "PD", "SD") & !is.na(sig2_fixed)
s2f <- sig2_fixed[use2]; s2i <- sig2_int[use2]
resp2 <- factor(ifelse(cl2$response[use2] == "PRCR", "Responder", "Non-responder"), levels = c("Non-responder", "Responder"))
run_wilcox <- function(s) { w <- wilcox.test(s ~ resp2); n1 <- sum(resp2 == "Responder"); n0 <- sum(resp2 == "Non-responder"); data.frame(N = length(s), responders = n1, nonresponders = n0, AUC_high_to_nonresponder = round(as.numeric(w$statistic) / (n1 * n0), 3), P = signif(w$p.value, 3), median_NonResponder = round(median(s[resp2 == "Non-responder"]), 3), median_Responder = round(median(s[resp2 == "Responder"]), 3)) }
res2_fixed <- run_wilcox(s2f); res2_int <- run_wilcox(s2i)
cat("\nGSE91061 fixed:\n"); print(res2_fixed); cat("GSE91061 internal (original method):\n"); print(res2_int)

# ---------- outputs ----------
write.csv(res1_fixed, file.path(tab_dir, "icb_locked_gse135222_fixed.csv"), row.names = FALSE)
write.csv(res1_int, file.path(tab_dir, "icb_locked_gse135222_internal.csv"), row.names = FALSE)
write.csv(res2_fixed, file.path(tab_dir, "icb_locked_gse91061_fixed.csv"), row.names = FALSE)
write.csv(res2_int, file.path(tab_dir, "icb_locked_gse91061_internal.csv"), row.names = FALSE)
write.csv(data.frame(sample = names(sig1_fixed)[ok1], time = t1, event = e1, fixed = sig1_fixed[ok1], internal = sig1_int[ok1]),
          file.path(tab_dir, "icb_locked_gse135222_survival.csv"), row.names = FALSE)
write.csv(data.frame(sample = names(sig2_fixed)[use2], response = as.character(resp2), fixed = sig2_fixed[use2], internal = sig2_int[use2]),
          file.path(tab_dir, "icb_locked_gse91061_response.csv"), row.names = FALSE)
saveRDS(list(gse135222_fixed = sig1_fixed, gse135222_internal = sig1_int,
             gse91061_fixed = sig2_fixed, gse91061_internal = sig2_int),
        file.path(rds_dir, "icb_locked_bulk_scores.rds"))
cat("\nSaved locked-signature ICB tables to", tab_dir, "and scores to", rds_dir, "\n")
