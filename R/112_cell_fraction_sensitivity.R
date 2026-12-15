# ============================================================
# 112_cell_fraction_sensitivity.R
# 目的：回应对「bulk 程序分可能只是追踪巨噬细胞丰度、而非功能状态」的
#       质疑——用 marker 基因代理的细胞丰度作协变量，重跑签名的 Cox，
#       检验签名预后价值是否在丰度校正后仍独立存在。
# 方法：marker 基因跨样本 z-score 取均值 = 细胞丰度代理（与脚本 51/106 同口径）：
#        巨噬     = CD68/CSF1R/CD163/ITGAM/ADGRE1/MS4A4A/MRC1
#        T 细胞   = CD3D/CD3E/CD8A/CD8B
#        B 细胞   = CD19/MS4A1
#        总白细胞 = PTPRC (CD45)
#       然后 Cox：Surv ~ R（未校正） vs Surv ~ R + 丰度代理（逐一 + 全部）。
#       若 R 的 HR 在丰度校正后仍显著（P<0.05），则签名不是丰度的简单替代。
# 说明：这是 marker 代理的敏感性分析，非 CIBERSORTx/ESTIMATE 全反卷积；
#       更严格可用 estimate/MCPcounter 包替换。方向如实读，勿预设。
# 输入：validation_cohorts/bulk_symbol_matrices.rds
#       validation_cohorts/bulk_program_scores.rds（scores + surv，行名对齐）
#       results/rds/signature_results.rds
# 输出：results/tables/cell_fraction_sensitivity.csv
# 运行：RStudio，Ctrl+A。秒级。
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

score_sig <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  z <- t(scale(t(mat[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

ABUND <- list(
  Macrophage = c("CD68", "CSF1R", "CD163", "ITGAM", "ADGRE1", "MS4A4A", "MRC1"),
  T_cell     = c("CD3D", "CD3E", "CD8A", "CD8B"),
  B_cell     = c("CD19", "MS4A1"),
  Leukocyte  = c("PTPRC")
)

bulk <- readRDS(file.path(val_dir, "bulk_symbol_matrices.rds"))
mat_list <- bulk$mat
prog <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig  <- readRDS(file.path(base, "results", "rds", "signature_results.rds"))

coef_all <- sig$coef; sel <- sig$sel; mu <- sig$tr_mean; sdv <- sig$tr_sd

scale_scores <- function(df, mu, sd) {
  df <- as.matrix(df)
  cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}

rows <- list()
for (g in names(mat_list)) {
  mat <- mat_list[[g]]
  ps  <- prog$scores[[g]]
  su  <- prog$surv[[g]]
  common <- Reduce(intersect, list(colnames(mat), rownames(ps), rownames(su)))
  mat <- mat[, common, drop = FALSE]
  ps  <- ps[common, , drop = FALSE]
  su  <- su[common, , drop = FALSE]

  Z <- scale_scores(ps, mu, sdv)
  sel_cmn <- intersect(sel, colnames(Z))
  R <- as.numeric(Z[, sel_cmn, drop = FALSE] %*% coef_all[sel_cmn])

  abund <- lapply(ABUND, function(gs) score_sig(mat, gs))

  # 未校正
  d0 <- data.frame(time = su$time, event = su$event, R = R)
  f0 <- coxph(Surv(time, event) ~ R, data = d0)
  hr0 <- exp(coef(f0)["R"]); p0 <- summary(f0)$coefficients["R", "Pr(>|z|)"]
  rows[[paste(g, "None")]] <- data.frame(cohort = g, adjustment = "None (unadjusted)",
    n = nrow(d0), HR_risk = round(hr0, 3), P = signif(p0, 3), stringsAsFactors = FALSE)

  # 逐一丰度校正
  for (a in names(ABUND)) {
    da <- data.frame(time = su$time, event = su$event, R = R, av = abund[[a]])
    da <- da[is.finite(da$R) & is.finite(da$av), ]
    if (nrow(da) < 20) next
    fa <- coxph(Surv(time, event) ~ R + av, data = da)
    hr <- exp(coef(fa)["R"]); p <- summary(fa)$coefficients["R", "Pr(>|z|)"]
    rows[[paste(g, a)]] <- data.frame(cohort = g, adjustment = a, n = nrow(da),
      HR_risk = round(hr, 3), P = signif(p, 3), stringsAsFactors = FALSE)
  }

  # 全部丰度一起校正
  allv <- do.call(cbind, abund)
  da <- data.frame(time = su$time, event = su$event, R = R, allv)
  da <- da[is.finite(da$R) & complete.cases(allv), ]
  if (nrow(da) >= 20) {
    fall <- coxph(Surv(time, event) ~ ., data = da)
    hr <- exp(coef(fall)["R"]); p <- summary(fall)$coefficients["R", "Pr(>|z|)"]
    rows[[paste(g, "All")]] <- data.frame(cohort = g, adjustment = "All abundances",
      n = nrow(da), HR_risk = round(hr, 3), P = signif(p, 3), stringsAsFactors = FALSE)
  }
}

res <- do.call(rbind, rows); rownames(res) <- NULL
write.csv(res, file.path(tab_dir, "cell_fraction_sensitivity.csv"), row.names = FALSE)

cat("\n===== 丰度校正后签名风险比的独立性（HR_risk 仍 >1 且 P<0.05 = 独立于丰度）=====\n")
print(res, row.names = FALSE)
cat("\n判读：\n")
cat("  1) 'None' 行 = 原签名连续 HR（应与脚本 21 一致）。\n")
cat("  2) 加 Macrophage/全部丰度校正后，若 HR_risk 仍 >1 且 P<0.05，\n")
cat("     则签名预后价值不是「巨噬/免疫丰度」的简单代理。\n")
cat("  3) 如实读：若校正后 P 变不显著，则承认该队列里签名部分依赖丰度。\n")
