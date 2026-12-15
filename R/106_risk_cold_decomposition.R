# ============================================================
# 106_risk_cold_decomposition.R  （本地）
# 正式分解「为什么高风险 = 免疫冷，而 P8 单程序 = 热」——软肋 #1 的方向性证明。
#
# 背景（脚本 103/105 已证）：
#   · P8 单程序 bulk = 免疫浸润代理（P8 vs CYT/Tcell 全正 = 热）。
#   · 但复合风险分 = 免疫冷（脚本 38/45）。
#   矛盾的解释：冷不是来自 P8，而是来自保护程序（P2/P3/P5/P10，负系数）在高风险里被下调。
#
# 本脚本用两种互补的正式手段坐实这个解释：
#   【A 协方差分解】（与脚本 21 完全同口径）
#     R = Σ β_j z_j    (z_j = 程序分按 TCGA mean/sd 标准化)
#     R = R_adv + R_prot
#       R_adv  = Σ_{β>0} β_j z_j   （不良程序：P4/P8/P9）
#       R_prot = Σ_{β<0} β_j z_j   （保护程序：P2/P3/P5/P10）
#     cov(R, CYT) = cov(R_adv, CYT) + cov(R_prot, CYT)   （精确加法，本脚本会数值核对）
#     预期：cor(R_adv, CYT)>0（不良分量=热），cor(R_prot, CYT)<0（保护分量=冷），
#           且 |cov(R_prot,CYT)| > |cov(R_adv,CYT)| → 净冷。
#   【B 偏相关】（残差法，无需 ppcor 包）
#     pcor(R, CYT | P8)              —— 控掉 P8 后仍应 <0（冷不来自 P8；P8 反而在掩盖冷）
#     pcor(R, CYT | P2,P3,P5,P10)    —— 控掉保护程序后应 >0（冷确实来自保护程序下调）
#
# 输入：validation_cohorts/bulk_symbol_matrices.rds / bulk_program_scores.rds
#       results/rds/signature_results.rds（脚本 21 输出，含 coef/sel/risk/tr_mean/tr_sd）
# 输出：results/tables/risk_cold_decomposition.csv         （分量级，主表）
#       results/tables/risk_cold_decomposition_per_program.csv （逐程序贡献）
# 运行：RStudio，Ctrl+A。秒级。
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 打分：基因跨样本 z-score 取均值（与脚本 20/45/48/102/103/105 同口径）----
score_sig <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) < 2) return(rep(NA_real_, ncol(mat)))
  z <- t(scale(t(mat[g, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}
spe <- function(a, b) {
  ok <- is.finite(a) & is.finite(b)
  if (sum(ok) < 10) return(c(rho = NA_real_, P = NA_real_))
  ct <- cor.test(a[ok], b[ok], method = "spearman", exact = FALSE)
  c(rho = unname(ct$estimate), P = unname(ct$p.value))
}
# 残差法偏相关（等价于 ppcor::pcor.test，避免额外依赖）
pcor <- function(x, y, zmat) {
  zmat <- as.matrix(zmat)
  ok <- is.finite(x) & is.finite(y) & complete.cases(zmat)
  x <- x[ok]; y <- y[ok]; zmat <- zmat[ok, , drop = FALSE]
  if (length(x) < 10) return(NA_real_)
  rx <- residuals(lm(x ~ zmat))
  ry <- residuals(lm(y ~ zmat))
  unname(cor(rx, ry))
}
# 与脚本 21 完全一致的标准化（TCGA mean/sd，跨队列统一尺度）
scale_scores <- function(df, mu, sd) {
  df <- as.matrix(df)
  cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}

SIGS <- list(
  CYT     = c("GZMA","PRF1"),                       # 细胞毒（热）
  Tcell   = c("CD3D","CD3E","CD8A","CD8B"),         # T 细胞丰度
  Checkpt = c("PDCD1","CTLA4","LAG3","HAVCR2","TIGIT")  # 检查点
)

# ---- 载入 ----
bulk <- readRDS(file.path(val_dir, "bulk_symbol_matrices.rds"))
mat_list <- bulk$mat
prog <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig  <- readRDS(file.path(base, "results", "rds", "signature_results.rds"))

coef_all <- sig$coef                       # 完整 β 向量（含 0 系数程序）
sel      <- sig$sel                        # 选中程序名
mu       <- sig$tr_mean
sdv      <- sig$tr_sd
adverse   <- sel[coef_all[sel] > 0]        # β>0：不良程序
protective<- sel[coef_all[sel] < 0]        # β<0：保护程序
cat("系数：\n"); print(round(coef_all[sel], 4))
cat("不良(β>0):", paste(adverse, collapse=", "),
    " | 保护(β<0):", paste(protective, collapse=", "), "\n\n")

# ---- 主循环 ----
main_rows <- list(); prog_rows <- list()
for (g in names(mat_list)) {
  mat <- mat_list[[g]]
  ps  <- prog$scores[[g]]                  # 原始程序分（样本 × 程序）
  common <- intersect(colnames(mat), rownames(ps))
  mat <- mat[, common, drop = FALSE]
  ps  <- ps[common, , drop = FALSE]

  Z <- scale_scores(ps, mu, sdv)           # 标准化程序分（脚本 21 同口径）
  sel_cmn <- intersect(sel, colnames(Z))
  R      <- as.numeric(Z[, sel_cmn, drop = FALSE] %*% coef_all[sel_cmn])   # 复现风险分
  R_adv  <- as.numeric(Z[, adverse, drop = FALSE]    %*% coef_all[adverse])
  R_prot <- as.numeric(Z[, protective, drop = FALSE] %*% coef_all[protective])

  # 核对：R_adv + R_prot 应 = R = sig$risk[[g]]
  if (g %in% names(sig$risk)) {
    cat(sprintf("%-12s 核对 R_adv+R_prot vs R: max|diff|=%.2e | vs sig$risk: max|diff|=%.2e\n",
        g, max(abs((R_adv + R_prot) - R)),
        max(abs(R - sig$risk[[g]][common]), na.rm = TRUE)))
  }

  sig_scores <- lapply(SIGS, function(gs) score_sig(mat, gs))

  for (sg in names(SIGS)) {
    ss <- sig_scores[[sg]]
    ok <- is.finite(R) & is.finite(ss)
    # 分量相关（Spearman，与脚本 105 同口径）
    r_tot  <- spe(R[ok], ss[ok])["rho"]
    r_adv  <- spe(R_adv[ok], ss[ok])["rho"]
    r_prot <- spe(R_prot[ok], ss[ok])["rho"]
    # 协方差分解（精确加法）
    cv_adv  <- cov(R_adv[ok], ss[ok]); cv_prot <- cov(R_prot[ok], ss[ok])
    cv_tot  <- cov(R[ok], ss[ok])
    # 偏相关（残差法）
    Z_prot <- Z[, intersect(protective, colnames(Z)), drop = FALSE]
    Z_p8   <- Z[, intersect("P8", colnames(Z)), drop = FALSE]
    pc_p8  <- pcor(R[ok], ss[ok], Z_p8[ok, , drop = FALSE])
    pc_prot<- pcor(R[ok], ss[ok], Z_prot[ok, , drop = FALSE])

    main_rows[[paste(g, sg)]] <- data.frame(
      cohort = g, signature = sg, n = sum(ok),
      cor_R     = round(r_tot, 3),
      cor_Radv  = round(r_adv, 3),
      cor_Rprot = round(r_prot, 3),
      cov_Radv  = round(cv_adv, 4),
      cov_Rprot = round(cv_prot, 4),
      cov_R     = round(cv_tot, 4),
      pcor_ctrlP8         = round(pc_p8, 3),
      pcor_ctrlProtective = round(pc_prot, 3),
      stringsAsFactors = FALSE)

    # 逐程序贡献 β_j * cov(z_j, sig)
    for (pj in sel_cmn) {
      zj <- Z[, pj]
      prog_rows[[paste(g, sg, pj)]] <- data.frame(
        cohort = g, signature = sg, program = pj,
        beta = round(coef_all[pj], 4),
        cov_contrib = round(coef_all[pj] * cov(zj[ok], ss[ok]), 4),
        stringsAsFactors = FALSE)
    }
  }
}
main_tab <- do.call(rbind, main_rows); rownames(main_tab) <- NULL
prog_tab <- do.call(rbind, prog_rows); rownames(prog_tab) <- NULL
write.csv(main_tab, file.path(tab_dir, "risk_cold_decomposition.csv"), row.names = FALSE)
write.csv(prog_tab, file.path(tab_dir, "risk_cold_decomposition_per_program.csv"), row.names = FALSE)

cat("\n========== A. 分量级分解（cor + 协方差 + 偏相关，4 队列 × 3 signature） ==========\n")
print(main_tab, row.names = FALSE)
cat("\n========== B. 逐程序贡献 β_j × cov(z_j, sig)（负值 = 把风险分往「冷」拉） ==========\n")
print(prog_tab, row.names = FALSE)

cat("\n判读：\n")
cat("  1) cor_Radv 若 >0 = 不良程序分量单独看是「热」（P8 在其中占大头）。\n")
cat("  2) cor_Rprot 若 <0 = 保护程序分量是「冷」（高风险=保护程序下调=免疫含量流失）。\n")
cat("  3) cor_R 若 <0 且 |cov_Rprot|>|cov_Radv| = 净冷，冷由保护分量主导。\n")
cat("  4) pcor_ctrlP8 仍 <0 = 控掉 P8 冷还在 → 冷不来自 P8，P8 反而在掩盖冷。\n")
cat("  5) pcor_ctrlProtective >0（或逼近 0）= 控掉保护程序冷消失 → 冷确实来自保护程序下调。\n")
cat("  6) 逐程序贡献：β<0 的程序 cov_contrib 应为负，是「冷」的直接来源。\n")
