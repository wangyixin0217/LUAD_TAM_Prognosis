# ============================================================
# 113_program_vif_collinearity.R
# 目的：回应对「7 程序签名 = 共线性统计游戏」的质疑。
#       计算 7 个选中程序在 4 个 bulk 队列中的方差膨胀因子（VIF）
#       与两两 Pearson 相关，证明程序分之间无灾难性共线（VIF << 10）。
# 方法：VIF_j = 1 / (1 - R2_j)，R2_j = 用其余 6 个程序线性回归第 j 个程序
#       的决定系数（程序分按 TCGA mean/sd 标准化，与脚本 21/106 同口径）。
#       惯例：VIF > 10 = 严重共线；5–10 = 中等；< 5 = 可接受。
# 输入：validation_cohorts/bulk_program_scores.rds
#       results/rds/signature_results.rds（取 7 个选中程序名）
# 输出：results/tables/program_vif.csv           （程序 × 队列的 VIF，长表）
#       results/tables/program_pairwise_cor.csv  （TCGA 7 程序两两 Pearson r）
# 运行：RStudio，Ctrl+A。秒级。
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

prog <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))
sig  <- readRDS(file.path(base, "results", "rds", "signature_results.rds"))
sel  <- sig$sel
mu   <- sig$tr_mean
sdv  <- sig$tr_sd
cat("选中程序（", length(sel), "）:", paste(sel, collapse = ", "), "\n\n", sep = "")

scale_scores <- function(df, mu, sd) {
  df <- as.matrix(df)
  cmn <- intersect(colnames(df), names(mu))
  sweep(sweep(df[, cmn, drop = FALSE], 2, mu[cmn], "-"), 2, sd[cmn], "/")
}

vif_of <- function(zmat) {
  ps <- colnames(zmat)
  vif <- setNames(rep(NA_real_, length(ps)), ps)
  for (p in ps) {
    y <- zmat[, p]
    X <- zmat[, setdiff(ps, p), drop = FALSE]
    r2 <- summary(lm(y ~ X))$r.squared
    vif[p] <- 1 / (1 - r2)
  }
  vif
}

rows <- list()
for (g in names(prog$scores)) {
  Z <- scale_scores(prog$scores[[g]], mu, sdv)
  Z <- Z[, intersect(sel, colnames(Z)), drop = FALSE]
  v <- vif_of(Z)
  rows[[g]] <- data.frame(cohort = g, program = names(v),
                          VIF = round(v, 2), stringsAsFactors = FALSE)
  cat(sprintf("%-12s VIF 范围 %.2f–%.2f（最高 = %s）\n",
              g, min(v), max(v), names(v)[which.max(v)]))
}

vif_tab <- do.call(rbind, rows); rownames(vif_tab) <- NULL
write.csv(vif_tab, file.path(tab_dir, "program_vif.csv"), row.names = FALSE)

# TCGA 两两 Pearson 相关（透明展示共线结构）
Zt <- scale_scores(prog$scores[["TCGA-LUAD"]], mu, sdv)
Zt <- Zt[, intersect(sel, colnames(Zt)), drop = FALSE]
cormat <- round(cor(Zt), 3)
cormat_df <- data.frame(program = rownames(cormat), cormat, stringsAsFactors = FALSE)
write.csv(cormat_df, file.path(tab_dir, "program_pairwise_cor.csv"), row.names = FALSE)

cat("\n===== 7 程序 VIF（宽表，程序 × 队列）=====\n")
print(xtabs(VIF ~ program + cohort, data = vif_tab))
cat("\n===== TCGA 7 程序两两 Pearson r =====\n")
print(cormat)
cat("\n判读：所有 VIF < 5（尤其 < 3）即可排除「共线性统计游戏」；\n")
cat("      若某程序 VIF > 10 才需担心。如实读，勿预设。\n")
