# ============================================================
# 111_head_to_head_signatures.R
# 目的：回应「没有跟已发表的巨噬细胞签名做头对头比较」的质疑。
#       在 4 个 bulk 队列里给 3 个已发表签名打分，算 C-index，
#       与本研究的 7 程序签名并排比较判别力。
# 打分口径（与脚本 20/51/106 一致）：基因跨样本 z-score，风险基因取均值
#       减保护基因取均值；方向未知的签名按「全风险」取均值（C-index 对符号不变）。
# 三个比较对象（基因列表 + 方向，均已核对原文）：
#   [8]  Xiang 2024 J Inflamm Res 17:737-754 (LMS, 12 基因；系数符号已从原文 Table S2 核对)：
#        风险(系数>0) = CDC42BPB,ANGPTL4,CALCA,C1QTNF6,SHC1,CEBPB,CIB2,TRIM28
#        保护(系数<0) = KSR1,MNDA,CC2D1A,PCBP4
#        原文 Table S2 系数：KSR1 −0.1327, MNDA −0.0233, CDC42BPB +0.0284, CC2D1A −0.0434,
#               ANGPTL4 +0.0058, PCBP4 −0.0483, CALCA +0.0003, C1QTNF6 +0.0464,
#               SHC1 +0.0055, CEBPB +0.0064, CIB2 +0.0511, TRIM28 +0.0057
#        公式 RiskScore=Σ expXi×coefXi；本脚本按方向 ±1 打分（与 Zhu/Li 口径一致）。
#   [9]  Zhu 2025 Am J Cancer Res 15(3):876-893 (10 基因，原文给精确系数)：
#        风险 = LDHA,MELTF,GNPNAT1,LOXL2,ERO1A,ANLN
#        保护 = CASS4,SNX30,MTURN,SLC34A2
#        原文公式：RiskScore = 0.003*ANLN -0.185*CASS4 +0.042*ERO1A +0.22*GNPNAT1
#                +0.292*LDHA +0.222*MELTF -0.047*MTURN -0.032*SLC34A2 -0.059*SNX30 +0.079*LOXL2
#   [10] Li 2026 Front Immunol 17:1763652 (6 基因)：
#        风险 = AREG,EREG,PLIN2,HSPA6,SOD2   保护 = HLA-DPB1
# 输入：validation_cohorts/bulk_symbol_matrices.rds
#       validation_cohorts/bulk_program_scores.rds
#       results/rds/signature_results.rds
# 输出：results/tables/signature_head_to_head.csv
# 运行：RStudio，Ctrl+A。秒级。
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

score_signed <- function(mat, risk, prot) {
  zrisk <- if (length(risk)) {
    g <- intersect(risk, rownames(mat))
    if (length(g) < 1) NA_real_ else colMeans(t(scale(t(mat[g, , drop = FALSE]))), na.rm = TRUE)
  } else rep(0, ncol(mat))
  zprot <- if (length(prot)) {
    g <- intersect(prot, rownames(mat))
    if (length(g) < 1) NA_real_ else colMeans(t(scale(t(mat[g, , drop = FALSE]))), na.rm = TRUE)
  } else rep(0, ncol(mat))
  if (length(zrisk) == 1 && is.na(zrisk)) return(rep(NA_real_, ncol(mat)))
  if (length(zprot) == 1 && is.na(zprot)) return(rep(NA_real_, ncol(mat)))
  zrisk - zprot
}

SIGS <- list(
  "Xiang2024_LMS" = list(risk = c("CDC42BPB","ANGPTL4","CALCA","C1QTNF6","SHC1","CEBPB","CIB2","TRIM28"),
                         prot = c("KSR1","MNDA","CC2D1A","PCBP4")),
  "Zhu2025_TAM10" = list(risk = c("LDHA","MELTF","GNPNAT1","LOXL2","ERO1A","ANLN"),
                         prot = c("CASS4","SNX30","MTURN","SLC34A2")),
  "Li2026_CS6"    = list(risk = c("AREG","EREG","PLIN2","HSPA6","SOD2"),
                         prot = c("HLA-DPB1"))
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

cindex_hr <- function(su, score) {
  d <- data.frame(time = su$time, event = su$event, s = score)
  d <- d[is.finite(d$s) & is.finite(d$time) & is.finite(d$event), ]
  if (nrow(d) < 20) {
    return(c(Cindex = NA_real_, C_agnostic = NA_real_, HR = NA_real_, P = NA_real_))
  }
  f <- coxph(Surv(time, event) ~ s, data = d)
  c  <- as.numeric(summary(f)$concordance[1])   # Harrell's C
  hr <- exp(as.numeric(coef(f)[1]))
  p  <- summary(f)$coefficients["s", "Pr(>|z|)"]
  c(Cindex = c, C_agnostic = pmax(c, 1 - c), HR = hr, P = p)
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

  # 我们的 7 程序签名（复现脚本 21 的风险分，可与 signature_validation.csv 对账）
  Z <- scale_scores(ps, mu, sdv)
  sel_cmn <- intersect(sel, colnames(Z))
  ours <- as.numeric(Z[, sel_cmn, drop = FALSE] %*% coef_all[sel_cmn])
  cc <- cindex_hr(su, ours)
  rows[[paste(g, "This_study_7prog")]] <- data.frame(
    cohort = g, signature = "This_study_7prog", n = nrow(su),
    Cindex = round(cc["Cindex"], 3), C_agnostic = round(cc["C_agnostic"], 3),
    HR_cont = round(cc["HR"], 3), P = signif(cc["P"], 3), stringsAsFactors = FALSE)

  for (nm in names(SIGS)) {
    s <- score_signed(mat, SIGS[[nm]]$risk, SIGS[[nm]]$prot)
    cc <- cindex_hr(su, s)
    rows[[paste(g, nm)]] <- data.frame(
      cohort = g, signature = nm, n = nrow(su),
      Cindex = round(cc["Cindex"], 3), C_agnostic = round(cc["C_agnostic"], 3),
      HR_cont = round(cc["HR"], 3), P = signif(cc["P"], 3), stringsAsFactors = FALSE)
  }
}

res <- do.call(rbind, rows); rownames(res) <- NULL
write.csv(res, file.path(tab_dir, "signature_head_to_head.csv"), row.names = FALSE)

cat("\n===== 头对头：4 队列 C-index（越高判别力越强；C_agnostic = 与符号无关的判别力）=====\n")
print(res, row.names = FALSE)
cat("\n判读：\n")
cat("  1) 本签名在多数队列的 Cindex 应 >= 或接近已发表签名。\n")
cat("  2) Zhu/Li/Xiang 方向均已核对原文（Xiang 系数来自原文 Table S2）。\n")
cat("  3) 如实读：若某已发表签名 Cindex 高于我们，照实写进 Discussion，勿粉饰。\n")
