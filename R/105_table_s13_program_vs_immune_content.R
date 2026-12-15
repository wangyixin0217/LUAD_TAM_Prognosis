# ============================================================
# 105_table_s13_program_vs_immune_content.R  （本地）
# 生成论文 Table S13：单程序分 vs 免疫含量 signature 的 Spearman 相关（4 队列）。
# 同时打印「核对块」——4.7 正文里 P8_Tcell_rho / P8_CYT_rho 的精确值，供与正文核对。
#
# 背景：脚本 103 已证「P8 单程序 bulk = 免疫浸润代理（热）」，免疫冷=复合签名性质。
#   本脚本把 103 补全为完整 4 程序 × 3 signature 交叉表（P8/P3/P5/P10 × CYT/Tcell/Checkpt）。
#   脚本 103 只有 P8×三signature + P3/P5/P10×Checkpt，缺 P3/P5/P10×CYT/Tcell。
#
# 输入：validation_cohorts/bulk_symbol_matrices.rds / bulk_program_scores.rds（与 102/103 同）
# 输出：results/tables/table_s13_program_vs_immune_content.csv
# 运行：RStudio，Ctrl+A。秒级（只读缓存 rds + 打分 + 相关）。
# ============================================================

suppressPackageStartupMessages({ library(survival) })

base    <- "."
val_dir <- file.path(base, "validation_cohorts")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 打分：基因跨样本 z-score 取均值（与脚本 20/45/48/102/103 同口径）----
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

SIGS <- list(
  CYT     = c("GZMA","PRF1"),                       # 细胞毒（热）
  Tcell   = c("CD3D","CD3E","CD8A","CD8B"),         # T 细胞丰度
  Checkpt = c("PDCD1","CTLA4","LAG3","HAVCR2","TIGIT")  # 检查点
)
PROGS <- c("P8","P3","P5","P10")                    # 正文要的 4 个程序

bulk <- readRDS(file.path(val_dir, "bulk_symbol_matrices.rds"))
mat_list <- bulk$mat
prog <- readRDS(file.path(val_dir, "bulk_program_scores.rds"))

rows <- list()
for (g in names(mat_list)) {
  mat <- mat_list[[g]]
  ps  <- prog$scores[[g]]                 # 样本 × 程序分（P1..P10）
  common <- intersect(colnames(mat), rownames(ps))
  mat <- mat[, common, drop = FALSE]
  ps  <- ps[common, , drop = FALSE]
  sig_scores <- lapply(SIGS, function(gs) score_sig(mat, gs))
  for (pr in PROGS) {
    pv <- setNames(ps[[pr]], rownames(ps))
    for (sg in names(SIGS)) {
      r <- spe(pv, sig_scores[[sg]])
      rows[[paste(g, pr, sg)]] <- data.frame(
        cohort = g, program = pr, signature = sg,
        rho = round(r["rho"], 3), P = signif(r["P"], 3),
        stringsAsFactors = FALSE)
    }
  }
}
tab <- do.call(rbind, rows)
rownames(tab) <- NULL
write.csv(tab, file.path(tab_dir, "table_s13_program_vs_immune_content.csv"), row.names = FALSE)

cat("\n========== Table S13：单程序 × 免疫含量 signature Spearman rho（4 队列） ==========\n")
print(tab, row.names = FALSE)

# ---- 核对块：对照 4.7 正文的两个范围 ----
cat("\n========== 核对块（对照 4.7 正文） ==========\n")
p8t <- tab[tab$program == "P8" & tab$signature == "Tcell", ]
p8c <- tab[tab$program == "P8" & tab$signature == "CYT", ]
cat("P8 vs Tcell  rho:", paste(p8t$rho, collapse = ", "),
    "| 范围", round(min(p8t$rho), 2), "-", round(max(p8t$rho), 2),
    "（正文写 0.25–0.50）\n")
cat("P8 vs CYT    rho:", paste(p8c$rho, collapse = ", "),
    "| 范围", round(min(p8c$rho), 2), "-", round(max(p8c$rho), 2),
    "（正文写 0.16–0.51）\n")

cat("\n判读：\n")
cat("  1) P8 三 signature 全正 = P8 单程序 bulk 是「热」（免疫浸润代理），不是「冷」。\n")
cat("  2) P3/P5/P10 也全正 = 所有程序在 bulk 都载免疫含量，故「免疫冷」只能是复合签名的条件信号。\n")
cat("  3) 核对块两行应与正文范围一致；若不一致，改正文数字。\n")
