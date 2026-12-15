# ============================================================
# 55_program_subtype_enrichment.R
# 目的：给「程序 ↔ 亚型」关联加统计检验（单边超几何富集），
#       把 Fig 1C 从描述性 DotPlot 升级成有 P 值 + OR 的富集表。
# 输入：nmf_k10.rds（已有 H 矩阵）+ GSE243013_LUAD_TAM_clustered.rds（亚型标签）
# 输出：results/tables/program_subtype_enrichment.csv
# 运行：本地 RStudio，秒级（不重跑 NMF，只读已有结果）
# ============================================================
suppressPackageStartupMessages({ library(Seurat) })

base    <- "."
res_dir <- file.path(base, "results")

obj <- readRDS(file.path(base, "GSE243013_LUAD_TAM_clustered.rds"))
nmf <- readRDS(file.path(base, "nmf_k10.rds"))

H       <- nmf$H
subtype <- as.character(obj@meta.data$sub_cell_type)

# 每细胞首选程序（H 列顺序 = 细胞顺序，脚本 26 已验证 cor=1）
top_prog <- apply(H, 2, which.max)

usub <- sort(unique(subtype))
np   <- nrow(H)

res <- expand.grid(program = paste0("P", seq_len(np)), subtype = usub,
                   stringsAsFactors = FALSE)
res$n_subtype <- res$n_prog <- res$n_overlap <- NA_integer_
res$OR <- res$p_hyper <- res$padj <- NA_real_

for (i in seq_len(nrow(res))) {
  p <- as.integer(sub("^P", "", res$program[i]))
  s <- res$subtype[i]
  a <- sum(top_prog == p & subtype == s)   # 亚型 s 中首选 p
  b <- sum(top_prog == p & subtype != s)   # 非 s 中首选 p
  c <- sum(top_prog != p & subtype == s)   # s 中首选其他程序
  d <- sum(top_prog != p & subtype != s)   # 非 s 中首选其他程序
  res$n_subtype[i] <- a + c
  res$n_prog[i]    <- a + b
  res$n_overlap[i] <- a
  # 单边超几何富集：袋中 m=a+b 个「首选 p」、n=c+d 个「其他」，抽 k=a+c 个，P(X >= a)
  res$p_hyper[i] <- phyper(a - 1, a + b, c + d, a + c, lower.tail = FALSE)
  res$OR[i]      <- (a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5))  # 0.5 平滑防 0
}

res$padj <- p.adjust(res$p_hyper, method = "BH")
res <- res[order(-res$OR), ]

write.csv(res, file.path(res_dir, "tables", "program_subtype_enrichment.csv"),
          row.names = FALSE)

cat("完成：", nrow(res), "个 program×subtype 组合\n")
cat("显著富集（BH padj < 0.05）：", sum(res$padj < 0.05), "个\n")

# 患者覆盖诊断（防「单一患者驱动」的假阳性）
sample_id <- obj@meta.data[["sampleID"]]   # 若列名不是 sampleID，改这里
sig <- res[res$padj < 0.05, ]
if (nrow(sig) > 0) {
  cat("\n===== 显著富集组合的患者覆盖（n_患者 过小 = 单一患者驱动，需警惕）=====\n")
  for (i in seq_len(nrow(sig))) {
    p <- as.integer(sub("^P", "", sig$program[i])); s <- sig$subtype[i]
    cells <- which(top_prog == p & subtype == s)
    cat(sig$program[i], "→", s, ": 细胞", length(cells),
        "，患者", length(unique(sample_id[cells])), "\n")
  }
}
cat("\n已保存:", file.path(res_dir, "tables", "program_subtype_enrichment.csv"), "\n")
