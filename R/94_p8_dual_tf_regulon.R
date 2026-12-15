# ============================================================
# 94_p8_dual_tf_regulon.R
# 目的：形式化 P8 的双 TF 驱动（HIF1A 缺氧臂 + NF-κB 炎症臂）。
#   1) 全 P8 top50 对所有 DoRothEA TF regulon 做超几何富集，看哪些 TF 排前（应见 HIF1A/ARNT + RELA/NFKB1）。
#   2) 把 P8 拆成两臂，分别测对 HIF1A vs NF-κB regulon 的富集：
#        缺氧/糖酵解臂  → 预期富集 HIF1A、不富集 NF-κB
#        炎症/趋化臂    → 预期富集 NF-κB、不富集 HIF1A
#      这正好呼应小鼠 KO（Hif1a-KO 只崩糖酵解臂，趋化臂归 NF-κB）。
#
# 【背景/口径】超几何背景 = DoRothEA 全集（约 1.2 万基因）。P8 基因取 program_genes_top50.csv 的 P8 列。
# 【caveat】DoRothEA 是文献/ChIP 推导的调控关系，不是因果；这里证明的是「P8 基因集显著富集某 TF 靶」，
#   给双驱动一个 formal 的统计支撑，因果仍靠小鼠 KO（HIF1A）+ 文献（NF-κB）。
#
# 依赖：BiocManager::install("dorothea")（人 DoRothEA regulons；跑 VIPER 时应已装）
# 输入：program_genes_top50.csv
# 输出：results/tables/p8_dual_tf_regulon_enrichment.csv + p8_tf_ranking.csv
# 运行：RStudio，Ctrl+A。秒级（纯富集）。
# ============================================================

suppressPackageStartupMessages({ library(dorothea) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 0. 读 P8 基因 ----
prog <- read.csv(file.path(base, "program_genes_top50.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p8 <- as.character(prog$P8); p8 <- p8[!is.na(p8) & p8 != ""]

# ---- 1. DoRothEA 人 regulons（A/B/C 置信度）----
data(dorothea_hs, package = "dorothea")
reg <- dorothea_hs[dorothea_hs$confidence %in% c("A","B","C"),
                   c("tf","target"), drop = FALSE]
tfs_all <- sort(unique(reg$tf))
universe <- sort(unique(reg$target))          # 背景 = DoRothEA 全集
cat("DoRothEA TF 数:", length(tfs_all), "| 背景基因数:", length(universe), "\n")

# ---- 2. 超几何富集工具 ----
hyper_p <- function(geneset, tf) {
  regset <- unique(reg$target[reg$tf == tf])
  overlap <- length(intersect(geneset, regset))
  if (overlap == 0) return(data.frame(tf = tf, n_regulon = length(regset),
                                      n_overlap = 0, pvalue = 1))
  p <- phyper(overlap - 1, length(regset), length(universe) - length(regset),
              length(geneset), lower.tail = FALSE)
  data.frame(tf = tf, n_regulon = length(regset), n_overlap = overlap, pvalue = p)
}

# ---- 3. 全 P8 对所有 TF 富集排名 ----
ranking <- do.call(rbind, lapply(tfs_all, function(tf) hyper_p(p8, tf)))
ranking$padj <- p.adjust(ranking$pvalue, method = "BH")
ranking <- ranking[order(ranking$pvalue), ]
write.csv(ranking, file.path(tab_dir, "p8_tf_ranking.csv"), row.names = FALSE)
cat("\n===== P8 top50 富集最显著的 TF（top 20） =====\n")
top <- ranking[1:20, c("tf","n_regulon","n_overlap","pvalue","padj")]
print(data.frame(tf = top$tf, n_regulon = top$n_regulon, n_overlap = top$n_overlap,
                 pvalue = signif(top$pvalue, 3), padj = signif(top$padj, 3)), row.names = FALSE)

# ---- 4. 两臂拆分，各测 HIF1A/NF-κB 富集 ----
arm_hypoxia <- intersect(p8, c("HIF1A","VEGFA","LDHA","HK2","PGK1","BNIP3","PDK1",
                               "SLC2A1","SLC2A3","ENO1","ALDOA","GAPDH","PLIN2","PGAM1","PFKL","PKM"))
arm_chemok  <- intersect(p8, c("CXCL8","CXCL2","CXCL3","CXCL1","TIMP1","CCL2","CCL3",
                               "CCL4","IL1B","IL1A","EREG","ICAM1","TNF","CXCL10"))

key_tfs <- c("HIF1A","ARNT",                 # 缺氧复合体
             "RELA","NFKB1","NFKB2","REL")   # NF-κB 家族
arm_sets <- list(P8_full = p8, hypoxia_arm = arm_hypoxia, chemokine_arm = arm_chemok)
enrich_arms <- do.call(rbind, lapply(names(arm_sets), function(nm) {
  gs <- arm_sets[[nm]]
  sub <- do.call(rbind, lapply(key_tfs, function(tf) hyper_p(gs, tf)))
  sub$geneset <- nm
  sub$geneset_size <- length(gs)
  sub
}))
enrich_arms$padj <- p.adjust(enrich_arms$pvalue, method = "BH")
write.csv(enrich_arms, file.path(tab_dir, "p8_dual_tf_regulon_enrichment.csv"), row.names = FALSE)

cat("\n===== 两臂 × 关键 TF 富集（n_overlap / geneset_size；padj<0.05 显著） =====\n")
print(data.frame(
  geneset = enrich_arms$geneset,
  size = enrich_arms$geneset_size,
  tf = enrich_arms$tf,
  overlap = enrich_arms$n_overlap,
  pvalue = signif(enrich_arms$pvalue, 3),
  padj = signif(enrich_arms$padj, 3)), row.names = FALSE)

cat("\n判读：hypoxia_arm 应在 HIF1A/ARNT 显著、RELA/NFKB1 不显著；\n")
cat("      chemokine_arm 应在 RELA/NFKB1 显著、HIF1A/ARNT 不显著 → 双 TF 拆分成立。\n")
