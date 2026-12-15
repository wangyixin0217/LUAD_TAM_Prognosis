# ============================================================
# 97_gse131907_macrophage_subcluster.R  （本地）
# 目的：P8 巨噬「全量 TME 三连」第 2 步——在 GSE131907 独立队列里复现
#   CXCL2⁺（P8 类似物）巨噬亚群。
#   读 96 的 tLung 对象 → 抽巨噬/单核（mo-Mac + Alveolar Mac + Monocytes
#   + CD163+CD14+ DCs + Pleural Mac ≈ 7,300）→ 标准聚类 → P8 top50 打分
#   → 看哪个 cluster 是 CXCL2⁺/P8 高分。
#
# 【口径】P8 基因直接读 program_genes_top50.csv 的 P8 列（与 TAM 项目一致），
#   与 GSE131907 基因取交集。另拆缺氧臂/趋化臂各打一次，看两臂落在哪。
#   CD163+CD14+ DCs 是 Kim 2020 的命名（CD163/CD14 实为巨噬 marker），
#   当作巨噬样细胞并入，Monocytes 并入以便后面轨迹（98）有前体。
#
# 【caveat】11 例患者、未做 batch 校正（先看原始聚类，若 UMAP 明显按患者
#   分块再补 Harmony）；跨数据集不是复现同一亚型、是找 CXCL2⁺/P8 高分类似物。
#
# 输入：results/GSE131907_reanalysis/GSE131907_tLung_seurat.rds（96 产出）
#       xinjihefenxi/program_genes_top50.csv（P8 列）
# 输出：results/GSE131907_reanalysis/GSE131907_tLung_macrophage.rds + _cluster_summary.csv
# 运行：RStudio，Ctrl+A。约 2-5 分钟（7,300 细胞）。16GB 够。
# ============================================================

suppressPackageStartupMessages({ library(Seurat) })

base    <- "."
out_dir <- file.path(base, "results", "GSE131907_reanalysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(42)

so <- readRDS(file.path(out_dir, "GSE131907_tLung_seurat.rds"))
cat("载入 tLung 对象:", ncol(so), "细胞 x", nrow(so), "基因\n")

# ---- 1. 抽巨噬/单核 ----
mac_subtypes <- c("mo-Mac", "Alveolar Mac", "Monocytes", "CD163+CD14+ DCs", "Pleural Mac")
mac_cells <- rownames(so@meta.data)[so$Cell_subtype %in% mac_subtypes]
cat("巨噬/单核细胞:", length(mac_cells), "\n")
print(table(so$Cell_subtype[mac_cells]))

mac <- subset(so, cells = mac_cells)
rm(so); invisible(gc())

# ---- 2. 标准聚类 ----
mac <- NormalizeData(mac, verbose = FALSE)
mac <- FindVariableFeatures(mac, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
mac <- ScaleData(mac, verbose = FALSE)
mac <- RunPCA(mac, npcs = 50, verbose = FALSE)
mac <- FindNeighbors(mac, dims = 1:30, verbose = FALSE)
mac <- FindClusters(mac, resolution = 0.6, verbose = FALSE)
mac <- RunUMAP(mac, dims = 1:30, verbose = FALSE)
cat("\n亚群数:", length(unique(mac$seurat_clusters)), "\n")
print(table(mac$seurat_clusters))

# ---- 3. P8 打分（读 P8 列，与 GSE131907 基因取交集）----
prog <- read.csv(file.path(base, "program_genes_top50.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p8 <- as.character(prog$P8); p8 <- p8[!is.na(p8) & p8 != ""]
p8_use <- intersect(p8, rownames(mac))
cat("\nP8 top50 在本对象找到:", length(p8_use), "/", length(p8),
    "| 缺:", paste(setdiff(p8, rownames(mac)), collapse = ", "), "\n")

arm_hypoxia <- intersect(rownames(mac), c("HIF1A","VEGFA","LDHA","HK2","PGK1","BNIP3",
    "PDK1","SLC2A1","SLC2A3","ENO1","ALDOA","GAPDH","PLIN2","PGAM1","PFKL","PKM"))
arm_chemok  <- intersect(rownames(mac), c("CXCL8","CXCL2","CXCL3","CXCL1","TIMP1","CCL2",
    "CCL3","CCL4","IL1B","IL1A","EREG","ICAM1","TNF","CXCL10"))

mac <- AddModuleScore(mac, features = list(P8 = p8_use), name = "P8", assay = "RNA")
mac <- AddModuleScore(mac, features = list(hypoxia = arm_hypoxia), name = "HYPOX", assay = "RNA")
mac <- AddModuleScore(mac, features = list(chemok = arm_chemok), name = "CHEMO", assay = "RNA")
# 列名对齐（AddModuleScore 会加 "1" 后缀）
mac$P8score <- mac$P81; mac$HYPOXscore <- mac$HYPOX1; mac$CHEMOscore <- mac$CHEMO1

# ---- 4. cluster × 打分 + CXCL2/CXCL8 表达汇总 ----
md <- mac@meta.data
summ <- do.call(rbind, lapply(unique(md$seurat_clusters), function(cl) {
  s <- md[md$seurat_clusters == cl, ]
  cells <- rownames(s)
  expr <- GetAssayData(mac, assay = "RNA", layer = "data")   # 归一化 log1p
  data.frame(
    cluster = cl, n = nrow(s),
    P8score = round(mean(s$P8score), 4),
    HYPOXscore = round(mean(s$HYPOXscore), 4),
    CHEMOscore = round(mean(s$CHEMOscore), 4),
    CXCL2 = round(sum(expr["CXCL2", cells, drop = FALSE]) / nrow(s), 4),
    CXCL8 = round(sum(expr["CXCL8", cells, drop = FALSE]) / nrow(s), 4),
    TIMP1 = round(sum(expr["TIMP1", cells, drop = FALSE]) / nrow(s), 4),
    EREG  = round(sum(expr["EREG",  cells, drop = FALSE]) / nrow(s), 4),
    moMac_frac = round(mean(s$Cell_subtype == "mo-Mac"), 3),
    stringsAsFactors = FALSE)
}))
summ <- summ[order(-summ$P8score), ]
write.csv(summ, file.path(out_dir, "GSE131907_macrophage_cluster_summary.csv"), row.names = FALSE)

cat("\n========== 各亚群 P8/缺氧/趋化打分 + CXCL2/CXCL8 表达（按 P8score 降序） ==========\n")
print(summ, row.names = FALSE)

# ---- 5. 存盘 + 判读 ----
saveRDS(mac, file.path(out_dir, "GSE131907_tLung_macrophage.rds"))
cat("\n已保存:", file.path(out_dir, "GSE131907_tLung_macrophage.rds"), "\n")

cat("\n判读：\n")
cat("  1) P8score 最高的 cluster 且 CXCL2/CXCL8/TIMP1/EREG 高 = 独立队列里的 CXCL2⁺(P8 类似物)巨噬。\n")
cat("  2) 看 moMac_frac：若该 cluster 主要 mo-Mac 来源 → 单核来源巨噬；若 Alveolar Mac → 组织驻留。\n")
cat("  3) 记录该 cluster 编号，供 98(轨迹) 和 99(CellChat 当 target) 用。\n")
cat("  4) 若 UMAP 明显按患者分块（11 例 batch），下一步补 Harmony。\n")
