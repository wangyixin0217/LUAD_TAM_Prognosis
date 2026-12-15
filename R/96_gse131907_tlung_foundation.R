# ============================================================
# 96_gse131907_tlung_foundation.R  （本地）
# 目的：P8 巨噬「全量 TME 三连」第 1 步——地基。
#   读 GSE131907（Kim 2020 Nat Commun，肺癌全 TME 图谱）原始 UMI，
#   取原发灶 tLung（45,149 细胞，肿瘤+基质+免疫全在），建 Seurat 存盘。
#   后续 97 抽巨噬亚群细分 / 98 轨迹 / 99 全细胞 CellChat 都从这个对象出发。
#
# 【为什么用 GSE131907】GSE243013 只有免疫细胞（缺肿瘤/成纤维），答不了
#   「肿瘤/基质→P8 巨噬」这条 NF-κB 激活上游；GSE131907 是全量 TME，补齐。
#
# 【口径】原始 UMI 矩阵 613MB（genes × cells，symbol 行名，cell 列名=ann$Index）。
#   只用原发灶 tLung（对应 GSE243013 的原发灶语境），不动 nLung/mBrain/PE 等。
#
# 输入：jihefenxi/GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.rds（613MB 未压缩）
#       jihefenxi/GSE131907/GSE131907_Lung_Cancer_cell_annotation.txt.gz
# 输出：xinjihefenxi/results/GSE131907_reanalysis/GSE131907_tLung_seurat.rds
# 运行：RStudio，Ctrl+A。约 3-6 分钟（读 613MB 稀疏 + 建 45K 细胞对象）。16GB 够。
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

base     <- file.path(".")
gse_dir  <- file.path(base, "GSE131907")
out_dir  <- file.path(base, "results", "GSE131907_reanalysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

rds_mat  <- file.path(gse_dir, "GSE131907_Lung_Cancer_raw_UMI_matrix.rds")
ann_gz   <- file.path(gse_dir, "GSE131907_Lung_Cancer_cell_annotation.txt.gz")
stopifnot(file.exists(rds_mat), file.exists(ann_gz))

# ---- 1. 读原始 UMI（genes × cells）----
mat <- readRDS(rds_mat)
cat("原始矩阵:", nrow(mat), "基因 x", ncol(mat), "细胞 [class:", class(mat)[1], "]\n")
cat("行名样例:", paste(head(rownames(mat), 3), collapse = ", "), "\n")
cat("列名样例:", paste(head(colnames(mat), 3), collapse = ", "), "\n")

# ---- 2. 读注释，取 tLung（原发灶）----
ann <- read.delim(ann_gz, stringsAsFactors = FALSE, check.names = FALSE)
cat("注释细胞数:", nrow(ann), "| 列:", paste(colnames(ann), collapse = ", "), "\n")

tl <- ann[ann$Sample_Origin == "tLung", ]
cat("\ntLung 细胞数:", nrow(tl), "\n")
print(sort(table(tl$Cell_type), decreasing = TRUE))

cells_use <- intersect(tl$Index, colnames(mat))
cat("\n矩阵里能匹配到的 tLung 细胞:", length(cells_use), "/", nrow(tl), "\n")
if (length(cells_use) < 1000) stop("tLung 匹配细胞太少，检查 Index 与列名是否一致")

mat_tl <- mat[, cells_use, drop = FALSE]
rm(mat); invisible(gc())

# ---- 3. 建 Seurat 对象（全细胞类型，metadata 带注释）----
md <- data.frame(row.names = cells_use)
for (col in c("Sample", "Sample_Origin", "Cell_type", "Cell_type.refined", "Cell_subtype")) {
  if (col %in% colnames(tl)) md[[col]] <- tl[[col]][match(cells_use, tl$Index)]
}
so <- CreateSeuratObject(counts = mat_tl, assay = "RNA",
                         meta.data = md, min.cells = 0, min.features = 0)
cat("\n对象:", nrow(so), "基因 x", ncol(so), "细胞\n")

# ---- 4. 关键基因自检（P8 缺氧臂 + NF-κB 配体 + 受体 + 巨噬 marker）----
key <- c("CXCL8","CXCL2","CXCL1","TIMP1","EREG","ICAM1",      # P8 趋化/炎症臂
         "HIF1A","VEGFA","LDHA","HK2","PGK1","BNIP3","SLC2A1", # 缺氧臂
         "TNF","IL1B","IL1A","CCL2",                           # NF-κB 配体（上游候选）
         "TNFRSF1A","TNFRSF1B","IL1R1","CCR2",                 # 对应受体
         "CD68","CD163","AIF1","CSF1R","SPP1")                 # 巨噬 marker
present <- key[key %in% rownames(so)]
cat("\n关键基因在矩阵里找到:", length(present), "/", length(key),
    "| 缺:", paste(setdiff(key, rownames(so)), collapse = ", "), "\n")

# ---- 5. 存盘 ----
saveRDS(so, file.path(out_dir, "GSE131907_tLung_seurat.rds"))
cat("\n已保存:", file.path(out_dir, "GSE131907_tLung_seurat.rds"),
    "| object.size =", format(object.size(so), units = "auto"), "\n")

cat("\n=== tLung 各 Cell_type 细胞数（供 97/99 用） ===\n")
print(sort(table(so$Cell_type), decreasing = TRUE))
cat("\n=== tLung 巨噬细分（供 97 抽细胞） ===\n")
print(sort(table(so$Cell_subtype[so$Cell_type == "Myeloid cells"]), decreasing = TRUE))
cat("\n完成。下一步：跑 97 抽 tLung 巨噬亚群细分 + P8 打分。\n")
