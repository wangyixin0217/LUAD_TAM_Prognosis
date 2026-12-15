# ============================================================
# 99_gse131907_cellchat_ccl2.R  （本地）
# 目的：P8 巨噬「全量 TME 三连」第 4 步——B（全量 CellChat / 配体源）。
#   验证闭环假设：肿瘤(上皮)/成纤维 分泌 CCL2（+TNF/IL1B）→ 招募/激活
#   CXCL2⁺ 单核（98 发现 cluster 2 = 68% 单核、坐轨迹 root 旁）。
#   95 已证 CCL2 在免疫细胞内缺席 → 源应在肿瘤/基质。本脚本在全量 TME 里测。
#
# 【Part A（稳健，无 CellChat 依赖）】谁产 CCL2/TNF/IL1B/IL1A + CXCL2_myeloid
#   是否表达对应受体（CCR2/IL1R1/TNFRSF1A/1B）→ 直接回答假设，必出结果。
# 【Part B（CellChat，尽力而为）】正式配受体对 + 概率，若本地 CellChat 版本
#   不对/缺 presto 会跳过，不影响 Part A 结论。
#
# 【口径】group99：CXCL2_myeloid（cluster 2）= target；Epithelial/Fibroblast/
#   Endothelial = 假设源；其余免疫各自成组。全描述性，共表达≠因果。
#
# 输入：results/GSE131907_reanalysis/GSE131907_tLung_seurat.rds（96）
#       results/GSE131907_reanalysis/GSE131907_tLung_macrophage.rds（97，取 cluster 2）
# 输出：results/GSE131907_reanalysis/GSE131907_ligand_source.csv（+ receptor）
#       + 可选 cellchat 结果
# 运行：RStudio，Ctrl+A。Part A 秒级；Part B（若跑）10-20 分钟（45K 细胞）。
# ============================================================

suppressPackageStartupMessages({ library(Seurat) })

base    <- "."
out_dir <- file.path(base, "results", "GSE131907_reanalysis")
set.seed(42)

# ---- 0. 读对象 + 归一化 ----
so <- readRDS(file.path(out_dir, "GSE131907_tLung_seurat.rds"))
mac <- readRDS(file.path(out_dir, "GSE131907_tLung_macrophage.rds"))
cluster2 <- rownames(mac@meta.data)[mac$seurat_clusters == "2"]
cat("cluster 2（CXCL2⁺）细胞:", length(cluster2), "\n")

# 96 只建了对象没归一化，这里补 NormalizeData（幂等，重复跑也安全）
so <- NormalizeData(so, verbose = FALSE)

# ---- 1. 自定义分组 group99 ----
so$group99 <- ifelse(colnames(so) %in% cluster2, "CXCL2_myeloid",
               ifelse(so$Cell_type == "Myeloid cells", "other_Myeloid",
                      as.character(so$Cell_type)))
so$group99 <- gsub(" lymphocytes$", "", so$group99)   # T/B/NK 简化
so$group99 <- gsub(" cells$", "", so$group99)
cat("\n分组:\n"); print(table(so$group99))

# ---- Part A：配体源 + 受体表达 ----
data <- GetAssayData(so, assay = "RNA", layer = "data")   # 归一化 log1p
lig <- c("CCL2","TNF","IL1B","IL1A")
rec <- c("CCR2","TNFRSF1A","TNFRSF1B","IL1R1","IL1RAP")

groups <- sort(unique(so$group99))
lig_tab <- do.call(rbind, lapply(groups, function(g) {
  cells <- colnames(so)[so$group99 == g]
  sub <- data[lig, cells, drop = FALSE]
  data.frame(group = g, n = length(cells),
             # 检出率(%) + 均值，逐配体
             CCL2_pct = round(100*sum(sub["CCL2",]>0)/length(cells),1),
             CCL2_mean = round(sum(sub["CCL2",])/length(cells),3),
             TNF_pct  = round(100*sum(sub["TNF",]>0)/length(cells),1),
             TNF_mean = round(sum(sub["TNF",])/length(cells),3),
             IL1B_pct = round(100*sum(sub["IL1B",]>0)/length(cells),1),
             IL1B_mean= round(sum(sub["IL1B",])/length(cells),3),
             IL1A_pct = round(100*sum(sub["IL1A",]>0)/length(cells),1),
             IL1A_mean= round(sum(sub["IL1A",])/length(cells),3),
             stringsAsFactors = FALSE)
}))
write.csv(lig_tab, file.path(out_dir, "GSE131907_ligand_source.csv"), row.names = FALSE)

cat("\n========== Part A1：谁产 CCL2/TNF/IL1B/IL1A（按 CCL2_mean 降序） ==========\n")
print(lig_tab[order(-lig_tab$CCL2_mean), ], row.names = FALSE)

# CXCL2_myeloid 的受体表达（能否接收）
c2cells <- colnames(so)[so$group99 == "CXCL2_myeloid"]
rec_tab <- do.call(rbind, lapply(groups, function(g) {
  cells <- colnames(so)[so$group99 == g]
  sub <- data[rec, cells, drop = FALSE]
  data.frame(group = g,
             CCR2 = round(sum(sub["CCR2",])/length(cells),3),
             TNFRSF1A = round(sum(sub["TNFRSF1A",])/length(cells),3),
             TNFRSF1B = round(sum(sub["TNFRSF1B",])/length(cells),3),
             IL1R1 = round(sum(sub["IL1R1",])/length(cells),3),
             IL1RAP = round(sum(sub["IL1RAP",])/length(cells),3),
             stringsAsFactors = FALSE)
}))
cat("\n========== Part A2：各分组受体表达（CCR2/IL1R1/TNFRSF1A 是接收端） ==========\n")
print(rec_tab[order(-rec_tab$CCR2), ], row.names = FALSE)
write.csv(rec_tab, file.path(out_dir, "GSE131907_receptor_by_group.csv"), row.names = FALSE)

cat("\nPart A 判读：\n")
cat("  · 若 Epithelial(肿瘤)/Fibroblast 的 CCL2_mean 明显高于免疫组 → 假设成立（肿瘤/成纤维是 CCL2 源）。\n")
cat("  · 若 CXCL2_myeloid 的 CCR2/IL1R1/TNFRSF1A 高 → 它能接收这些信号（接收端成立）。\n")
cat("  · 若 CCL2 主要来自 CXCL2_myeloid 自己/其他髓系 → 自分泌/旁分泌而非肿瘤源。\n")

# ---- Part B：CellChat（尽力而为，版本不对则跳过）----
cellchat_ok <- requireNamespace("CellChat", quietly = TRUE) &&
               requireNamespace("presto", quietly = TRUE)
if (!cellchat_ok) {
  cat("\n[Part B 跳过] 本地缺 CellChat 或 presto 包（或版本不对）。Part A 已足够回答假设。\n")
} else {
  suppressPackageStartupMessages(library(CellChat))
  data_input <- GetAssayData(so, assay = "RNA", layer = "data")
  meta <- so@meta.data
  cc <- tryCatch({
    cc0 <- createCellChat(object = data_input, meta = meta, group.by = "group99")
    cc0@DB <- CellChatDB.human
    cc0 <- subsetData(cc0)
    cc0 <- identifyOverExpressedGenes(cc0, do.fast = TRUE)
    cc0 <- identifyOverExpressedInteractions(cc0)
    cc0 <- computeCommunProb(cc0, type = "triMean")
    cc0 <- filterCommunication(cc0, min.cells = 10)
    cc0 <- computeCommunProbPathway(cc0)
    cc0 <- aggregateNet(cc0)
    cc0
  }, error = function(e) { cat("\n[Part B 报错]", conditionMessage(e), "\n"); NULL })

  if (!is.null(cc)) {
    saveRDS(cc, file.path(out_dir, "GSE131907_cellchat_full.rds"))
    df <- subsetCommunication(cc)
    df <- df[df$target == "CXCL2_myeloid", , drop = FALSE]
    write.csv(df, file.path(out_dir, "GSE131907_cellchat_to_CXCL2_myeloid.csv"), row.names = FALSE)

    hit <- df[df$ligand %in% c("CCL2","TNF","IL1B","IL1A"), , drop = FALSE]
    cat("\n========== Part B：谁→CXCL2_myeloid 发 CCL2/TNF/IL1B（CellChat，按 prob 降序） ==========\n")
    if (nrow(hit)) {
      print(hit[order(-hit$prob), c("source","ligand","receptor","pathway_name","prob","pval")],
            row.names = FALSE)
    } else {
      cat("（无命中——CellChat 版未检测到这些配体对 CXCL2_myeloid 的通讯，以 Part A 表达为准）\n")
    }
  }
}

cat("\n完成。核心输出：GSE131907_ligand_source.csv（Part A1 配体源）+ GSE131907_receptor_by_group.csv（Part A2 受体）。\n")
