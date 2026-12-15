# ============================================================
# 104_nichenet_p8_driver_ligand.R  （本地）
# R2：全 NicheNet —— 找「驱动 P8 程序」的配体，单细胞层（绕过 bulk 免疫含量 confound）。
#
# 背景：R1（脚本 102/103）证明 bulk 里 P8 分 ≈ 总免疫浸润，无法建立任何具体下游机制。
#   NicheNet 在单细胞层做「配体→受体→靶基因」调控势，是唯一能回答「谁驱动 P8」的工具。
#
# 设计（与脚本 88 的关键区别）：
#   - receiver = GSE131907 的 CXCL2⁺ 髓系 cluster2（P8 类似物，脚本 97 定义）
#   - target   = P8 程序 top50 基因（GSE243013 NMF 定义，映射到 receiver 表达的）
#   - sender   = 全 tLung（肿瘤上皮/成纤维/内皮/其他髓系/T...），potential ligands 扫全部
#   - 脚本 88 只测候选配体 + 巨噬自分泌；本脚本是【全配体系统性扫荡 + 全 TME 来源】
#
# 两种结局都有价值：
#   ① 有配体显著富集 P8 靶 → 找到新驱动（查来源细胞 + 受体）
#   ② 无配体显著 → 干净 null，反向坐实「P8=内在/自分泌 NF-κB」（与脚本 95/99 一致）
#
# 依赖：nichenetr + nichenet_data/ligand_target_matrix.rds（脚本 88 已下，缓存在）
# 输入：results/GSE131907_reanalysis/GSE131907_tLung_seurat.rds（96）
#       results/GSE131907_reanalysis/GSE131907_tLung_macrophage.rds（97，cluster2）
#       program_genes_top50.csv（P8 基因）
# 输出：results/tables/nichenet_p8_driver_ligand.csv
# 运行：RStudio，Ctrl+A。约 3-8 分钟（载 model ~180MB + 打分）。
# ============================================================

suppressPackageStartupMessages({
  library(nichenetr)
  library(Seurat)
})

base    <- "."
out_dir <- file.path(base, "results", "GSE131907_reanalysis")
tab_dir <- file.path(base, "results", "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 0. NicheNet 数据（脚本 88 已缓存到 nichenet_data/）----
data_dir <- file.path(base, "nichenet_data")
load_nn <- function(name) {
  local <- file.path(data_dir, name)
  if (file.exists(local)) return(readRDS(local))
  obj <- readRDS(url(paste0("https://zenodo.org/record/3260758/files/", name)))
  saveRDS(obj, local); obj
}
ltm <- load_nn("ligand_target_matrix.rds")   # 配体 × 靶基因 调控势矩阵
lr  <- load_nn("lr_network.rds")             # 配体-受体网络
cat("ligand_target_matrix:", ncol(ltm), "配体 x", nrow(ltm), "靶 | lr_network:", nrow(lr), "行\n")

# ---- 1. 载入 tLung + cluster2 ----
so  <- readRDS(file.path(out_dir, "GSE131907_tLung_seurat.rds"))
mac <- readRDS(file.path(out_dir, "GSE131907_tLung_macrophage.rds"))
cluster2 <- rownames(mac@meta.data)[mac$seurat_clusters == "2"]
cat("tLung:", ncol(so), "细胞 | CXCL2⁺ cluster2(receiver):", length(cluster2), "\n")

cnt <- GetAssayData(so, assay = "RNA", layer = "counts")
detect_all  <- Matrix::rowMeans(cnt > 0)
detect_rec  <- Matrix::rowMeans(cnt[, cluster2, drop = FALSE] > 0)

receiver_genes <- names(detect_rec)[detect_rec >= 0.10]   # receiver 表达(>=10%)
cat("receiver(cluster2) 表达基因(>=10%):", length(receiver_genes), "\n")
rm(cnt); gc()

# ---- 2. P8 基因集（target）----
prog <- read.csv(file.path(base, "program_genes_top50.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
p8   <- as.character(prog$P8); p8 <- p8[!is.na(p8) & p8 != ""]
geneset <- intersect(p8, receiver_genes)
cat("P8 top50 中 receiver 表达的:", length(geneset),
    "个（", paste(intersect(p8, receiver_genes), collapse = ", "), "）\n")

# ---- 3. potential ligands：全 TME 表达的配体（系统性扫荡）----
all_ligands <- colnames(ltm)
expressed_ligands <- all_ligands[all_ligands %in% names(detect_all) & detect_all[all_ligands] >= 0.10]
cat("全 TME 中表达的配体(>=10%):", length(expressed_ligands), "\n")

# ---- 4. 配体活性分析（P8 基因集）----
la <- predict_ligand_activities(
  geneset = geneset,
  background_expressed_genes = receiver_genes,
  ligand_target_matrix = ltm,
  potential_ligands = expressed_ligands
)
la <- la[order(-la$aupr_corrected), ]
cat("\n========== P8 驱动配体排序（aupr_corrected 降序，前 30） ==========\n")
print(head(la, 30), row.names = FALSE)

# ---- 5. 报告 top 配体的【来源细胞 + 受体在 receiver 是否表达】----
topn <- min(15, nrow(la))
top_lig <- la$test_ligand[1:topn]
# 来源：哪个细胞类型表达该配体（均值 log1p，用 data 层）
data_mat <- GetAssayData(so, assay = "RNA", layer = "data")
celltypes <- as.character(so$Cell_type)
src <- do.call(rbind, lapply(top_lig, function(L) {
  if (!(L %in% rownames(data_mat))) return(data.frame(ligand = L, source = "NA", mean = NA))
  v <- data_mat[L, ]
  best <- names(sort(tapply(as.numeric(v), celltypes, mean), decreasing = TRUE))[1]
  data.frame(ligand = L, source_top = best,
             mean_top = round(max(tapply(as.numeric(v), celltypes, mean)), 3),
             stringsAsFactors = FALSE)
}))
# 受体表达（receiver 里）
rec <- do.call(rbind, lapply(top_lig, function(L) {
  recs <- unique(lr$to[lr$from == L])
  recs_exp <- intersect(recs, receiver_genes)
  data.frame(ligand = L,
             receptors_in_receiver = paste(recs_exp, collapse = ", "),
             stringsAsFactors = FALSE)
}))
out <- merge(merge(la[1:topn, c("test_ligand", "aupr_corrected", "pearson")], src,
                   by.x = "test_ligand", by.y = "ligand"),
             rec, by.x = "test_ligand", by.y = "ligand")
out <- out[order(-out$aupr_corrected), ]
write.csv(out, file.path(tab_dir, "nichenet_p8_driver_ligand.csv"), row.names = FALSE)
cat("\n========== top 配体 + 来源 + 受体（写 CSV） ==========\n")
print(out, row.names = FALSE)

cat("\n判读：\n")
cat("  1) aupr_corrected 明显高于 0 的配体 = P8 靶基因富集 → 候选驱动，看来源+受体。\n")
cat("  2) 若 top 配体全是巨噬自分泌（SPP1/TGFB1 等）→ 支持内在/自分泌，无外源驱动。\n")
cat("  3) 若全 ≈0 → 干净 null，P8 不被任何单配体驱动，坐实内在 NF-κB（与 95/99 一致）。\n")
cat("  4) NicheNet 是 bulk 训练的调控模型，非因果；只做假设生成，因果锚小鼠 KO/湿实验。\n")
