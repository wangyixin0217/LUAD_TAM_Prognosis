# ============================================================
# 95_cellchat_nfkb_incoming.R  （云端）
# 目的：回答 B——「谁给 P8（Mφ_CXCL2）巨噬发 NF-κB 激活配体？」
#   CellChat（62/63）已跑过 nonMPR vs MPR，但锚的是 SPP1/TIM-3 免疫排斥轴，
#   没看 P8 的「入向 NF-κB 激活」。本脚本【不重跑 CellChat】，只读已有
#   cellchat_results.rds，筛 target = Mφ_CXCL2 的入向通讯，聚焦 NF-κB 配体。
#
# 【诚实口径（必读，勿在论文里越界）】
#   · 对象只含免疫细胞（62 提取的 336,685 免疫细胞），【不含肿瘤/成纤维】，
#     而 TNF/IL1B 最大来源恰恰是肿瘤细胞/基质——本脚本答不了那条轴。
#   · 配受体共表达 ≠ 因果：这是「快照下谁共表达能激活 P8 NF-κB 的配体」的描述，
#     不是「谁驱动了 P8」。因果锚点仍是小鼠 KO（HIF1A）+ 文献（NF-κB）。
#   · CXCL8/CXCL2 无小鼠直系同源是另一回事，这里是人数据，不影响。
#
# 输入：discovery/ (under project root)/cellchat/cellchat_results.rds（62/63 产出）
# 输出：cellchat/nfkb_incoming_to_Mφ_CXCL2.csv（两组合并 + 逐组）
# 运行：云端 RStudio，秒级（只 subsetCommunication，不重跑 computeCommunProb）
# ============================================================

suppressPackageStartupMessages({ library(CellChat) })

DIS <- file.path(".", "discovery")
rds     <- file.path(DIS, "cellchat", "cellchat_results.rds")
out_dir <- file.path(DIS, "cellchat")
stopifnot(file.exists(rds))

res <- readRDS(rds)          # list(nonMPR, MPR_pCR, merged)
cat("rds 里有的元素:", paste(names(res), collapse = ", "), "\n")

# ---- NF-κB 激活配体（核心 + TNF 超家族/IL1 家族扩展）----
nfkb_lig <- c("TNF","IL1B","IL1A","CCL2",              # 用户点名的核心
              "TNFSF14","CD40LG","IL18","IL15",         # 其他经典 NF-κB 激活
              "TNFSF13B","TNFSF9")                       # 扩展（BAFF/4-1BBL）

# ---- 提取入向通讯到 Mφ_CXCL2 ----
get_incoming <- function(cc, tag) {
  df <- tryCatch(subsetCommunication(cc), error = function(e) NULL)
  if (is.null(df)) { cat("[", tag, "] subsetCommunication 失败\n"); return(NULL) }
  df <- df[df$target == "Mφ_CXCL2", , drop = FALSE]
  if (nrow(df) == 0) { cat("[", tag, "] 无 Mφ_CXCL2 入向通讯\n"); return(NULL) }
  df$group <- tag
  df
}

outs <- list()
for (tag in c("nonMPR", "MPR_pCR")) {
  if (!tag %in% names(res)) { cat("缺", tag, "，跳过\n"); next }
  d <- get_incoming(res[[tag]], tag)
  if (!is.null(d)) outs[[tag]] <- d
}
if (!length(outs)) stop("两个组都没拿到 Mφ_CXCL2 入向通讯，检查 cellchat_results.rds 结构")

all_in <- do.call(rbind, outs)

# ---- 分两块输出：NF-κB 配体命中 + 全部入向 top ----
nfkb_hit <- all_in[all_in$ligand %in% nfkb_lig, , drop = FALSE]
write.csv(all_in, file.path(out_dir, "nfkb_incoming_to_Mφ_CXCL2_all.csv"),
          row.names = FALSE)
write.csv(nfkb_hit, file.path(out_dir, "nfkb_incoming_to_Mφ_CXCL2_hits.csv"),
          row.names = FALSE)

cat("\n========== 谁给 Mφ_CXCL2 发 NF-κB 激活配体（按 prob 排序） ==========\n")
if (nrow(nfkb_hit) == 0) {
  cat("（无命中——说明这些 NF-κB 配体在免疫细胞内部对 P8 的通讯弱，\n")
  cat("   强化「NF-κB 激活主要来自肿瘤/基质或自分泌，免疫细胞旁分泌不是主源」）\n")
} else {
  show <- nfkb_hit[, c("source","ligand","receptor","pathway_name","prob","pval","group")]
  show <- show[order(-show$prob), ]
  print(show, row.names = FALSE)
}

cat("\n========== Mφ_CXCL2 入向通讯 top 20（不限配体，看还有什么在激活它） ==========\n")
show2 <- all_in[, c("source","ligand","receptor","pathway_name","prob","pval","group")]
show2 <- show2[order(-show2$prob), ]
print(head(show2, 20), row.names = FALSE)

cat("\n判读：\n")
cat("  1) source 里若主要是 Mφ_*（巨噬自/旁分泌）→ NF-κB 激活偏自分泌/巨噬内部。\n")
cat("  2) 若 TNF/IL1B/CCL2 无命中 → 免疫细胞旁分泌不是 P8 NF-κB 的主源，缺口在肿瘤/基质（本对象测不到）。\n")
cat("  3) 出现中性粒/Mast/cDC 等高 prob → 这些是免疫内部候选配体源，但仍是「共表达」非因果。\n")
cat("  4) 两组(nonMPR/MPR)都看，若只在某组出现→与 ICB 状态相关，可作次级线索。\n")
