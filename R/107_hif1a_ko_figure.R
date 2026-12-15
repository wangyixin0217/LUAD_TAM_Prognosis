# ============================================================
# 107_hif1a_ko_figure.R  （本地）
# Fig S13：HIF1A-KO（GSE131364，DESeq2）—— 糖酵解 + 检查点/趋化崩盘，SPP1 唯一诱导
#
# 目的：给 4.6 的小鼠 KO 因果锚补图（正文只有文字，无图）。
#   热图 = 11 基因 × 5 刺激条件，按模块分面，颜色 = log2FC(KO vs WT)，蓝=下调/红=上调。
#   糖酵解/缺氧 7 基因 + 检查点/趋化 3 基因（CD274/PD-L1, CXCL2, HAVCR2/TIM-3）成片蓝=崩盘（LPS 最深），
#   只有 SPP1（AP-1 靶、非 HIF1A 靶）整行红=诱导 → 两模块拆分（HIF1A 模块 vs AP-1/SPP1 模块）。
#
# 输入：results/tables/gse131364_deseq2_p8.csv（脚本 93 输出）
# 输出：results/figures/figS13_hif1a_ko_deseq2.pdf
# 运行：RStudio，Ctrl+A。秒级（只读 CSV + 画图）。依赖 ggplot2/ggsci。
# ============================================================

suppressPackageStartupMessages({ library(ggplot2); library(ggsci) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(file.path(tab_dir, "gse131364_deseq2_p8.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)

# ---- 11 基因 + 模块 + 排序 ----
genes <- c("PDK1","BNIP3","ENO1","VEGFA","PGK1","LDHA","SLC2A1",   # 糖酵解/缺氧 7
           "CD274","CXCL2","HAVCR2",                              # 检查点/趋化 3
           "SPP1")                                                # 免疫排斥 1（AP-1 靶）
mod <- c(rep("Glycolysis / hypoxia\n(HIF1A targets)", 7),
         rep("Checkpoint / chemokine\n(HIF1A targets)", 3),
         "SPP1\n(AP-1 target)")
names(mod) <- genes

conds <- c("Control","LPS","IL10","IL4","IFG")
d <- d[d$gene %in% genes & d$stimulation %in% conds, ]
d$module <- factor(mod[d$gene], levels = unique(mod[genes]))
d$gene   <- factor(d$gene, levels = rev(genes))   # rev：让第一个基因(PDK1)显示在分面顶部
d$stimulation <- factor(d$stimulation, levels = conds,
                        labels = c("Control","LPS","IL-10","IL-4","IFN-γ"))

# ---- 显著性星号 + 单元格标签 ----
star <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "***",
         ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
}
d$lab  <- sprintf("%.1f %s", d$log2FoldChange, star(d$padj))   # 星号前加空格
d$txtc <- ifelse(abs(d$log2FoldChange) > 2.5, "white", "black")  # 深色格白字（对称）

p <- ggplot(d, aes(x = stimulation, y = gene, fill = log2FoldChange)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = lab), color = d$txtc, size = 2.8, fontface = "bold") +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       midpoint = 0, limits = c(-4.5, 2),
                       name = "log2FC\n(KO vs WT)") +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL) +
  theme_tam() +
  theme(axis.text.y = element_text(face = "bold"),
        legend.position = "right",
        strip.text = element_blank())
ggsave(file.path(fig_dir, "figS13_hif1a_ko_deseq2.pdf"), p,
       width = 180, height = 191, units = "mm", device = cairo_pdf)

cat("已保存 results/figures/figS13_hif1a_ko_deseq2.pdf\n")
cat("判读：糖酵解 7 基因 + 检查点/趋化 3 基因(CD274/CXCL2/HAVCR2) 整块蓝（HIF1A-KO 崩盘），LPS 列最深；\n")
cat("      SPP1 整行红（诱导）。SPP1 反升≠bug：SPP1 是 AP-1(JUN) 靶、非 HIF1A 靶 → 敲 HIF1A 只崩 HIF1A 模块，SPP1 脱缰。\n")
cat("      坐实「HIF1A 模块(糖酵解+PD-L1/TIM-3/CXCL2) vs AP-1/SPP1 模块」两模块拆分。\n")
