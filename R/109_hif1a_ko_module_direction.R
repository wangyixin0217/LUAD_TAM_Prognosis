# ============================================================
# 109_hif1a_ko_module_direction.R  （本地）
# Fig S15：HIF1A-KO 的「模块级」方向 —— 把 Fig S13 基因级热图升维成机制结论
#
# 回答：「HIF1A 敲除后，免疫排斥模块是不是一起代偿性升高？」
#   数据真相（非假设）：不是。KO 后——
#     · 糖酵解/缺氧核心（10 基因）整块崩（HIF1A 靶）
#     · 检查点/趋化免疫抑制 CD274(PD-L1)/CXCL2/HAVCR2(TIM-3) 也崩（也是 HIF1A 靶！）
#     · 只有 SPP1（AP-1 靶、非 HIF1A 靶）逆向升高
#   → P8 两条「坏途径」的精确拆分 = HIF1A 模块（糖酵解 + PD-L1/TIM-3/CXCL2）
#     vs AP-1/SPP1 模块（免疫排斥）。修正「糖酵解 vs 免疫排斥」的粗略二分。
#
# 输入：results/tables/gse131364_deseq2_p8.csv（脚本 93 输出）
# 输出：results/tables/hif1a_ko_module_gene_level.csv（23 基因×刺激 全明细）
#       results/tables/hif1a_ko_module_summary.csv（模块×刺激 均值/SD/n）
#       results/figures/figS15_hif1a_ko_module_direction.png
# 运行：RStudio，Ctrl+A。秒级。依赖 ggplot2/ggsci。
# ============================================================

suppressPackageStartupMessages({ library(ggplot2); library(ggsci) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(file.path(tab_dir, "gse131364_deseq2_p8.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)

# ---- 模块分类（按 KO 后实际方向；23 个基因全覆盖）----
mod_map <- c(
  # 糖酵解/缺氧核心（HIF1A 靶，KO 后崩）
  PDK1   = "Glycolysis / hypoxia (HIF1A)",
  BNIP3  = "Glycolysis / hypoxia (HIF1A)",
  ENO1   = "Glycolysis / hypoxia (HIF1A)",
  VEGFA  = "Glycolysis / hypoxia (HIF1A)",
  PGK1   = "Glycolysis / hypoxia (HIF1A)",
  LDHA   = "Glycolysis / hypoxia (HIF1A)",
  SLC2A1 = "Glycolysis / hypoxia (HIF1A)",
  HK2    = "Glycolysis / hypoxia (HIF1A)",
  ALDOA  = "Glycolysis / hypoxia (HIF1A)",
  GAPDH  = "Glycolysis / hypoxia (HIF1A)",
  # 检查点/趋化免疫抑制（也是 HIF1A 靶，KO 后也崩！）
  CD274  = "Checkpoint / chemokine (HIF1A)",
  CXCL2  = "Checkpoint / chemokine (HIF1A)",
  HAVCR2 = "Checkpoint / chemokine (HIF1A)",
  # 免疫排斥（AP-1 靶、非 HIF1A 靶，KO 后唯一逆向升高）
  SPP1   = "SPP1 (AP-1, HIF1A-independent)",
  # 其余：方向混杂/微弱；含 INHBA（偏下调但非糖酵解/检查点）、HIF1A 自身（KO 技术伪迹）
  SLC2A3 = "Ambiguous / other", PLIN2 = "Ambiguous / other",
  LGALS9 = "Ambiguous / other", IL10  = "Ambiguous / other",
  TGFB1  = "Ambiguous / other", TIMP1 = "Ambiguous / other",
  EREG   = "Ambiguous / other", INHBA = "Ambiguous / other",
  HIF1A  = "Ambiguous / other"
)
d$module <- mod_map[d$gene]
d$module[is.na(d$module)] <- "Ambiguous / other"

d$stimulation <- factor(d$stimulation,
                        levels = c("Control","LPS","IL10","IL4","IFG"),
                        labels = c("Control","LPS","IL-10","IL-4","IFN-γ"))

mod_order <- c("Glycolysis / hypoxia (HIF1A)",
               "Checkpoint / chemokine (HIF1A)",
               "SPP1 (AP-1, HIF1A-independent)",
               "Ambiguous / other")
d$module <- factor(d$module, levels = mod_order)

# ---- 基因级明细导出（23 基因全覆盖）----
write.csv(d[order(d$module, d$gene, d$stimulation),
            c("module","gene","stimulation","log2FoldChange","padj")],
          file.path(tab_dir, "hif1a_ko_module_gene_level.csv"), row.names = FALSE)

# ---- 模块级汇总（均值 ± pooled SE，用 lfcSE 的跨样本变异；SPP1 也有 SE）----
d3 <- d[d$module != "Ambiguous / other", ]
summ <- do.call(rbind, lapply(
  split(d3, list(d3$module, d3$stimulation), drop = TRUE),
  function(g) data.frame(
    module = g$module[1],
    stimulation = g$stimulation[1],
    mean = mean(g$log2FoldChange, na.rm = TRUE),
    se = mean(g$lfcSE, na.rm = TRUE),
    n = nrow(g)
  )))
summ$module <- factor(summ$module, levels = mod_order[mod_order != "Ambiguous / other"])
summ$stimulation <- factor(summ$stimulation,
                           levels = c("Control","LPS","IL-10","IL-4","IFN-γ"))
write.csv(summ, file.path(tab_dir, "hif1a_ko_module_summary.csv"), row.names = FALSE)

# ---- 图：模块均值 ± SD ----
cols <- c("Glycolysis / hypoxia (HIF1A)"      = "#2C7BB6",
          "Checkpoint / chemokine (HIF1A)"     = "#E69F00",
          "SPP1 (AP-1, HIF1A-independent)"     = "#D7191C")
lab_short <- c("Glycolysis / hypoxia (HIF1A)"      = "Glycolysis",
               "Checkpoint / chemokine (HIF1A)"     = "Checkpoint",
               "SPP1 (AP-1, HIF1A-independent)"     = "SPP1")
shp <- c("Glycolysis / hypoxia (HIF1A)"      = 21,   # 圆
         "Checkpoint / chemokine (HIF1A)"     = 22,   # 方块
         "SPP1 (AP-1, HIF1A-independent)"     = 24)   # 三角

p <- ggplot(summ, aes(x = stimulation, y = mean,
                      color = module, shape = module, group = module)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#999999", linewidth = 0.3) +
  geom_line(linewidth = 0.8, alpha = 0.8) +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                width = 0.12, linewidth = 0.5) +
  geom_point(aes(fill = module), color = "white", stroke = 0.8, size = 3) +
  scale_color_manual(values = cols, labels = lab_short, name = NULL) +
  scale_fill_manual(values = cols, labels = lab_short, name = NULL) +
  scale_shape_manual(values = shp, labels = lab_short, name = NULL) +
  coord_cartesian(ylim = c(-3.8, 2)) +
  labs(x = NULL, y = "Log2FC (HIF1A-KO vs WT)") +
  theme_tam() +
  theme(axis.line = element_line(color = "black", linewidth = 0.5),
        panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 10),
        axis.ticks.length = unit(-2.5, "pt"),
        legend.position = "bottom",
        legend.text = element_text(size = 9),
        text = element_text(family = "sans")) +
  guides(color = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2)),
         fill = guide_legend(nrow = 1),
         shape = guide_legend(nrow = 1))

ggsave(file.path(fig_dir, "figS15_hif1a_ko_module_direction.pdf"), p,
       width = 180, height = 103, units = "mm", device = cairo_pdf)

cat("已保存 results/figures/figS15_hif1a_ko_module_direction.png\n")
cat("已保存 results/tables/hif1a_ko_module_summary.csv + _gene_level.csv\n")
cat("判读：蓝(糖酵解)与橙(检查点/趋化)都在 0 下方=都随 HIF1A-KO 崩盘；红(SPP1)在 0 上方=唯一逆向升高。\n")
cat("      即「HIF1A 模块(糖酵解+PD-L1/TIM-3/CXCL2) vs AP-1/SPP1 模块」的精确拆分，非「糖酵解 vs 免疫排斥」粗略二分。\n")
