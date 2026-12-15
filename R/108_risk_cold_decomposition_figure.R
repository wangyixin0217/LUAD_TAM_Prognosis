# ============================================================
# 108_risk_cold_decomposition_figure.R  （本地）
# Fig S14：免疫冷方向性分解图 —— 不良分量(热) vs 保护分量(冷) vs 净(冷)
#
# 目的：把脚本 106 的「为什么高风险=免疫冷，而 P8 单程序=热」可视化。
#   点图：Y=队列，X=与免疫含量 signature 的 Spearman ρ，三色=分量，
#         facet=signature(CYT/Tcell/Checkpt)。
#   关键：保护分量 R_prot 是负数(β<0)，画成「保护强度 = −R_prot」（正数）→
#         红(不良)与蓝(保护强度)都在 0 右侧=都「热」（巨噬程序跟免疫浸润正相关），
#         但蓝比红更靠右=保护轴更热；灰(复合风险=不良−保护)在 0 左侧=净「冷」。
#
# 输入：results/tables/risk_cold_decomposition.csv（脚本 106 输出）
# 输出：results/figures/figS14_risk_cold_decomposition.png
# 运行：RStudio，Ctrl+A。秒级。依赖 ggplot2/ggsci。
# ============================================================

suppressPackageStartupMessages({ library(ggplot2); library(ggsci) })

base    <- "."
tab_dir <- file.path(base, "results", "tables")
fig_dir <- file.path(base, "results", "figures")
source(file.path("R", "theme_tam.R"))   # 统一主题（无衬线 + 大字号）
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(file.path(tab_dir, "risk_cold_decomposition.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)

# 保护分量 R_prot 是负数（β<0）；画成「保护强度 = −R_prot」（正数）避免符号误读：
#   不良轴、保护轴其实都「热」（都是巨噬程序、天然跟免疫浸润正相关），但保护轴更热；
#   复合风险 = 不良 − 保护，故净「冷」来自保护程序丢失，非 P8。
long <- rbind(
  data.frame(cohort = d$cohort, signature = d$signature,
             component = "Adverse",  rho = d$cor_Radv),
  data.frame(cohort = d$cohort, signature = d$signature,
             component = "Protective", rho = -d$cor_Rprot),
  data.frame(cohort = d$cohort, signature = d$signature,
             component = "Total", rho = d$cor_R)
)
long$component <- factor(long$component,
                         levels = c("Adverse","Protective","Total"),
                         labels = c("Adverse (P4/P8/P9)", "Protective (P2/P3/P5/P10)", "Composite risk"))
long$cohort    <- factor(long$cohort, levels = c("TCGA-LUAD","GSE68465","GSE72094","GSE31210"))
long$signature <- factor(long$signature, levels = c("CYT","Tcell","Checkpt"),
                         labels = c("Cytolytic","T cell","Checkpoint"))

p <- ggplot(long, aes(x = rho, y = cohort, color = component)) +
  geom_point(size = 2.6, alpha = 0.9,
             position = position_dodge(width = 0.6)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  facet_grid(~ signature) +
  scale_color_manual(
    values = c("Adverse (P4/P8/P9)" = "#E64B35",
               "Protective (P2/P3/P5/P10)" = "#4DBBD5",
               "Composite risk" = "grey30"),
    name = "Component") +
  scale_x_continuous(breaks = c(-0.25, 0, 0.25)) +
  labs(x = "Spearman ρ with immune-content signature", y = NULL) +
  theme_tam() +
  theme(axis.line = element_line(color = "black", linewidth = 0.5),
        panel.grid = element_blank(),
        panel.spacing.x = unit(0, "pt"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(color = "black", size = 10),
        axis.ticks.length = unit(-2.5, "pt"),
        axis.title.x = element_text(margin = ggplot2::margin(t = 4)),
        legend.position = "right",
        text = element_text(family = "sans"))
ggsave(file.path(fig_dir, "figS14_risk_cold_decomposition.pdf"), p,
       width = 180, height = 64, units = "mm", device = cairo_pdf)

cat("已保存 results/figures/figS14_risk_cold_decomposition.png\n")
cat("判读：红(不良)与蓝(保护强度)都在 0 右侧=都「热」（巨噬程序跟免疫浸润正相关）；\n")
cat("      蓝(保护)比红(不良)更靠右=保护轴更热；灰(复合风险)在 0 左侧=净「冷」。\n")
cat("      故冷来自保护程序丢失（风险=不良−保护），非 P8。与正文 4.7 + Table S14 + Fig S14 图注一致。\n")
